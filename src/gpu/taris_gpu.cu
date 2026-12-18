#include "taris/gpu.hpp"
#include "taris/taris.h"

#include <cublas_v2.h>
#include <cuda_fp16.h>
#include <cuda_runtime.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstring>
#include <map>
#include <mutex>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace taris::detail {
int complex_bessel_jy_impl(
    double z_re,
    double z_im,
    int lmax,
    double* out_j_re,
    double* out_j_im,
    double* out_y_re,
    double* out_y_im,
    double* out_dj_re,
    double* out_dj_im,
    double* out_dy_re,
    double* out_dy_im);
}  // namespace taris::detail

namespace taris::gpu {

namespace {

constexpr double kPi = 3.14159265358979323846;

/* Simple deterministic VRAM tracker across allocations inside one GPU call */
struct VramTracker {
    size_t live = 0;
    size_t peak = 0;

    template <typename T>
    cudaError_t alloc(T** ptr, size_t count) {
        if (count == 0) {
            *ptr = nullptr;
            return cudaSuccess;
        }
        const size_t bytes = count * sizeof(T);
        cudaError_t err = cudaMalloc(reinterpret_cast<void**>(ptr), bytes);
        if (err == cudaSuccess) {
            live += bytes;
            if (live > peak) peak = live;
        }
        return err;
    }

    template <typename T>
    void free_ptr(T*& ptr, size_t count) {
        if (ptr) {
            cudaFree(ptr);
            ptr = nullptr;
            const size_t bytes = count * sizeof(T);
            live = (live >= bytes) ? (live - bytes) : 0;
        }
    }

    double peak_mb() const {
        return static_cast<double>(peak) / (1024.0 * 1024.0);
    }
};

/* -------------------------------------------------------------------------
 * Complex helper struct usable in both double and float on device
 * ------------------------------------------------------------------------- */
template <typename T>
struct DevComplex {
    T re;
    T im;

    __host__ __device__ DevComplex() : re(T(0)), im(T(0)) {}
    __host__ __device__ DevComplex(T r, T i) : re(r), im(i) {}
    __host__ __device__ explicit DevComplex(T r) : re(r), im(T(0)) {}

    __host__ __device__ DevComplex operator+(const DevComplex& o) const {
        return DevComplex(re + o.re, im + o.im);
    }
    __host__ __device__ DevComplex operator-(const DevComplex& o) const {
        return DevComplex(re - o.re, im - o.im);
    }
    __host__ __device__ DevComplex operator-() const {
        return DevComplex(-re, -im);
    }
    __host__ __device__ DevComplex operator*(const DevComplex& o) const {
        return DevComplex(re * o.re - im * o.im, re * o.im + im * o.re);
    }
    __host__ __device__ DevComplex operator*(T s) const {
        return DevComplex(re * s, im * s);
    }
    __host__ __device__ DevComplex operator/(const DevComplex& o) const {
        const T ar = fabs(o.re);
        const T ai = fabs(o.im);
        if (ar == T(0) && ai == T(0)) return DevComplex(T(0), T(0));
        if (ar >= ai) {
            const T r = o.im / o.re;
            const T den = o.re + o.im * r;
            return DevComplex((re + im * r) / den, (im - re * r) / den);
        } else {
            const T r = o.re / o.im;
            const T den = o.im + o.re * r;
            return DevComplex((re * r + im) / den, (im * r - re) / den);
        }
    }
    __host__ __device__ DevComplex& operator+=(const DevComplex& o) {
        re += o.re;
        im += o.im;
        return *this;
    }
    __host__ __device__ T abs_val() const {
        return hypot(re, im);
    }
};

template <typename T>
__host__ __device__ inline DevComplex<T> operator*(T s, const DevComplex<T>& z) {
    return DevComplex<T>(s * z.re, s * z.im);
}

/* =========================================================================
 * Kernel 1 Helpers: Host Exact Lowdin Helpers + Precomputed Antiderivatives
 * ========================================================================= */
double eval_g_host(
    const std::vector<double>& r_src,
    const std::vector<double>& f_src,
    bool is_rho_rad,
    double s) {
    auto g_at = [&](size_t idx) -> double {
        return is_rho_rad ? (f_src[idx] / r_src[idx]) : (r_src[idx] * f_src[idx]);
    };
    const size_t n = r_src.size();
    if (s <= r_src.front()) return g_at(0);
    if (s >= r_src.back()) return 0.0;
    const double h = std::log(r_src.back() / r_src.front()) / static_cast<double>(n - 1);
    const double pos = std::log(s / r_src.front()) / h;
    const size_t idx = std::min(static_cast<size_t>(pos), n - 2);
    if (n < 4) {
        const double t = pos - static_cast<double>(idx);
        return (1.0 - t) * g_at(idx) + t * g_at(idx + 1);
    }
    size_t i0 = (idx == 0) ? 0 : idx - 1;
    if (i0 + 3 >= n) i0 = n - 4;
    const double u = pos - static_cast<double>(i0);
    const double u0 = u;
    const double u1 = u - 1.0;
    const double u2 = u - 2.0;
    const double u3 = u - 3.0;
    const double l0 = -(u1 * u2 * u3) / 6.0;
    const double l1 =  (u0 * u2 * u3) * 0.5;
    const double l2 = -(u0 * u1 * u3) * 0.5;
    const double l3 =  (u0 * u1 * u2) / 6.0;
    return l0 * g_at(i0) + l1 * g_at(i0 + 1) + l2 * g_at(i0 + 2) + l3 * g_at(i0 + 3);
}

/* Exact cumulative antiderivative F(r_src[i]) = int_0^{r_src[i]} g(s) ds */
void build_species_tables(
    const atomic::AtomSolution& at,
    std::vector<double>& out_fv,
    std::vector<double>& out_frho,
    std::vector<double>& out_gv,
    std::vector<double>& out_grho) {
    const size_t n = at.r.size();
    out_fv.assign(n, 0.0);
    out_frho.assign(n, 0.0);
    out_gv.resize(n);
    out_grho.resize(n);
    for (size_t i = 0; i < n; ++i) {
        out_gv[i] = at.r[i] * at.v_coul_ry[i];
        out_grho[i] = at.rho_rad[i] / at.r[i];
    }
    /* Segment [0, r_src[0]] */
    {
        const double x0 = 0.0;
        const double x1 = at.r[0];
        const double xm = 0.5 * (x0 + x1);
        out_fv[0] = ((x1 - x0) / 6.0) * (out_gv[0] + 4.0 * out_gv[0] + out_gv[0]);
        out_frho[0] = ((x1 - x0) / 6.0) * (0.0 + 4.0 * out_grho[0] + out_grho[0]);
    }
    for (size_t i = 0; i + 1 < n; ++i) {
        const double x0 = at.r[i];
        const double x1 = at.r[i + 1];
        const double xm = 0.5 * (x0 + x1);
        const double gv_m = eval_g_host(at.r, at.v_coul_ry, false, xm);
        const double gr_m = eval_g_host(at.r, at.rho_rad, true, xm);
        out_fv[i + 1] = out_fv[i] + ((x1 - x0) / 6.0) * (out_gv[i] + 4.0 * gv_m + out_gv[i + 1]);
        out_frho[i + 1] = out_frho[i] + ((x1 - x0) / 6.0) * (out_grho[i] + 4.0 * gr_m + out_grho[i + 1]);
    }
}

template <typename T>
__device__ inline T dev_eval_cubic_log(
    const T* arr,
    int n,
    T r0,
    T inv_h,
    T s,
    T zero_val,
    T tail_val) {
    if (s <= T(0)) return zero_val;
    if (s <= r0) {
        const T frac = s / r0;
        return zero_val + frac * (arr[0] - zero_val);
    }
    const T pos = log(s / r0) * inv_h;
    int idx = static_cast<int>(floor(pos));
    if (idx >= n - 1) return tail_val;
    if (idx < 0) idx = 0;
    if (n < 4) {
        const T t = pos - static_cast<T>(idx);
        return (T(1) - t) * arr[idx] + t * arr[idx + 1];
    }
    int i0 = (idx == 0) ? 0 : (idx - 1);
    if (i0 + 3 >= n) i0 = n - 4;
    const T u = pos - static_cast<T>(i0);
    const T u0 = u;
    const T u1 = u - T(1);
    const T u2 = u - T(2);
    const T u3 = u - T(3);
    const T l0 = -(u1 * u2 * u3) * T(1.0 / 6.0);
    const T l1 =  (u0 * u2 * u3) * T(0.5);
    const T l2 = -(u0 * u1 * u3) * T(0.5);
    const T l3 =  (u0 * u1 * u2) * T(1.0 / 6.0);
    return l0 * arr[i0] + l1 * arr[i0 + 1] + l2 * arr[i0 + 2] + l3 * arr[i0 + 3];
}

template <typename T>
__global__ void lowdin_direct_kernel(
    int n_proto,
    int nr_dst,
    const int* proto_self_nr,
    const int* proto_r_offset,
    const T* all_r_dst,
    const int* csr_offsets,
    const int* csr_nbr_sp,
    const T* csr_nbr_d,
    const int* sp_n,
    const int* sp_offset,
    const T* sp_r0,
    const T* sp_rtail,
    const T* sp_inv_h,
    const T* all_fv,
    const T* all_frho,
    const T* all_gv,
    const T* all_grho,
    T* out_dv_env,
    T* out_drho_env) {
    const int tid = blockIdx.x * blockDim.x + threadIdx.x;
    const int total = n_proto * nr_dst;
    if (tid >= total) return;

    const int pid = tid / nr_dst;
    const int k = tid % nr_dst;
    if (k >= proto_self_nr[pid]) return;

    const T r = all_r_dst[proto_r_offset[pid] + k];
    const int e_start = csr_offsets[pid];
    const int e_end = csr_offsets[pid + 1];

    /* 4-point Gauss-Legendre on [-1, 1] for small r << d cancellation-free evaluation */
    const T gx0 = T(0.33998104358485626);
    const T gx1 = T(0.86113631159405258);
    const T gw0 = T(0.65214515486254614);
    const T gw1 = T(0.34785484513745386);

    T acc_v = T(0);
    T acc_rho = T(0);

    for (int e = e_start; e < e_end; ++e) {
        const T d = csr_nbr_d[e];
        const int sp = csr_nbr_sp[e];
        const int ns = sp_n[sp];
        const int off = sp_offset[sp];
        const T r0 = sp_r0[sp];
        const T r_tail = sp_rtail[sp];
        const T inv_h = sp_inv_h[sp];

        const T a = fabs(d - r);
        if (a >= r_tail) continue;
        const T b_raw = d + r;
        const T b = (b_raw < r_tail) ? b_raw : r_tail;
        if (b <= a) continue;

        const T* fv = all_fv + off;
        const T* frho = all_frho + off;
        const T* gv = all_gv + off;
        const T* grho = all_grho + off;
        const T fv_tail = fv[ns - 1];
        const T frho_tail = frho[ns - 1];

        T int_v = T(0);
        T int_rho = T(0);

        /* When r << d and unclipped (b == d + r), b - a == 2r: use symmetric Gauss-Legendre
         * directly on [d - r, d + r] so F(d+r) - F(d-r) cannot cancel in FP32. */
        if (b_raw < r_tail && r < T(0.05) * d) {
            const T sum_gv =
                gw0 * (dev_eval_cubic_log(gv, ns, r0, inv_h, d - r * gx0, gv[0], T(0)) +
                       dev_eval_cubic_log(gv, ns, r0, inv_h, d + r * gx0, gv[0], T(0))) +
                gw1 * (dev_eval_cubic_log(gv, ns, r0, inv_h, d - r * gx1, gv[0], T(0)) +
                       dev_eval_cubic_log(gv, ns, r0, inv_h, d + r * gx1, gv[0], T(0)));
            const T sum_gr =
                gw0 * (dev_eval_cubic_log(grho, ns, r0, inv_h, d - r * gx0, T(0), T(0)) +
                       dev_eval_cubic_log(grho, ns, r0, inv_h, d + r * gx0, T(0), T(0))) +
                gw1 * (dev_eval_cubic_log(grho, ns, r0, inv_h, d - r * gx1, T(0), T(0)) +
                       dev_eval_cubic_log(grho, ns, r0, inv_h, d + r * gx1, T(0), T(0)));
            /* integral / (2 * r) = 0.5 * sum_w g(d + r*x); so integral / (2*d*r) = avg_gv / d */
            const T avg_gv = T(0.5) * sum_gv;
            const T avg_gr = T(0.5) * sum_gr;
            acc_v += avg_gv / d;
            acc_rho += (r * r / d) * avg_gr;
        } else if ((b - a) <= T(0.1) * fmax(T(1.0), d)) {
            const T mid = T(0.5) * (a + b);
            const T half = T(0.5) * (b - a);
            const T sum_gv =
                gw0 * (dev_eval_cubic_log(gv, ns, r0, inv_h, mid - half * gx0, gv[0], T(0)) +
                       dev_eval_cubic_log(gv, ns, r0, inv_h, mid + half * gx0, gv[0], T(0))) +
                gw1 * (dev_eval_cubic_log(gv, ns, r0, inv_h, mid - half * gx1, gv[0], T(0)) +
                       dev_eval_cubic_log(gv, ns, r0, inv_h, mid + half * gx1, gv[0], T(0)));
            const T sum_gr =
                gw0 * (dev_eval_cubic_log(grho, ns, r0, inv_h, mid - half * gx0, T(0), T(0)) +
                       dev_eval_cubic_log(grho, ns, r0, inv_h, mid + half * gx0, T(0), T(0))) +
                gw1 * (dev_eval_cubic_log(grho, ns, r0, inv_h, mid - half * gx1, T(0), T(0)) +
                       dev_eval_cubic_log(grho, ns, r0, inv_h, mid + half * gx1, T(0), T(0)));
            int_v = half * sum_gv;
            int_rho = half * sum_gr;
            acc_v += int_v / (T(2) * d * r);
            acc_rho += (r / (T(2) * d)) * int_rho;
        } else {
            const T fv_b = (b_raw >= r_tail)
                ? fv_tail
                : dev_eval_cubic_log(fv, ns, r0, inv_h, b, T(0), fv_tail);
            const T fv_a = dev_eval_cubic_log(fv, ns, r0, inv_h, a, T(0), fv_tail);
            const T fr_b = (b_raw >= r_tail)
                ? frho_tail
                : dev_eval_cubic_log(frho, ns, r0, inv_h, b, T(0), frho_tail);
            const T fr_a = dev_eval_cubic_log(frho, ns, r0, inv_h, a, T(0), frho_tail);
            int_v = fv_b - fv_a;
            int_rho = fr_b - fr_a;
            acc_v += int_v / (T(2) * d * r);
            acc_rho += (r / (T(2) * d)) * int_rho;
        }
    }

    const int out_idx = proto_r_offset[pid] + k;
    out_dv_env[out_idx] = acc_v;
    out_drho_env[out_idx] = acc_rho;
}

/* Float-to-Half converter kernel for Tensor Core FP16 cublasGemmEx */
__global__ void float_to_half_kernel(size_t n, float scale, const float* src, __half* dst) {
    const size_t i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < n) {
        dst[i] = __float2half(src[i] * scale);
    }
}

/* =========================================================================
 * Kernel 2A: Optical Exchange-Correlation Self-Energy on GPU (double/float)
 * ========================================================================= */
template <typename T>
struct DevHlParams {
    T wp2;
    T xk;
    T eta2;
};

template <typename T>
__device__ inline T dev_hl_f1(T x, const DevHlParams<T>& p) {
    const T yi = T(1) / x;
    const T yi2 = yi * yi;
    const T wq = sqrt(p.wp2 + T(1.0 / 3.0) * yi2 + T(0.25) * yi2 * yi2);
    const T t2 = p.xk * yi * T(-1) + T(0.5) * yi2 + wq;
    const T t1 = t2 + T(2) * p.xk * yi;
    const T diff_prod = (T(2) * p.xk * yi) * (t1 + t2);
    const T den = t2 * t2 + p.eta2;
    const T u = diff_prod / den;
    return T(0.5) * log1p(fmax(u, T(-0.999999))) * yi / wq;
}

template <typename T>
__device__ inline T dev_hl_f2(T x, const DevHlParams<T>& p) {
    const T x2 = x * x;
    const T xk2 = p.xk * p.xk;
    const T wq = sqrt(p.wp2 + T(1.0 / 3.0) * x2 + T(0.25) * x2 * x2);
    const T t1 = T(0.5) * (T(1) - xk2) - wq;
    const T t2 = -p.xk * x + T(0.5) * x2 - wq;
    const T t3 = t2 + T(2) * wq;
    const T t4 = t1 + T(2) * wq;
    const T ratio =
        ((t1 * t1 + p.eta2) * (t3 * t3 + p.eta2)) /
        ((t2 * t2 + p.eta2) * (t4 * t4 + p.eta2));
    return T(0.5) * log(ratio) / (wq * x);
}

template <typename T>
__device__ inline T dev_hl_f3(T x, const DevHlParams<T>& p) {
    const T x2 = x * x;
    const T wq = sqrt(p.wp2 + T(1.0 / 3.0) * x2 + T(0.25) * x2 * x2);
    const T t2 = -p.xk * x + T(0.5) * x2 + wq;
    const T t1 = t2 + T(2) * p.xk * x;
    /* Cancellation-free log1p form for tiny x -> 1e-12 even in FP32 */
    const T diff_prod = (T(2) * p.xk * x) * (t1 + t2);
    const T den = t2 * t2 + p.eta2;
    const T u = diff_prod / den;
    if (fabs(u) < T(1e-4)) {
        return p.xk * (t1 + t2) * (T(1) - T(0.5) * u) / (wq * den);
    }
    return T(0.5) * log1p(fmax(u, T(-0.999999))) / (wq * x);
}

template <typename T, int Kind>
__device__ inline T dev_eval_hl_integrand(T x, const DevHlParams<T>& p) {
    if constexpr (Kind == 1) return dev_hl_f1(x, p);
    else if constexpr (Kind == 2) return dev_hl_f2(x, p);
    else return dev_hl_f3(x, p);
}

template <typename T>
struct Seg {
    T lo;
    T hi;
    int depth;
};

template <typename T, int Kind>
__device__ T dev_adaptive_gauss8_16(T a, T b, const DevHlParams<T>& p, T tol, int max_depth) {
    const T kW8[4] = {
        T(0.10122853629037626), T(0.22238103445337447), T(0.31370664587788729), T(0.36268378337836198)
    };
    const T kX8[4] = {
        T(0.96028985649753623), T(0.79666647741362674), T(0.52553240991632899), T(0.18343464249564980)
    };
    const T kW16[8] = {
        T(0.02715245941175409), T(0.06225352393864789), T(0.09515851168249278), T(0.12462897125553387),
        T(0.14959598881657673), T(0.16915651939500254), T(0.18260341504492359), T(0.18945061045506850)
    };
    const T kX16[8] = {
        T(0.98940093499164993), T(0.94457502307323258), T(0.86563120238783174), T(0.75540440835500303),
        T(0.61787624440264375), T(0.45801677765722739), T(0.28160355077925891), T(0.09501250983763744)
    };

    if (fabs(b - a) <= T(1e-12) * fmax(T(1), fabs(b))) return T(0);
    const T min_sub = (sizeof(T) == 8 ? T(1e-11) : T(1e-6)) * fabs(b - a);

    Seg<T> stack[28];
    int sp = 0;
    stack[sp++] = Seg<T>{a, b, 0};
    T acc = T(0);

    while (sp > 0) {
        const Seg<T> cur = stack[--sp];
        const T mid = T(0.5) * (cur.lo + cur.hi);
        const T half = T(0.5) * (cur.hi - cur.lo);
        T s8 = T(0);
        for (int i = 0; i < 4; ++i) {
            const T dx = half * kX8[i];
            s8 += kW8[i] * (dev_eval_hl_integrand<T, Kind>(mid + dx, p) +
                            dev_eval_hl_integrand<T, Kind>(mid - dx, p));
        }
        s8 *= half;

        T s16 = T(0);
        for (int i = 0; i < 8; ++i) {
            const T dx = half * kX16[i];
            s16 += kW16[i] * (dev_eval_hl_integrand<T, Kind>(mid + dx, p) +
                              dev_eval_hl_integrand<T, Kind>(mid - dx, p));
        }
        s16 *= half;

        if (fabs(s16 - s8) <= tol * (T(1) + fabs(s16)) ||
            cur.depth >= max_depth || fabs(half) <= min_sub || sp + 2 >= 28) {
            acc += s16;
        } else {
            stack[sp++] = Seg<T>{mid, cur.hi, cur.depth + 1};
            stack[sp++] = Seg<T>{cur.lo, mid, cur.depth + 1};
        }
    }
    return acc;
}

template <typename T>
__device__ T dev_eval_dirac_hara_real(T rs, T e_above_ef_ry) {
    const T alpha_hl = cbrt(T(4.0 / (9.0 * kPi)));
    const T kf = T(1) / (alpha_hl * rs);
    const T ef = kf * kf;
    const T eps = (e_above_ef_ry <= T(0)) ? T(0) : (e_above_ef_ry / ef);
    const T eta = sqrt(T(1) + eps);

    T bracket;
    if (fabs(eta - T(1)) < T(1e-4)) {
        const T d = (eps > T(0)) ? (eps / (eta + T(1))) : T(0);
        bracket = T(0.5) - T(0.5) * d * (log(T(0.5) * fmax(fabs(d), T(1e-12))) - T(0.5));
    } else if (eta < T(1e-4)) {
        bracket = T(1) - (eta * eta) / T(3);
    } else {
        bracket = T(0.5) + ((T(1) - eta * eta) / (T(4) * eta)) * log(fabs((T(1) + eta) / (T(1) - eta)));
    }
    return -(T(4) * kf / T(kPi)) * bracket;
}

template <typename T>
__device__ void dev_eval_hl(
    T rs,
    T e_above_ef_ry,
    bool need_re,
    bool need_im,
    T* out_re,
    T* out_im) {
    const T alpha_hl = cbrt(T(4.0 / (9.0 * kPi)));
    const T sqrt3 = sqrt(T(3));
    const T ef = T(1) / ((alpha_hl * rs) * (alpha_hl * rs));
    const T eps = (e_above_ef_ry <= T(0)) ? T(0) : (e_above_ef_ry / ef);
    const T xk = sqrt(T(1) + eps);
    const T wp2 = T(4) * alpha_hl * rs / (T(3) * T(kPi));
    const T wp = sqrt(wp2);
    const T xk2 = T(1) + eps;
    /* Cancellation-free xk - 1 = eps / (xk + 1) */
    const T xkm = (eps > T(0)) ? (eps / (xk + T(1))) : T(0);
    const T xkp = xk + T(1);

    if (need_re) {
        const T eta2 = (sizeof(T) == 8) ? T(1e-10) : T(1e-7);
        const T tol = (sizeof(T) == 8) ? T(1e-8) : T(1e-5);
        const int max_d = (sizeof(T) == 8) ? 20 : 12;
        const T xkpi = T(1) / xkp;
        const T flg = log((xkp + eta2) / (fmax(T(1e-14), xkm) + eta2));
        const T edxc = (-eps / xk) * T(0.5) * flg;
        const T vedx = T(1.5) * wp2 * (T(1) + edxc);

        const DevHlParams<T> hp{wp2, xk, eta2};
        T vsex = T(0);
        if (xkp > xkm) {
            vsex = T(0.75) * wp2 * wp2 / xk *
                   dev_adaptive_gauss8_16<T, 2>(fmax(xkm, T(1e-12)), xkp, hp, tol, max_d);
        }
        const T vch1 = dev_adaptive_gauss8_16<T, 3>(T(1e-12), xkp, hp, tol, max_d);
        const T vch2 = dev_adaptive_gauss8_16<T, 1>(T(1e-12), xkpi, hp, tol, max_d);
        const T vch = T(0.75) * wp2 * wp2 / xk * (vch1 + vch2);
        *out_re = -ef * (vedx + vsex + vch);
    }

    if (need_im) {
        const T ts2 = T(729);
        const T t2 = T(32);
        T xkl = T(0);
        if (wp2 < t2 / ts2) {
            const T c1 = ts2 * wp2 / T(16);
            const T c_arg = fmin(T(1), fmax(T(-1), T(1) - c1));
            const T phit = acos(c_arg) * T(1.0 / 3.0);
            xkl = T(1) + T(2.0 / 9.0) * (T(-1) + cos(phit) + sqrt3 * sin(phit));
        } else {
            const T q = (T(16) - ts2 * wp2) / T(54);
            const T del = (ts2 * wp2 - t2) * wp2 / T(4);
            const T srdel = sqrt(fmax(T(0), del));
            const T v2 = -q - srdel;
            const T v1 = -q + srdel;
            xkl = T(7.0 / 9.0) + T(1.0 / 3.0) * (
                pow(fmax(T(0), v1), T(1.0 / 3.0)) +
                copysign(pow(fabs(v2), T(1.0 / 3.0)), v2));
        }

        if (xk <= xkl) {
            *out_im = T(0);
        } else {
            const T xk2m1 = eps;
            const T rad_m2 = T(4.0 / 9.0) - T(4) * wp2 + xk2m1 * xk2m1;
            const T xm2 = T(-2.0 / 3.0) + sqrt(fmax(T(0), rad_m2));
            const T xkm13 = xk2 - T(1.0 / 3.0);
            const T denom = T(2) * xkm13 * xkm13 * xkm13;
            if (denom <= T(1e-12) || xm2 <= T(0)) {
                *out_im = T(0);
            } else {
                const T c1 = (T(27) * xk2 * wp2) / denom;
                const T c_arg = fmin(T(1), fmax(T(-1), T(1) - c1));
                const T phit = T(1.0 / 3.0) * acos(c_arg);
                const T xk1 = (T(1) - cos(phit) + sqrt3 * sin(phit)) * xkm13 / (T(3) * xk);
                const T xk12 = xk1 * xk1;
                const T an = xm2 * (xk12 * (T(1) - T(3) * wp) + T(6) * wp * (wp + xk * xk1));
                const T ad = xk12 * (xm2 + T(3) * wp * (xk2m1 + T(2) * wp));
                if (an > T(0) && ad > T(0) && an > ad) {
                    *out_im = ef * (T(3.0 * kPi / 8.0) * (wp * wp * wp) / xk * log(an / ad));
                } else {
                    *out_im = T(0);
                }
            }
        }
    }
}

template <typename T>
__global__ void eval_vopt_kernel(
    int n_e,
    int n_proto,
    int nr,
    int xc_mode,
    T alpha_xalpha,
    T gamma_ry,
    const double* energies_ry,
    const double* imfp_vim_ry,    /* [n_e], <0 means native xc+gamma */
    const int* proto_i_eval_max,
    const double* proto_r,        /* [n_proto * nr] */
    const double* proto_rho_rad,  /* [n_proto * nr] */
    const double* proto_vcoul_ry, /* [n_proto * nr] */
    double* out_v_re_ry,          /* [n_e * n_proto * nr] */
    double* out_v_im_mag_ry) {    /* [n_e * n_proto * nr] */
    const int tid = blockIdx.x * blockDim.x + threadIdx.x;
    const int total = n_e * n_proto * nr;
    if (tid >= total) return;

    const int k = tid % nr;
    const int rem = tid / nr;
    const int ip = rem % n_proto;
    const int ie = rem / n_proto;

    if (k >= proto_i_eval_max[ip]) {
        out_v_re_ry[tid] = 0.0;
        out_v_im_mag_ry[tid] = 0.0;
        return;
    }

    const int p_off = ip * nr + k;
    const T ri = static_cast<T>(proto_r[p_off]);
    const T rho_rad_i = static_cast<T>(proto_rho_rad[p_off]);
    const T rho_i = fmax(T(1e-30), rho_rad_i / (T(4.0 * kPi) * ri * ri));
    const T rs_i = fmax(cbrt(T(3.0 / (4.0 * kPi)) / rho_i), T(1e-6));
    const T e_kin = static_cast<T>(energies_ry[ie]);

    T vxc_re = T(0);
    T vxc_im = T(0);
    if (xc_mode == 0 /* XAlphaReal */) {
        const T alpha_hl = cbrt(T(4.0 / (9.0 * kPi)));
        const T kf = T(1) / (alpha_hl * rs_i);
        vxc_re = -(T(3) * alpha_xalpha / T(kPi)) * kf;
    } else if (xc_mode == 1 /* DiracHaraReal */) {
        vxc_re = dev_eval_dirac_hara_real(rs_i, e_kin);
    } else if (xc_mode == 3 /* DiracHaraComplex */) {
        vxc_re = dev_eval_dirac_hara_real(rs_i, e_kin);
        T dummy_re = T(0);
        dev_eval_hl(rs_i, e_kin, false, true, &dummy_re, &vxc_im);
    } else if (xc_mode == 2 /* HedinLundqvistReal */) {
        dev_eval_hl(rs_i, e_kin, true, false, &vxc_re, &vxc_im);
    } else {
        dev_eval_hl(rs_i, e_kin, true, true, &vxc_re, &vxc_im);
    }

    const double vim_ov = imfp_vim_ry ? imfp_vim_ry[ie] : -1.0;
    out_v_re_ry[tid] = proto_vcoul_ry[p_off] + static_cast<double>(vxc_re);
    out_v_im_mag_ry[tid] = (vim_ov >= 0.0) ? vim_ov : static_cast<double>(gamma_ry + vxc_im);
}

/* =========================================================================
 * Kernel 2B: Batched Continuum RK4 with Auto-l Centrifugal Promotion
 * ========================================================================= */
template <typename T>
__device__ inline DevComplex<T> dev_interp_v_cubic(
    const T* r,
    const DevComplex<T>* v,
    int i,
    int n_valid,
    T t,
    T r_target) {
    auto f = [&](int idx) -> DevComplex<T> { return v[idx] * r[idx]; };
    auto cubic4 = [&](int base, T s) -> DevComplex<T> {
        const T w0 = -(s - T(1)) * (s - T(2)) * (s - T(3)) * T(1.0 / 6.0);
        const T w1 =  s * (s - T(2)) * (s - T(3)) * T(0.5);
        const T w2 = -s * (s - T(1)) * (s - T(3)) * T(0.5);
        const T w3 =  s * (s - T(1)) * (s - T(2)) * T(1.0 / 6.0);
        return w0 * f(base) + w1 * f(base + 1) + w2 * f(base + 2) + w3 * f(base + 3);
    };
    DevComplex<T> rv;
    if (i >= 1 && i + 2 < n_valid) {
        rv = cubic4(i - 1, t + T(1));
    } else if (i + 3 < n_valid) {
        rv = cubic4(i, t);
    } else if (i >= 2 && i + 1 < n_valid) {
        rv = cubic4(i - 2, t + T(2));
    } else if (i + 1 < n_valid) {
        rv = (T(1) - t) * f(i) + t * f(i + 1);
    } else {
        rv = f(i);
    }
    return rv * (T(1) / r_target);
}

template <typename T>
__device__ void dev_integrate_channel(
    int rel_mode,
    int l,
    int spin_branch,
    int z_cusp,
    T r_mt,
    int i_mt,
    int n_valid,
    int nr,
    T h,
    T e_tot_ry_val,
    DevComplex<T> v0_ha,
    const double* r_dbl,
    const double* v_re_ry,
    const double* v_im_mag_ry,
    DevComplex<T>* out_log_d,
    DevComplex<T>* out_p_mt,
    bool store_wf,
    double* wf_p_re,
    double* wf_p_im,
    double* wf_q_re,
    double* wf_q_im) {
    /* Load potential & r into small per-block or direct access (nr = 900 fits in L1 cache) */
    const T c_au = T(TARIS_SPEED_OF_LIGHT_AU);
    const T inv_c = T(1) / c_au;
    const T two_c = T(2) * c_au;
    const T inv_2c2 = T(0.5) * inv_c * inv_c;
    const T rescale_thresh = (sizeof(T) == 8) ? T(1e80) : T(1e10);

    auto get_r = [&](int idx) -> T { return static_cast<T>(r_dbl[idx]); };
    auto get_v_ry = [&](int idx) -> DevComplex<T> {
        return DevComplex<T>(static_cast<T>(v_re_ry[idx]), -static_cast<T>(v_im_mag_ry[idx]));
    };
    auto get_v_ha = [&](int idx) -> DevComplex<T> {
        return T(0.5) * get_v_ry(idx);
    };

    /* Helper for cubic potential interpolation directly from double global arrays */
    auto interp_v = [&](int idx, T frac, T r_target, bool is_ha) -> DevComplex<T> {
        auto f_at = [&](int j) -> DevComplex<T> {
            const T rj = get_r(j);
            const DevComplex<T> vj = is_ha ? get_v_ha(j) : get_v_ry(j);
            return vj * rj;
        };
        auto cubic4 = [&](int base, T s) -> DevComplex<T> {
            const T w0 = -(s - T(1)) * (s - T(2)) * (s - T(3)) * T(1.0 / 6.0);
            const T w1 =  s * (s - T(2)) * (s - T(3)) * T(0.5);
            const T w2 = -s * (s - T(1)) * (s - T(3)) * T(0.5);
            const T w3 =  s * (s - T(1)) * (s - T(2)) * T(1.0 / 6.0);
            return w0 * f_at(base) + w1 * f_at(base + 1) + w2 * f_at(base + 2) + w3 * f_at(base + 3);
        };
        DevComplex<T> rv;
        if (idx >= 1 && idx + 2 < n_valid) rv = cubic4(idx - 1, frac + T(1));
        else if (idx + 3 < n_valid) rv = cubic4(idx, frac);
        else if (idx >= 2 && idx + 1 < n_valid) rv = cubic4(idx - 2, frac + T(2));
        else if (idx + 1 < n_valid) rv = (T(1) - frac) * f_at(idx) + frac * f_at(idx + 1);
        else rv = f_at(idx);
        return rv * (T(1) / r_target);
    };

    const T r0 = get_r(0);
    const T ll1 = static_cast<T>(l) * static_cast<T>(l + 1);

    if (rel_mode == 0 /* NR */) {
        const DevComplex<T> e_tot_ry(e_tot_ry_val, T(0));
        DevComplex<T> y1(T(1), T(0));
        DevComplex<T> y2(static_cast<T>(l + 1) - static_cast<T>(z_cusp) * r0 / static_cast<T>(l + 1), T(0));
        if (store_wf) {
            wf_p_re[0] = static_cast<double>(y1.re);
            wf_p_im[0] = static_cast<double>(y1.im);
            wf_q_re[0] = 0.0;
            wf_q_im[0] = 0.0;
        }
        auto rhs = [&](T rr, const DevComplex<T>& vv, const DevComplex<T>& u1, const DevComplex<T>& u2,
                       DevComplex<T>& du1, DevComplex<T>& du2) {
            du1 = u2;
            du2 = u2 + (DevComplex<T>(ll1, T(0)) + (rr * rr) * (vv - e_tot_ry)) * u1;
        };
        for (int i = 0; i < i_mt; ++i) {
            const T ra = get_r(i);
            const T rb = get_r(i + 1);
            const T rm = sqrt(ra * rb);
            const DevComplex<T> va = get_v_ry(i);
            const DevComplex<T> vb = get_v_ry(i + 1);
            const DevComplex<T> vm = interp_v(i, T(0.5), rm, false);

            DevComplex<T> k1a, k1b, k2a, k2b, k3a, k3b, k4a, k4b;
            rhs(ra, va, y1, y2, k1a, k1b);
            rhs(rm, vm, y1 + T(0.5) * h * k1a, y2 + T(0.5) * h * k1b, k2a, k2b);
            rhs(rm, vm, y1 + T(0.5) * h * k2a, y2 + T(0.5) * h * k2b, k3a, k3b);
            rhs(rb, vb, y1 + h * k3a, y2 + h * k3b, k4a, k4b);
            y1 += (h * T(1.0 / 6.0)) * (k1a + T(2) * k2a + T(2) * k3a + k4a);
            y2 += (h * T(1.0 / 6.0)) * (k1b + T(2) * k2b + T(2) * k3b + k4b);

            const T mag = fmax(y1.abs_val(), y2.abs_val());
            if (mag > rescale_thresh) {
                const T inv = T(1) / mag;
                y1 = y1 * inv;
                y2 = y2 * inv;
                if (store_wf) {
                    const double dinv = static_cast<double>(inv);
                    for (int k = 0; k <= i; ++k) {
                        wf_p_re[k] *= dinv;
                        wf_p_im[k] *= dinv;
                    }
                }
            }
            if (store_wf) {
                wf_p_re[i + 1] = static_cast<double>(y1.re);
                wf_p_im[i + 1] = static_cast<double>(y1.im);
                wf_q_re[i + 1] = 0.0;
                wf_q_im[i + 1] = 0.0;
            }
        }
        DevComplex<T> y1_mt = y1;
        DevComplex<T> y2_mt = y2;
        const T dx_rem = log(r_mt / get_r(i_mt));
        if (dx_rem > T(1e-12) && i_mt + 1 < nr) {
            const T ra = get_r(i_mt);
            const T rb = r_mt;
            const T rm = sqrt(ra * rb);
            const DevComplex<T> va = get_v_ry(i_mt);
            const T frac = dx_rem / h;
            const DevComplex<T> vb = interp_v(i_mt, frac, rb, false);
            const DevComplex<T> vm = interp_v(i_mt, T(0.5) * frac, rm, false);
            DevComplex<T> k1a, k1b, k2a, k2b, k3a, k3b, k4a, k4b;
            rhs(ra, va, y1_mt, y2_mt, k1a, k1b);
            rhs(rm, vm, y1_mt + T(0.5) * dx_rem * k1a, y2_mt + T(0.5) * dx_rem * k1b, k2a, k2b);
            rhs(rm, vm, y1_mt + T(0.5) * dx_rem * k2a, y2_mt + T(0.5) * dx_rem * k2b, k3a, k3b);
            rhs(rb, vb, y1_mt + dx_rem * k3a, y2_mt + dx_rem * k3b, k4a, k4b);
            y1_mt += (dx_rem * T(1.0 / 6.0)) * (k1a + T(2) * k2a + T(2) * k3a + k4a);
            y2_mt += (dx_rem * T(1.0 / 6.0)) * (k1b + T(2) * k2b + T(2) * k3b + k4b);
        }
        *out_p_mt = y1_mt;
        *out_log_d = (y2_mt / y1_mt - DevComplex<T>(T(1), T(0))) * (T(1) / r_mt);
    } else if (rel_mode == 1 /* SR */) {
        const DevComplex<T> e_tot_ha(T(0.5) * e_tot_ry_val, T(0));
        const T zeta = static_cast<T>(z_cusp) * inv_c;
        DevComplex<T> p(T(1), T(0));
        DevComplex<T> phi(T(0), T(0));
        if (z_cusp > 0) {
            const T gamma = sqrt(fmax(T(1e-12), ll1 + T(1) - zeta * zeta));
            const T c2_over_z = (c_au * c_au) / static_cast<T>(z_cusp);
            phi = DevComplex<T>(c2_over_z * (gamma - T(1)), T(0));
        } else {
            const DevComplex<T> v0h = get_v_ha(0);
            const DevComplex<T> m0 = DevComplex<T>(T(1), T(0)) + (e_tot_ha - v0h) * inv_2c2;
            if (l == 0) phi = (r0 * T(1.0 / 3.0)) * (v0h - e_tot_ha);
            else phi = DevComplex<T>(static_cast<T>(l), T(0)) / (T(2) * r0 * m0);
        }
        if (store_wf) {
            wf_p_re[0] = static_cast<double>(p.re);
            wf_p_im[0] = static_cast<double>(p.im);
            wf_q_re[0] = static_cast<double>(phi.re * inv_c);
            wf_q_im[0] = static_cast<double>(phi.im * inv_c);
        }
        auto rhs = [&](T rr, const DevComplex<T>& vv, const DevComplex<T>& pp, const DevComplex<T>& ph,
                       DevComplex<T>& dp, DevComplex<T>& dph) {
            const DevComplex<T> rM = rr * (DevComplex<T>(T(1), T(0)) + (e_tot_ha - vv) * inv_2c2);
            dp = pp + T(2) * rM * ph;
            dph = (DevComplex<T>(ll1, T(0)) / (T(2) * rM) + rr * (vv - e_tot_ha)) * pp - ph;
        };
        for (int i = 0; i < i_mt; ++i) {
            const T ra = get_r(i);
            const T rb = get_r(i + 1);
            const T rm = sqrt(ra * rb);
            const DevComplex<T> va = get_v_ha(i);
            const DevComplex<T> vb = get_v_ha(i + 1);
            const DevComplex<T> vm = interp_v(i, T(0.5), rm, true);

            DevComplex<T> k1p, k1q, k2p, k2q, k3p, k3q, k4p, k4q;
            rhs(ra, va, p, phi, k1p, k1q);
            rhs(rm, vm, p + T(0.5) * h * k1p, phi + T(0.5) * h * k1q, k2p, k2q);
            rhs(rm, vm, p + T(0.5) * h * k2p, phi + T(0.5) * h * k2q, k3p, k3q);
            rhs(rb, vb, p + h * k3p, phi + h * k3q, k4p, k4q);
            p += (h * T(1.0 / 6.0)) * (k1p + T(2) * k2p + T(2) * k3p + k4p);
            phi += (h * T(1.0 / 6.0)) * (k1q + T(2) * k2q + T(2) * k3q + k4q);

            const T mag = fmax(p.abs_val(), phi.abs_val());
            if (mag > rescale_thresh) {
                const T inv = T(1) / mag;
                p = p * inv;
                phi = phi * inv;
                if (store_wf) {
                    const double dinv = static_cast<double>(inv);
                    for (int k = 0; k <= i; ++k) {
                        wf_p_re[k] *= dinv; wf_p_im[k] *= dinv;
                        wf_q_re[k] *= dinv; wf_q_im[k] *= dinv;
                    }
                }
            }
            if (store_wf) {
                wf_p_re[i + 1] = static_cast<double>(p.re);
                wf_p_im[i + 1] = static_cast<double>(p.im);
                wf_q_re[i + 1] = static_cast<double>(phi.re * inv_c);
                wf_q_im[i + 1] = static_cast<double>(phi.im * inv_c);
            }
        }
        DevComplex<T> p_mt = p;
        DevComplex<T> phi_mt = phi;
        DevComplex<T> v_mt = get_v_ha(i_mt);
        const T dx_rem = log(r_mt / get_r(i_mt));
        if (dx_rem > T(1e-12) && i_mt + 1 < nr) {
            const T ra = get_r(i_mt);
            const T rb = r_mt;
            const T rm = sqrt(ra * rb);
            const DevComplex<T> va = get_v_ha(i_mt);
            const T frac = dx_rem / h;
            v_mt = interp_v(i_mt, frac, rb, true);
            const DevComplex<T> vm = interp_v(i_mt, T(0.5) * frac, rm, true);
            DevComplex<T> k1p, k1q, k2p, k2q, k3p, k3q, k4p, k4q;
            rhs(ra, va, p_mt, phi_mt, k1p, k1q);
            rhs(rm, vm, p_mt + T(0.5) * dx_rem * k1p, phi_mt + T(0.5) * dx_rem * k1q, k2p, k2q);
            rhs(rm, vm, p_mt + T(0.5) * dx_rem * k2p, phi_mt + T(0.5) * dx_rem * k2q, k3p, k3q);
            rhs(rb, v_mt, p_mt + dx_rem * k3p, phi_mt + dx_rem * k3q, k4p, k4q);
            p_mt += (dx_rem * T(1.0 / 6.0)) * (k1p + T(2) * k2p + T(2) * k3p + k4p);
            phi_mt += (dx_rem * T(1.0 / 6.0)) * (k1q + T(2) * k2q + T(2) * k3q + k4q);
        }
        const DevComplex<T> m_mt = DevComplex<T>(T(1), T(0)) + (e_tot_ha - v_mt) * inv_2c2;
        *out_p_mt = p_mt;
        *out_log_d = (T(2) * m_mt * phi_mt) / p_mt;
    } else {
        /* SO Dirac */
        const int kappa = (spin_branch == 0) ? -(l + 1) : l;
        const T kap = static_cast<T>(kappa);
        const DevComplex<T> e_tot_ha(T(0.5) * e_tot_ry_val, T(0));
        const T zeta = static_cast<T>(z_cusp) * inv_c;
        const T gamma = sqrt(fmax(T(1e-12), kap * kap - zeta * zeta));

        DevComplex<T> p(T(0), T(0)), q(T(0), T(0));
        if (z_cusp == 0) {
            const DevComplex<T> emv0 = e_tot_ha - get_v_ha(0);
            if (kappa < 0) {
                p = DevComplex<T>(T(1), T(0));
                q = -r0 * (emv0 * inv_c) * (T(1) / (T(2) * fabs(kap) + T(1)));
            } else {
                q = DevComplex<T>(T(1), T(0));
                p = r0 * (DevComplex<T>(two_c, T(0)) + emv0 * inv_c) * (T(1) / (T(2) * kap + T(1)));
            }
        } else if (kappa < 0) {
            p = DevComplex<T>(T(1), T(0));
            q = -(DevComplex<T>(zeta, T(0)) + r0 * e_tot_ha * inv_c) * (T(1) / (gamma - kap));
        } else {
            q = DevComplex<T>(T(1), T(0));
            p = (DevComplex<T>(zeta, T(0)) + r0 * (DevComplex<T>(two_c, T(0)) + e_tot_ha * inv_c)) *
                (T(1) / (gamma + kap));
        }
        if (store_wf) {
            wf_p_re[0] = static_cast<double>(p.re);
            wf_p_im[0] = static_cast<double>(p.im);
            wf_q_re[0] = static_cast<double>(q.re);
            wf_q_im[0] = static_cast<double>(q.im);
        }
        auto rhs = [&](T rr, const DevComplex<T>& vv, const DevComplex<T>& pp, const DevComplex<T>& qq,
                       DevComplex<T>& dp, DevComplex<T>& dq) {
            const DevComplex<T> emv_c = (e_tot_ha - vv) * inv_c;
            dp = -kap * pp + rr * (DevComplex<T>(two_c, T(0)) + emv_c) * qq;
            dq = kap * qq - rr * emv_c * pp;
        };
        for (int i = 0; i < i_mt; ++i) {
            const T ra = get_r(i);
            const T rb = get_r(i + 1);
            const T rm = sqrt(ra * rb);
            const DevComplex<T> va = get_v_ha(i);
            const DevComplex<T> vb = get_v_ha(i + 1);
            const DevComplex<T> vm = interp_v(i, T(0.5), rm, true);

            DevComplex<T> k1p, k1q, k2p, k2q, k3p, k3q, k4p, k4q;
            rhs(ra, va, p, q, k1p, k1q);
            rhs(rm, vm, p + T(0.5) * h * k1p, q + T(0.5) * h * k1q, k2p, k2q);
            rhs(rm, vm, p + T(0.5) * h * k2p, q + T(0.5) * h * k2q, k3p, k3q);
            rhs(rb, vb, p + h * k3p, q + h * k3q, k4p, k4q);
            p += (h * T(1.0 / 6.0)) * (k1p + T(2) * k2p + T(2) * k3p + k4p);
            q += (h * T(1.0 / 6.0)) * (k1q + T(2) * k2q + T(2) * k3q + k4q);

            const T mag = fmax(p.abs_val(), q.abs_val());
            if (mag > rescale_thresh) {
                const T inv = T(1) / mag;
                p = p * inv;
                q = q * inv;
                if (store_wf) {
                    const double dinv = static_cast<double>(inv);
                    for (int k = 0; k <= i; ++k) {
                        wf_p_re[k] *= dinv; wf_p_im[k] *= dinv;
                        wf_q_re[k] *= dinv; wf_q_im[k] *= dinv;
                    }
                }
            }
            if (store_wf) {
                wf_p_re[i + 1] = static_cast<double>(p.re);
                wf_p_im[i + 1] = static_cast<double>(p.im);
                wf_q_re[i + 1] = static_cast<double>(q.re);
                wf_q_im[i + 1] = static_cast<double>(q.im);
            }
        }
        DevComplex<T> p_mt = p;
        DevComplex<T> q_mt = q;
        const T dx_rem = log(r_mt / get_r(i_mt));
        if (dx_rem > T(1e-12) && i_mt + 1 < nr) {
            const T ra = get_r(i_mt);
            const T rb = r_mt;
            const T rm = sqrt(ra * rb);
            const DevComplex<T> va = get_v_ha(i_mt);
            const T frac = dx_rem / h;
            const DevComplex<T> vb = interp_v(i_mt, frac, rb, true);
            const DevComplex<T> vm = interp_v(i_mt, T(0.5) * frac, rm, true);
            DevComplex<T> k1p, k1q, k2p, k2q, k3p, k3q, k4p, k4q;
            rhs(ra, va, p_mt, q_mt, k1p, k1q);
            rhs(rm, vm, p_mt + T(0.5) * dx_rem * k1p, q_mt + T(0.5) * dx_rem * k1q, k2p, k2q);
            rhs(rm, vm, p_mt + T(0.5) * dx_rem * k2p, q_mt + T(0.5) * dx_rem * k2q, k3p, k3q);
            rhs(rb, vb, p_mt + dx_rem * k3p, q_mt + dx_rem * k3q, k4p, k4q);
            p_mt += (dx_rem * T(1.0 / 6.0)) * (k1p + T(2) * k2p + T(2) * k3p + k4p);
            q_mt += (dx_rem * T(1.0 / 6.0)) * (k1q + T(2) * k2q + T(2) * k3q + k4q);
        }
        *out_p_mt = p_mt;
        *out_log_d = DevComplex<T>((-kap - T(1)) / r_mt, T(0)) +
                     (DevComplex<T>(two_c, T(0)) + (e_tot_ha - v0_ha) * inv_c) * (q_mt / p_mt);
    }
}

__global__ void continuum_rk4_kernel(
    int n_tasks,
    int rel_mode,
    int precision,
    int l_promote_thresh,
    int nr,
    const int* task_ie,
    const int* task_ip,
    const int* task_l,
    const int* task_branch,
    const int* task_wf_slot,
    const int* proto_z,
    const int* proto_i_mt,
    const int* proto_i_eval_max,
    const double* proto_r_mt,
    const double* proto_h,
    const double* proto_r,
    const double* energies_ry,
    const double* v0_ha_re,
    const double* v0_ha_im,
    double ef_tr_ry,
    const double* v_re_ry,
    const double* v_im_mag_ry,
    int n_proto,
    double* out_logd_re,
    double* out_logd_im,
    double* out_pmt_re,
    double* out_pmt_im,
    double* wf_p_re,
    double* wf_p_im,
    double* wf_q_re,
    double* wf_q_im,
    int* d_promoted_count) {
    const int tid = blockIdx.x * blockDim.x + threadIdx.x;
    if (tid >= n_tasks) return;

    const int ie = task_ie[tid];
    const int ip = task_ip[tid];
    const int l = task_l[tid];
    const int branch = task_branch[tid];
    const int wf_slot = task_wf_slot[tid];
    const bool store_wf = (wf_slot >= 0);

    const int pot_off = (ie * n_proto + ip) * nr;
    const double* r_ptr = proto_r + ip * nr;
    const double* vre_ptr = v_re_ry + pot_off;
    const double* vim_ptr = v_im_mag_ry + pot_off;
    const double e_tot_ry = energies_ry[ie] + ef_tr_ry;
    const int i_mt = proto_i_mt[ip];
    const int n_valid = proto_i_eval_max[ip];
    const int z = proto_z[ip];
    const double r_mt = proto_r_mt[ip];
    const double h = proto_h[ip];

    double* wp_re = store_wf ? (wf_p_re + static_cast<size_t>(wf_slot) * nr) : nullptr;
    double* wp_im = store_wf ? (wf_p_im + static_cast<size_t>(wf_slot) * nr) : nullptr;
    double* wq_re = store_wf ? (wf_q_re + static_cast<size_t>(wf_slot) * nr) : nullptr;
    double* wq_im = store_wf ? (wf_q_im + static_cast<size_t>(wf_slot) * nr) : nullptr;

    /* Precision dispatch + auto-l centrifugal promotion for Mixed / Tensor-FP16 */
    bool use_fp64 = (precision == 0);
    if ((precision == 2 || precision == 3) && l > l_promote_thresh) {
        use_fp64 = true;
        atomicAdd(d_promoted_count, 1);
    }

    if (use_fp64) {
        const DevComplex<double> v0h(v0_ha_re[ie], v0_ha_im[ie]);
        DevComplex<double> logd, pmt;
        dev_integrate_channel<double>(
            rel_mode, l, branch, z, r_mt, i_mt, n_valid, nr, h, e_tot_ry, v0h,
            r_ptr, vre_ptr, vim_ptr, &logd, &pmt, store_wf, wp_re, wp_im, wq_re, wq_im);
        out_logd_re[tid] = logd.re;
        out_logd_im[tid] = logd.im;
        out_pmt_re[tid] = pmt.re;
        out_pmt_im[tid] = pmt.im;
    } else {
        const DevComplex<float> v0h(static_cast<float>(v0_ha_re[ie]), static_cast<float>(v0_ha_im[ie]));
        DevComplex<float> logd, pmt;
        dev_integrate_channel<float>(
            rel_mode, l, branch, z, static_cast<float>(r_mt), i_mt, n_valid, nr,
            static_cast<float>(h), static_cast<float>(e_tot_ry), v0h,
            r_ptr, vre_ptr, vim_ptr, &logd, &pmt, store_wf, wp_re, wp_im, wq_re, wq_im);
        out_logd_re[tid] = static_cast<double>(logd.re);
        out_logd_im[tid] = static_cast<double>(logd.im);
        out_pmt_re[tid] = static_cast<double>(pmt.re);
        out_pmt_im[tid] = static_cast<double>(pmt.im);
    }
}

using cd = std::complex<double>;

cd matching_tan_delta_host(cd k_eff, cd log_deriv, cd j_l, cd y_l, cd dj_l, cd dy_l) {
    const cd num = k_eff * dj_l - log_deriv * j_l;
    const cd den = k_eff * dy_l - log_deriv * y_l;
    if (std::abs(den) < 1e-300 && std::abs(num) < 1e-300) return cd(0.0, 0.0);
    return num / den;
}

cd tan_delta_to_t_host(cd tan_d, cd* out_delta) {
    const cd i_unit(0.0, 1.0);
    const cd t = tan_d / (1.0 - i_unit * tan_d);
    if (out_delta) {
        const cd s = 1.0 + 2.0 * i_unit * t;
        *out_delta = std::log(s) / (2.0 * i_unit);
    }
    return t;
}

}  // namespace

bool is_available() {
    int count = 0;
    const cudaError_t err = cudaGetDeviceCount(&count);
    return (err == cudaSuccess && count > 0);
}

bool get_device_info(
    std::string& name,
    int& sm_major,
    int& sm_minor,
    double& vram_mb) {
    int count = 0;
    if (cudaGetDeviceCount(&count) != cudaSuccess || count <= 0) {
        name.clear();
        sm_major = 0;
        sm_minor = 0;
        vram_mb = 0.0;
        return false;
    }
    int dev = 0;
    cudaGetDevice(&dev);
    cudaDeviceProp prop{};
    if (cudaGetDeviceProperties(&prop, dev) != cudaSuccess) {
        return false;
    }
    name = prop.name;
    sm_major = prop.major;
    sm_minor = prop.minor;
    vram_mb = static_cast<double>(prop.totalGlobalMem) / (1024.0 * 1024.0);
    return true;
}

int lowdin_superpose_gpu(
    const std::vector<atomic::AtomSolution>& species_atoms,
    const std::vector<int>& site_species,
    const std::vector<int>& proto_rep_site,
    const std::vector<std::vector<double>>& dist,
    int precision,
    std::vector<mt::PrototypePotential>& prototypes,
    GpuTelemetry* tel) {
    if (!is_available()) return 90;
    if (prototypes.empty()) return 0;

    const int n_proto = static_cast<int>(prototypes.size());
    const int n_sp = static_cast<int>(species_atoms.size());
    const size_t nat = site_species.size();

    cudaEvent_t ev_start{}, ev_stop{};
    cudaEventCreate(&ev_start);
    cudaEventCreate(&ev_stop);
    cudaEventRecord(ev_start);

    VramTracker vt;

    if (precision == 2 /* Mixed TF32 */ || precision == 3 /* Tensor-FP16 */) {
        /* ------------------------------------------------------------------
         * Perturbation-Split Tensor-Core Basis GEMM via cublasGemmEx
         * Group prototypes by their own species so target radial grid matches.
         * ------------------------------------------------------------------ */
        static std::mutex s_cublas_mtx;
        static cublasHandle_t s_cublas = nullptr;
        std::lock_guard<std::mutex> lock(s_cublas_mtx);
        if (!s_cublas) {
            if (cublasCreate(&s_cublas) != CUBLAS_STATUS_SUCCESS) {
                cudaEventDestroy(ev_start);
                cudaEventDestroy(ev_stop);
                return 92;
            }
        }
        cublasHandle_t handle = s_cublas;
        cublasSetMathMode(
            handle,
            (precision == 3) ? CUBLAS_TENSOR_OP_MATH : CUBLAS_TF32_TENSOR_OP_MATH);

        std::map<int, std::vector<int>> self_groups;
        for (int pid = 0; pid < n_proto; ++pid) {
            self_groups[prototypes[pid].species_index].push_back(pid);
        }

        constexpr int M = 128;

        for (const auto& [sp_self, p_list] : self_groups) {
            const int ng = static_cast<int>(p_list.size());
            const int nr_full = static_cast<int>(prototypes[p_list[0]].r.size());
            const std::vector<double>& r_dst = prototypes[p_list[0]].r;

            /* Only fill up to r <= max(r_ws) + 0.3 (strictly < d_min, avoiding neighbor nuclear cusps) */
            double r_need = 0.0;
            for (int pid : p_list) {
                r_need = std::max(r_need, std::max(prototypes[pid].r_ws_bohr, prototypes[pid].r_mt_bohr) * 1.08 + 0.25);
            }
            int nr = 0;
            while (nr < nr_full && r_dst[nr] <= r_need) ++nr;
            nr = std::min(nr_full, std::max(nr + 4, 16));

            const int ng_pad = (ng + 7) & ~7;
            const int nr_pad = (nr + 7) & ~7;

            std::vector<double> acc_dv_group(static_cast<size_t>(ng) * nr, 0.0);
            std::vector<double> acc_drho_vol_group(static_cast<size_t>(ng) * nr, 0.0);

            for (int sp_nbr = 0; sp_nbr < n_sp; ++sp_nbr) {
                if (species_atoms[sp_nbr].z == 0) continue;
                /* Collect neighbors of species sp_nbr for prototypes in this group */
                double d_min = 1e9;
                double d_max = 0.0;
                size_t total_edges = 0;
                std::vector<std::vector<double>> grp_d(ng);
                for (int g = 0; g < ng; ++g) {
                    const int rep = proto_rep_site[p_list[g]];
                    for (size_t j = 0; j < nat; ++j) {
                        if (j == static_cast<size_t>(rep)) continue;
                        if (site_species[j] != sp_nbr) continue;
                        const double d = dist[rep][j];
                        if (d <= 25.0 && d > 1e-12) {
                            grp_d[g].push_back(d);
                            if (d < d_min) d_min = d;
                            if (d > d_max) d_max = d;
                            ++total_edges;
                        }
                    }
                }
                if (total_edges == 0) continue;

                const double d_lo = std::max(0.5, d_min * 0.995);
                const double d_hi = std::min(25.001, std::max(d_lo + 0.05, d_max * 1.001));
                const double h_d = std::log(d_hi / d_lo) / static_cast<double>(M - 1);

                /* Tabulate smooth Lowdin basis B_V[M x nr] and B_rho_vol[M x nr] in FP64 */
                const auto& at_nbr = species_atoms[sp_nbr];
                std::vector<float> h_BV(static_cast<size_t>(M) * nr_pad, 0.0f);
                std::vector<float> h_Brho(static_cast<size_t>(M) * nr_pad, 0.0f);
                float max_BV = 0.0f;
                float max_Brho = 0.0f;

#ifdef _OPENMP
#pragma omp parallel for schedule(static) reduction(max : max_BV, max_Brho)
#endif
                for (int m = 0; m < M; ++m) {
                    const double dm = d_lo * std::exp(static_cast<double>(m) * h_d);
                    std::vector<double> tmp_v, tmp_rho;
                    mt::lowdin_spherical_average(at_nbr.r, at_nbr.v_coul_ry, dm, r_dst, false, tmp_v);
                    mt::lowdin_spherical_average(at_nbr.r, at_nbr.rho_rad, dm, r_dst, true, tmp_rho);
                    for (int k = 0; k < nr; ++k) {
                        const double rk = r_dst[k];
                        const float vv = static_cast<float>(tmp_v[k]);
                        const float rv = static_cast<float>(tmp_rho[k] / (4.0 * kPi * rk * rk));
                        h_BV[static_cast<size_t>(m) * nr_pad + k] = vv;
                        h_Brho[static_cast<size_t>(m) * nr_pad + k] = rv;
                        max_BV = std::max(max_BV, std::abs(vv));
                        max_Brho = std::max(max_Brho, std::abs(rv));
                    }
                }

                /* Build cubic Lagrange neighbor weight matrix W[ng_pad x M] */
                std::vector<float> h_W(static_cast<size_t>(ng_pad) * M, 0.0f);
                float max_W = 0.0f;
                for (int g = 0; g < ng; ++g) {
                    float* row = h_W.data() + static_cast<size_t>(g) * M;
                    for (double d : grp_d[g]) {
                        const double pos = std::clamp(std::log(d / d_lo) / h_d, 0.0, static_cast<double>(M - 1));
                        const int idx = std::min(static_cast<int>(pos), M - 2);
                        int m0 = (idx == 0) ? 0 : idx - 1;
                        if (m0 + 3 >= M) m0 = M - 4;
                        const double u = pos - static_cast<double>(m0);
                        const double u0 = u, u1 = u - 1.0, u2 = u - 2.0, u3 = u - 3.0;
                        row[m0 + 0] += static_cast<float>(-(u1 * u2 * u3) / 6.0);
                        row[m0 + 1] += static_cast<float>( (u0 * u2 * u3) * 0.5);
                        row[m0 + 2] += static_cast<float>(-(u0 * u1 * u3) * 0.5);
                        row[m0 + 3] += static_cast<float>( (u0 * u1 * u2) / 6.0);
                    }
                    for (int m = 0; m < M; ++m) {
                        max_W = std::max(max_W, std::abs(row[m]));
                    }
                }

                if (max_W <= 0.0f) continue;

                float *d_W = nullptr, *d_BV = nullptr, *d_Brho = nullptr;
                float *d_CV = nullptr, *d_Crho = nullptr;
                vt.alloc(&d_W, h_W.size());
                vt.alloc(&d_BV, h_BV.size());
                vt.alloc(&d_Brho, h_Brho.size());
                vt.alloc(&d_CV, static_cast<size_t>(ng_pad) * nr_pad);
                vt.alloc(&d_Crho, static_cast<size_t>(ng_pad) * nr_pad);

                cudaMemcpy(d_W, h_W.data(), h_W.size() * sizeof(float), cudaMemcpyHostToDevice);
                cudaMemcpy(d_BV, h_BV.data(), h_BV.size() * sizeof(float), cudaMemcpyHostToDevice);
                cudaMemcpy(d_Brho, h_Brho.data(), h_Brho.size() * sizeof(float), cudaMemcpyHostToDevice);

                const float alpha = 1.0f;
                const float beta = 0.0f;
                bool ok = true;

                if (precision == 3 /* Tensor-FP16 */) {
                    const float sW = (max_W > 0.0f) ? (512.0f / max_W) : 1.0f;
                    const float sBV = (max_BV > 0.0f) ? (512.0f / max_BV) : 1.0f;
                    const float sBrho = (max_Brho > 0.0f) ? (512.0f / max_Brho) : 1.0f;

                    __half *d_W16 = nullptr, *d_BV16 = nullptr, *d_Brho16 = nullptr;
                    vt.alloc(&d_W16, h_W.size());
                    vt.alloc(&d_BV16, h_BV.size());
                    vt.alloc(&d_Brho16, h_Brho.size());

                    float_to_half_kernel<<<(h_W.size() + 255) / 256, 256>>>(h_W.size(), sW, d_W, d_W16);
                    float_to_half_kernel<<<(h_BV.size() + 255) / 256, 256>>>(h_BV.size(), sBV, d_BV, d_BV16);
                    float_to_half_kernel<<<(h_Brho.size() + 255) / 256, 256>>>(h_Brho.size(), sBrho, d_Brho, d_Brho16);

                    const float aV = 1.0f / (sW * sBV);
                    const float aR = 1.0f / (sW * sBrho);
                    if (cublasGemmEx(
                            handle, CUBLAS_OP_N, CUBLAS_OP_N,
                            nr_pad, ng_pad, M,
                            &aV,
                            d_BV16, CUDA_R_16F, nr_pad,
                            d_W16, CUDA_R_16F, M,
                            &beta,
                            d_CV, CUDA_R_32F, nr_pad,
                            CUBLAS_COMPUTE_32F_FAST_16F,
                            CUBLAS_GEMM_DEFAULT_TENSOR_OP) != CUBLAS_STATUS_SUCCESS) {
                        ok = false;
                    }
                    if (ok && cublasGemmEx(
                            handle, CUBLAS_OP_N, CUBLAS_OP_N,
                            nr_pad, ng_pad, M,
                            &aR,
                            d_Brho16, CUDA_R_16F, nr_pad,
                            d_W16, CUDA_R_16F, M,
                            &beta,
                            d_Crho, CUDA_R_32F, nr_pad,
                            CUBLAS_COMPUTE_32F_FAST_16F,
                            CUBLAS_GEMM_DEFAULT_TENSOR_OP) != CUBLAS_STATUS_SUCCESS) {
                        ok = false;
                    }
                    vt.free_ptr(d_W16, h_W.size());
                    vt.free_ptr(d_BV16, h_BV.size());
                    vt.free_ptr(d_Brho16, h_Brho.size());
                } else {
                    if (cublasGemmEx(
                            handle, CUBLAS_OP_N, CUBLAS_OP_N,
                            nr_pad, ng_pad, M,
                            &alpha,
                            d_BV, CUDA_R_32F, nr_pad,
                            d_W, CUDA_R_32F, M,
                            &beta,
                            d_CV, CUDA_R_32F, nr_pad,
                            CUBLAS_COMPUTE_32F_FAST_TF32,
                            CUBLAS_GEMM_DEFAULT_TENSOR_OP) != CUBLAS_STATUS_SUCCESS) {
                        ok = false;
                    }
                    if (ok && cublasGemmEx(
                            handle, CUBLAS_OP_N, CUBLAS_OP_N,
                            nr_pad, ng_pad, M,
                            &alpha,
                            d_Brho, CUDA_R_32F, nr_pad,
                            d_W, CUDA_R_32F, M,
                            &beta,
                            d_Crho, CUDA_R_32F, nr_pad,
                            CUBLAS_COMPUTE_32F_FAST_TF32,
                            CUBLAS_GEMM_DEFAULT_TENSOR_OP) != CUBLAS_STATUS_SUCCESS) {
                        ok = false;
                    }
                }

                std::vector<float> h_CV(static_cast<size_t>(ng_pad) * nr_pad);
                std::vector<float> h_Crho(static_cast<size_t>(ng_pad) * nr_pad);
                cudaMemcpy(h_CV.data(), d_CV, h_CV.size() * sizeof(float), cudaMemcpyDeviceToHost);
                cudaMemcpy(h_Crho.data(), d_Crho, h_Crho.size() * sizeof(float), cudaMemcpyDeviceToHost);

                vt.free_ptr(d_W, h_W.size());
                vt.free_ptr(d_BV, h_BV.size());
                vt.free_ptr(d_Brho, h_Brho.size());
                vt.free_ptr(d_CV, static_cast<size_t>(ng_pad) * nr_pad);
                vt.free_ptr(d_Crho, static_cast<size_t>(ng_pad) * nr_pad);

                if (!ok) {
                    cudaEventDestroy(ev_start);
                    cudaEventDestroy(ev_stop);
                    return 92;
                }

                for (int g = 0; g < ng; ++g) {
                    for (int k = 0; k < nr; ++k) {
                        acc_dv_group[static_cast<size_t>(g) * nr + k] +=
                            static_cast<double>(h_CV[static_cast<size_t>(g) * nr_pad + k]);
                        acc_drho_vol_group[static_cast<size_t>(g) * nr + k] +=
                            static_cast<double>(h_Crho[static_cast<size_t>(g) * nr_pad + k]);
                    }
                }
            }

            /* Perturbation-split FP64 addition back onto isolated atom potential & density */
            for (int g = 0; g < ng; ++g) {
                auto& pot = prototypes[p_list[g]];
                for (int k = 0; k < nr; ++k) {
                    const double rk = pot.r[k];
                    pot.v_coul_ry[k] += acc_dv_group[static_cast<size_t>(g) * nr + k];
                    pot.rho_rad[k] += (4.0 * kPi * rk * rk) * acc_drho_vol_group[static_cast<size_t>(g) * nr + k];
                }
            }
        }
    } else {
        /* ------------------------------------------------------------------
         * Direct CUDA Kernel Path: FP64 (prec=0) or FP32 (prec=1)
         * ------------------------------------------------------------------ */
        std::vector<int> sp_n(n_sp), sp_off(n_sp);
        std::vector<double> sp_r0(n_sp), sp_rtail(n_sp), sp_inv_h(n_sp);
        std::vector<double> all_fv, all_frho, all_gv, all_grho;
        for (int s = 0; s < n_sp; ++s) {
            const auto& at = species_atoms[s];
            const int ns = static_cast<int>(at.r.size());
            sp_n[s] = ns;
            sp_off[s] = static_cast<int>(all_fv.size());
            sp_r0[s] = at.r.front();
            sp_rtail[s] = at.r.back();
            sp_inv_h[s] = static_cast<double>(ns - 1) / std::log(at.r.back() / at.r.front());
            std::vector<double> fv, frho, gv, grho;
            build_species_tables(at, fv, frho, gv, grho);
            all_fv.insert(all_fv.end(), fv.begin(), fv.end());
            all_frho.insert(all_frho.end(), frho.begin(), frho.end());
            all_gv.insert(all_gv.end(), gv.begin(), gv.end());
            all_grho.insert(all_grho.end(), grho.begin(), grho.end());
        }

        int max_nr = 0;
        std::vector<int> proto_nr(n_proto), proto_off(n_proto);
        std::vector<double> all_r_dst;
        for (int pid = 0; pid < n_proto; ++pid) {
            const int nr = static_cast<int>(prototypes[pid].r.size());
            proto_nr[pid] = nr;
            proto_off[pid] = static_cast<int>(all_r_dst.size());
            if (nr > max_nr) max_nr = nr;
            all_r_dst.insert(all_r_dst.end(), prototypes[pid].r.begin(), prototypes[pid].r.end());
        }

        std::vector<int> csr_offsets(n_proto + 1, 0);
        std::vector<int> csr_sp;
        std::vector<double> csr_d;
        for (int pid = 0; pid < n_proto; ++pid) {
            const size_t rep = static_cast<size_t>(proto_rep_site[pid]);
            for (size_t j = 0; j < nat; ++j) {
                if (j == rep || species_atoms[site_species[j]].z == 0) continue;
                const double d = dist[rep][j];
                if (d <= 25.0 && d > 1e-12) {
                    csr_sp.push_back(site_species[j]);
                    csr_d.push_back(d);
                }
            }
            csr_offsets[pid + 1] = static_cast<int>(csr_sp.size());
        }

        if (!csr_sp.empty()) {
            int *d_p_nr = nullptr, *d_p_off = nullptr, *d_csr_off = nullptr, *d_csr_sp = nullptr;
            int *d_sp_n = nullptr, *d_sp_off = nullptr;
            vt.alloc(&d_p_nr, n_proto);
            vt.alloc(&d_p_off, n_proto);
            vt.alloc(&d_csr_off, n_proto + 1);
            vt.alloc(&d_csr_sp, csr_sp.size());
            vt.alloc(&d_sp_n, n_sp);
            vt.alloc(&d_sp_off, n_sp);

            cudaMemcpy(d_p_nr, proto_nr.data(), n_proto * sizeof(int), cudaMemcpyHostToDevice);
            cudaMemcpy(d_p_off, proto_off.data(), n_proto * sizeof(int), cudaMemcpyHostToDevice);
            cudaMemcpy(d_csr_off, csr_offsets.data(), (n_proto + 1) * sizeof(int), cudaMemcpyHostToDevice);
            cudaMemcpy(d_csr_sp, csr_sp.data(), csr_sp.size() * sizeof(int), cudaMemcpyHostToDevice);
            cudaMemcpy(d_sp_n, sp_n.data(), n_sp * sizeof(int), cudaMemcpyHostToDevice);
            cudaMemcpy(d_sp_off, sp_off.data(), n_sp * sizeof(int), cudaMemcpyHostToDevice);

            const int total_threads = n_proto * max_nr;
            const int block = 256;
            const int grid = (total_threads + block - 1) / block;

            if (precision == 0 /* FP64 */) {
                double *d_rdst = nullptr, *d_csrd = nullptr;
                double *d_sr0 = nullptr, *d_srt = nullptr, *d_sih = nullptr;
                double *d_fv = nullptr, *d_frho = nullptr, *d_gv = nullptr, *d_grho = nullptr;
                double *d_dv = nullptr, *d_drho = nullptr;
                vt.alloc(&d_rdst, all_r_dst.size());
                vt.alloc(&d_csrd, csr_d.size());
                vt.alloc(&d_sr0, n_sp);
                vt.alloc(&d_srt, n_sp);
                vt.alloc(&d_sih, n_sp);
                vt.alloc(&d_fv, all_fv.size());
                vt.alloc(&d_frho, all_frho.size());
                vt.alloc(&d_gv, all_gv.size());
                vt.alloc(&d_grho, all_grho.size());
                vt.alloc(&d_dv, all_r_dst.size());
                vt.alloc(&d_drho, all_r_dst.size());

                cudaMemcpy(d_rdst, all_r_dst.data(), all_r_dst.size() * sizeof(double), cudaMemcpyHostToDevice);
                cudaMemcpy(d_csrd, csr_d.data(), csr_d.size() * sizeof(double), cudaMemcpyHostToDevice);
                cudaMemcpy(d_sr0, sp_r0.data(), n_sp * sizeof(double), cudaMemcpyHostToDevice);
                cudaMemcpy(d_srt, sp_rtail.data(), n_sp * sizeof(double), cudaMemcpyHostToDevice);
                cudaMemcpy(d_sih, sp_inv_h.data(), n_sp * sizeof(double), cudaMemcpyHostToDevice);
                cudaMemcpy(d_fv, all_fv.data(), all_fv.size() * sizeof(double), cudaMemcpyHostToDevice);
                cudaMemcpy(d_frho, all_frho.data(), all_frho.size() * sizeof(double), cudaMemcpyHostToDevice);
                cudaMemcpy(d_gv, all_gv.data(), all_gv.size() * sizeof(double), cudaMemcpyHostToDevice);
                cudaMemcpy(d_grho, all_grho.data(), all_grho.size() * sizeof(double), cudaMemcpyHostToDevice);

                lowdin_direct_kernel<double><<<grid, block>>>(
                    n_proto, max_nr, d_p_nr, d_p_off, d_rdst,
                    d_csr_off, d_csr_sp, d_csrd,
                    d_sp_n, d_sp_off, d_sr0, d_srt, d_sih,
                    d_fv, d_frho, d_gv, d_grho, d_dv, d_drho);

                std::vector<double> h_dv(all_r_dst.size()), h_drho(all_r_dst.size());
                cudaMemcpy(h_dv.data(), d_dv, h_dv.size() * sizeof(double), cudaMemcpyDeviceToHost);
                cudaMemcpy(h_drho.data(), d_drho, h_drho.size() * sizeof(double), cudaMemcpyDeviceToHost);

                for (int pid = 0; pid < n_proto; ++pid) {
                    const int off = proto_off[pid];
                    const int nr = proto_nr[pid];
                    for (int k = 0; k < nr; ++k) {
                        prototypes[pid].v_coul_ry[k] += h_dv[off + k];
                        prototypes[pid].rho_rad[k] += h_drho[off + k];
                    }
                }

                vt.free_ptr(d_rdst, all_r_dst.size());
                vt.free_ptr(d_csrd, csr_d.size());
                vt.free_ptr(d_sr0, n_sp);
                vt.free_ptr(d_srt, n_sp);
                vt.free_ptr(d_sih, n_sp);
                vt.free_ptr(d_fv, all_fv.size());
                vt.free_ptr(d_frho, all_frho.size());
                vt.free_ptr(d_gv, all_gv.size());
                vt.free_ptr(d_grho, all_grho.size());
                vt.free_ptr(d_dv, all_r_dst.size());
                vt.free_ptr(d_drho, all_r_dst.size());
            } else {
                auto to_f = [](const std::vector<double>& v) {
                    std::vector<float> out(v.size());
                    for (size_t i = 0; i < v.size(); ++i) out[i] = static_cast<float>(v[i]);
                    return out;
                };
                std::vector<float> f_rdst = to_f(all_r_dst), f_csrd = to_f(csr_d);
                std::vector<float> f_sr0 = to_f(sp_r0), f_srt = to_f(sp_rtail), f_sih = to_f(sp_inv_h);
                std::vector<float> f_fv = to_f(all_fv), f_frho = to_f(all_frho);
                std::vector<float> f_gv = to_f(all_gv), f_grho = to_f(all_grho);

                float *d_rdst = nullptr, *d_csrd = nullptr;
                float *d_sr0 = nullptr, *d_srt = nullptr, *d_sih = nullptr;
                float *d_fv = nullptr, *d_frho = nullptr, *d_gv = nullptr, *d_grho = nullptr;
                float *d_dv = nullptr, *d_drho = nullptr;
                vt.alloc(&d_rdst, f_rdst.size());
                vt.alloc(&d_csrd, f_csrd.size());
                vt.alloc(&d_sr0, n_sp);
                vt.alloc(&d_srt, n_sp);
                vt.alloc(&d_sih, n_sp);
                vt.alloc(&d_fv, f_fv.size());
                vt.alloc(&d_frho, f_frho.size());
                vt.alloc(&d_gv, f_gv.size());
                vt.alloc(&d_grho, f_grho.size());
                vt.alloc(&d_dv, f_rdst.size());
                vt.alloc(&d_drho, f_rdst.size());

                cudaMemcpy(d_rdst, f_rdst.data(), f_rdst.size() * sizeof(float), cudaMemcpyHostToDevice);
                cudaMemcpy(d_csrd, f_csrd.data(), f_csrd.size() * sizeof(float), cudaMemcpyHostToDevice);
                cudaMemcpy(d_sr0, f_sr0.data(), n_sp * sizeof(float), cudaMemcpyHostToDevice);
                cudaMemcpy(d_srt, f_srt.data(), n_sp * sizeof(float), cudaMemcpyHostToDevice);
                cudaMemcpy(d_sih, f_sih.data(), n_sp * sizeof(float), cudaMemcpyHostToDevice);
                cudaMemcpy(d_fv, f_fv.data(), f_fv.size() * sizeof(float), cudaMemcpyHostToDevice);
                cudaMemcpy(d_frho, f_frho.data(), f_frho.size() * sizeof(float), cudaMemcpyHostToDevice);
                cudaMemcpy(d_gv, f_gv.data(), f_gv.size() * sizeof(float), cudaMemcpyHostToDevice);
                cudaMemcpy(d_grho, f_grho.data(), f_grho.size() * sizeof(float), cudaMemcpyHostToDevice);

                lowdin_direct_kernel<float><<<grid, block>>>(
                    n_proto, max_nr, d_p_nr, d_p_off, d_rdst,
                    d_csr_off, d_csr_sp, d_csrd,
                    d_sp_n, d_sp_off, d_sr0, d_srt, d_sih,
                    d_fv, d_frho, d_gv, d_grho, d_dv, d_drho);

                std::vector<float> h_dv(f_rdst.size()), h_drho(f_rdst.size());
                cudaMemcpy(h_dv.data(), d_dv, h_dv.size() * sizeof(float), cudaMemcpyDeviceToHost);
                cudaMemcpy(h_drho.data(), d_drho, h_drho.size() * sizeof(float), cudaMemcpyDeviceToHost);

                for (int pid = 0; pid < n_proto; ++pid) {
                    const int off = proto_off[pid];
                    const int nr = proto_nr[pid];
                    for (int k = 0; k < nr; ++k) {
                        prototypes[pid].v_coul_ry[k] += static_cast<double>(h_dv[off + k]);
                        prototypes[pid].rho_rad[k] += static_cast<double>(h_drho[off + k]);
                    }
                }

                vt.free_ptr(d_rdst, f_rdst.size());
                vt.free_ptr(d_csrd, f_csrd.size());
                vt.free_ptr(d_sr0, n_sp);
                vt.free_ptr(d_srt, n_sp);
                vt.free_ptr(d_sih, n_sp);
                vt.free_ptr(d_fv, f_fv.size());
                vt.free_ptr(d_frho, f_frho.size());
                vt.free_ptr(d_gv, f_gv.size());
                vt.free_ptr(d_grho, f_grho.size());
                vt.free_ptr(d_dv, f_rdst.size());
                vt.free_ptr(d_drho, f_rdst.size());
            }

            vt.free_ptr(d_p_nr, n_proto);
            vt.free_ptr(d_p_off, n_proto);
            vt.free_ptr(d_csr_off, n_proto + 1);
            vt.free_ptr(d_csr_sp, csr_sp.size());
            vt.free_ptr(d_sp_n, n_sp);
            vt.free_ptr(d_sp_off, n_sp);
        }
    }

    cudaEventRecord(ev_stop);
    cudaEventSynchronize(ev_stop);
    float elapsed_ms = 0.0f;
    cudaEventElapsedTime(&elapsed_ms, ev_start, ev_stop);
    cudaEventDestroy(ev_start);
    cudaEventDestroy(ev_stop);

    if (tel) {
        tel->backend_used = 1;
        tel->precision_used = precision;
        tel->mt_gpu_ms = static_cast<double>(elapsed_ms);
        tel->peak_vram_mb = std::max(tel->peak_vram_mb, vt.peak_mb());
    }
    return 0;
}

int compute_tmatrix_gpu(
    const mt::MuffinTinModel& mt,
    const std::vector<double>& energies_ry,
    const cont::ContinuumOptions& opt,
    int precision,
    cont::TMatrixSolution& out_sol,
    GpuTelemetry* tel) {
    if (!is_available()) return 90;
    if (mt.prototypes.empty() || energies_ry.empty()) return 1;

    const int n_e = static_cast<int>(energies_ry.size());
    const int n_p = static_cast<int>(mt.prototypes.size());
    const int nr = static_cast<int>(mt.prototypes[0].r.size());
    for (int ip = 1; ip < n_p; ++ip) {
        if (static_cast<int>(mt.prototypes[ip].r.size()) != nr) return 93;
    }

    cudaEvent_t ev_start{}, ev_stop{};
    cudaEventCreate(&ev_start);
    cudaEventCreate(&ev_stop);
    cudaEventRecord(ev_start);

    out_sol = cont::TMatrixSolution{};
    out_sol.options = opt;
    out_sol.energies_ry = energies_ry;
    out_sol.n_energies = n_e;
    out_sol.n_prototypes = n_p;
    out_sol.table.resize(static_cast<size_t>(n_e) * static_cast<size_t>(n_p));
    out_sol.k_eff_per_energy.resize(static_cast<size_t>(n_e));
    out_sol.v0_ry_per_energy.resize(static_cast<size_t>(n_e));

    /* 1. Compute global/per-energy v0_ry and k_eff on host in FP64 */
    double vx_static = 0.0;
    mt::eval_exchange_correlation(mt::XcType::XAlphaReal, mt.rs_int, 0.0, mt.alpha_xalpha, &vx_static, nullptr);
    const double gamma = std::max(0.0, opt.gamma_ry);
    const double c_au = TARIS_SPEED_OF_LIGHT_AU;

    std::vector<cd> v0_ry_vec(n_e), k_eff_vec(n_e);
    std::vector<double> v0_ha_re(n_e), v0_ha_im(n_e), imfp_vim_ry(n_e, -1.0);
    bool has_imfp_override = false;

    for (int ie = 0; ie < n_e; ++ie) {
        double v0_re_xc = 0.0, v0_im_xc = 0.0;
        mt::eval_exchange_correlation(mt.xc, mt.rs_int, energies_ry[ie], mt.alpha_xalpha, &v0_re_xc, &v0_im_xc);
        const double v0_re_val = (mt.v_cons_ry - vx_static) + v0_re_xc + opt.v0_shift_ry;
        const double e_tot_val = energies_ry[ie] + mt.ef_tr_ry;
        double vim_total = gamma + v0_im_xc;
        if (static_cast<size_t>(ie) < opt.imfp_override_bohr.size() &&
            opt.imfp_override_bohr[static_cast<size_t>(ie)] > 0.0) {
            vim_total = cont::imfp_bohr_to_vim_ry(
                e_tot_val, v0_re_val, opt.imfp_override_bohr[static_cast<size_t>(ie)], opt.mode);
            imfp_vim_ry[ie] = vim_total;
            has_imfp_override = true;
        }
        const cd v0_ry(v0_re_val, -vim_total);
        v0_ry_vec[ie] = v0_ry;
        out_sol.v0_ry_per_energy[ie] = v0_ry;
        v0_ha_re[ie] = 0.5 * v0_ry.real();
        v0_ha_im[ie] = 0.5 * v0_ry.imag();

        const cd e_tot_ry(e_tot_val, 0.0);
        const cd de_ry = e_tot_ry - v0_ry;
        cd k2 = de_ry;
        if (opt.mode != cont::RelativisticMode::NR) {
            const cd de_ha = 0.5 * de_ry;
            k2 = de_ry * (1.0 + de_ha / (2.0 * c_au * c_au));
        }
        cd k_eff = std::sqrt(k2);
        if (k_eff.imag() < 0.0) k_eff = -k_eff;
        if (std::abs(k_eff) < 1e-6) k_eff = cd(1e-6, 0.0);
        k_eff_vec[ie] = k_eff;
        out_sol.k_eff_per_energy[ie] = k_eff;
    }

    int l_max_ke_override = -1;
    if (opt.lmax_mode == cont::LmaxMode::MaxKe) {
        const double e_max = *std::max_element(energies_ry.begin(), energies_ry.end());
        double r_max_mt = 0.0;
        for (const auto& p : mt.prototypes) r_max_mt = std::max(r_max_mt, p.r_mt_bohr);
        const double k_approx = std::sqrt(std::max(1.0, e_max + mt.ef_tr_ry - (mt.v_cons_ry + opt.v0_shift_ry)));
        l_max_ke_override = std::clamp(
            static_cast<int>(std::ceil(k_approx * r_max_mt)) + 8,
            4,
            std::clamp(opt.max_tl, 0, 64));
    }

    /* 2. Build prototype metadata and flatten task list (ie, ip, l, branch) */
    std::vector<int> proto_z(n_p), proto_imt(n_p), proto_ieval(n_p);
    std::vector<double> proto_rmt(n_p), proto_h(n_p);
    std::vector<double> proto_r(static_cast<size_t>(n_p) * nr);
    std::vector<double> proto_rho(static_cast<size_t>(n_p) * nr);
    std::vector<double> proto_vcoul(static_cast<size_t>(n_p) * nr);

    for (int ip = 0; ip < n_p; ++ip) {
        const auto& p = mt.prototypes[ip];
        proto_z[ip] = p.z;
        size_t i_mt = 0;
        while (i_mt + 1 < static_cast<size_t>(nr) && p.r[i_mt + 1] <= p.r_mt_bohr) ++i_mt;
        proto_imt[ip] = static_cast<int>(i_mt);
        proto_ieval[ip] = std::min(nr, static_cast<int>(i_mt) + 3);
        proto_rmt[ip] = p.r_mt_bohr;
        proto_h[ip] = std::log(p.r.back() / p.r.front()) / static_cast<double>(nr - 1);
        std::copy(p.r.begin(), p.r.end(), proto_r.begin() + static_cast<size_t>(ip) * nr);
        std::copy(p.rho_rad.begin(), p.rho_rad.end(), proto_rho.begin() + static_cast<size_t>(ip) * nr);
        std::copy(p.v_coul_ry.begin(), p.v_coul_ry.end(), proto_vcoul.begin() + static_cast<size_t>(ip) * nr);
    }

    const int rel_mode_i = static_cast<int>(opt.mode);
    std::vector<int> entry_lcap(static_cast<size_t>(n_e) * n_p, 0);
    std::vector<int> entry_task_offset(static_cast<size_t>(n_e) * n_p, 0);
    std::vector<int> task_ie, task_ip, task_l, task_branch, task_wf_slot;
    int wf_slot_count = 0;

    for (int ie = 0; ie < n_e; ++ie) {
        for (int ip = 0; ip < n_p; ++ip) {
            const int l_cap = (l_max_ke_override >= 0)
                ? std::clamp(l_max_ke_override, 0, 64)
                : cont::choose_energy_lmax(mt.prototypes[ip], k_eff_vec[ie].real(), opt);
            const size_t eidx = static_cast<size_t>(ie) * n_p + ip;
            entry_lcap[eidx] = l_cap;
            entry_task_offset[eidx] = static_cast<int>(task_ie.size());

            const bool keep_wf_proto = mt.prototypes[ip].is_absorber || (n_p <= 8);
            for (int l = 0; l <= l_cap; ++l) {
                task_ie.push_back(ie);
                task_ip.push_back(ip);
                task_l.push_back(l);
                task_branch.push_back(0);
                if (keep_wf_proto && l <= 6) {
                    task_wf_slot.push_back(wf_slot_count++);
                } else {
                    task_wf_slot.push_back(-1);
                }
                if (rel_mode_i == 2 /* SO */ && l >= 1) {
                    task_ie.push_back(ie);
                    task_ip.push_back(ip);
                    task_l.push_back(l);
                    task_branch.push_back(1);
                    if (keep_wf_proto && l <= 6) {
                        task_wf_slot.push_back(wf_slot_count++);
                    } else {
                        task_wf_slot.push_back(-1);
                    }
                }
            }
        }
    }

    const int n_tasks = static_cast<int>(task_ie.size());
    const size_t n_pot = static_cast<size_t>(n_e) * n_p * nr;

    VramTracker vt;
    int *d_proto_z = nullptr, *d_proto_imt = nullptr, *d_proto_ieval = nullptr;
    double *d_proto_rmt = nullptr, *d_proto_h = nullptr;
    double *d_proto_r = nullptr, *d_proto_rho = nullptr, *d_proto_vcoul = nullptr;
    double *d_energies = nullptr, *d_imfp_vim = nullptr, *d_v0_re = nullptr, *d_v0_im = nullptr;
    double *d_vre = nullptr, *d_vim = nullptr;

    vt.alloc(&d_proto_z, n_p);
    vt.alloc(&d_proto_imt, n_p);
    vt.alloc(&d_proto_ieval, n_p);
    vt.alloc(&d_proto_rmt, n_p);
    vt.alloc(&d_proto_h, n_p);
    vt.alloc(&d_proto_r, proto_r.size());
    vt.alloc(&d_proto_rho, proto_rho.size());
    vt.alloc(&d_proto_vcoul, proto_vcoul.size());
    vt.alloc(&d_energies, n_e);
    vt.alloc(&d_imfp_vim, n_e);
    vt.alloc(&d_v0_re, n_e);
    vt.alloc(&d_v0_im, n_e);
    vt.alloc(&d_vre, n_pot);
    vt.alloc(&d_vim, n_pot);

    cudaMemcpy(d_proto_z, proto_z.data(), n_p * sizeof(int), cudaMemcpyHostToDevice);
    cudaMemcpy(d_proto_imt, proto_imt.data(), n_p * sizeof(int), cudaMemcpyHostToDevice);
    cudaMemcpy(d_proto_ieval, proto_ieval.data(), n_p * sizeof(int), cudaMemcpyHostToDevice);
    cudaMemcpy(d_proto_rmt, proto_rmt.data(), n_p * sizeof(double), cudaMemcpyHostToDevice);
    cudaMemcpy(d_proto_h, proto_h.data(), n_p * sizeof(double), cudaMemcpyHostToDevice);
    cudaMemcpy(d_proto_r, proto_r.data(), proto_r.size() * sizeof(double), cudaMemcpyHostToDevice);
    cudaMemcpy(d_proto_rho, proto_rho.data(), proto_rho.size() * sizeof(double), cudaMemcpyHostToDevice);
    cudaMemcpy(d_proto_vcoul, proto_vcoul.data(), proto_vcoul.size() * sizeof(double), cudaMemcpyHostToDevice);
    cudaMemcpy(d_energies, energies_ry.data(), n_e * sizeof(double), cudaMemcpyHostToDevice);
    cudaMemcpy(d_imfp_vim, imfp_vim_ry.data(), n_e * sizeof(double), cudaMemcpyHostToDevice);
    cudaMemcpy(d_v0_re, v0_ha_re.data(), n_e * sizeof(double), cudaMemcpyHostToDevice);
    cudaMemcpy(d_v0_im, v0_ha_im.data(), n_e * sizeof(double), cudaMemcpyHostToDevice);

    /* Stage 2A: Batched V_opt kernel */
    {
        const int block = 256;
        const int grid = static_cast<int>((n_pot + block - 1) / block);
        const int xc_i = static_cast<int>(mt.xc);
        if (precision == 0) {
            eval_vopt_kernel<double><<<grid, block>>>(
                n_e, n_p, nr, xc_i, mt.alpha_xalpha, gamma,
                d_energies, d_imfp_vim, d_proto_ieval, d_proto_r, d_proto_rho, d_proto_vcoul, d_vre, d_vim);
        } else {
            eval_vopt_kernel<float><<<grid, block>>>(
                n_e, n_p, nr, xc_i, static_cast<float>(mt.alpha_xalpha), static_cast<float>(gamma),
                d_energies, d_imfp_vim, d_proto_ieval, d_proto_r, d_proto_rho, d_proto_vcoul, d_vre, d_vim);
        }
    }

    int *d_tie = nullptr, *d_tip = nullptr, *d_tl = nullptr, *d_tbr = nullptr, *d_twf = nullptr;
    double *d_ldre = nullptr, *d_ldim = nullptr, *d_pmre = nullptr, *d_pmim = nullptr;
    double *d_wf_pre = nullptr, *d_wf_pim = nullptr, *d_wf_qre = nullptr, *d_wf_qim = nullptr;
    int *d_prom = nullptr;

    vt.alloc(&d_tie, n_tasks);
    vt.alloc(&d_tip, n_tasks);
    vt.alloc(&d_tl, n_tasks);
    vt.alloc(&d_tbr, n_tasks);
    vt.alloc(&d_twf, n_tasks);
    vt.alloc(&d_ldre, n_tasks);
    vt.alloc(&d_ldim, n_tasks);
    vt.alloc(&d_pmre, n_tasks);
    vt.alloc(&d_pmim, n_tasks);
    vt.alloc(&d_prom, 1);

    const size_t wf_elems = static_cast<size_t>(std::max(1, wf_slot_count)) * nr;
    if (wf_slot_count > 0) {
        vt.alloc(&d_wf_pre, wf_elems);
        vt.alloc(&d_wf_pim, wf_elems);
        vt.alloc(&d_wf_qre, wf_elems);
        vt.alloc(&d_wf_qim, wf_elems);
        cudaMemset(d_wf_pre, 0, wf_elems * sizeof(double));
        cudaMemset(d_wf_pim, 0, wf_elems * sizeof(double));
        cudaMemset(d_wf_qre, 0, wf_elems * sizeof(double));
        cudaMemset(d_wf_qim, 0, wf_elems * sizeof(double));
    }

    cudaMemcpy(d_tie, task_ie.data(), n_tasks * sizeof(int), cudaMemcpyHostToDevice);
    cudaMemcpy(d_tip, task_ip.data(), n_tasks * sizeof(int), cudaMemcpyHostToDevice);
    cudaMemcpy(d_tl, task_l.data(), n_tasks * sizeof(int), cudaMemcpyHostToDevice);
    cudaMemcpy(d_tbr, task_branch.data(), n_tasks * sizeof(int), cudaMemcpyHostToDevice);
    cudaMemcpy(d_twf, task_wf_slot.data(), n_tasks * sizeof(int), cudaMemcpyHostToDevice);
    cudaMemset(d_prom, 0, sizeof(int));

    /* Stage 2B: Batched Continuum RK4 kernel with auto-l centrifugal promotion */
    {
        const int l_promote_thresh = (opt.l_promote_cutoff >= 0) ? opt.l_promote_cutoff : 14;
        const int block = 128;
        const int grid = (n_tasks + block - 1) / block;
        continuum_rk4_kernel<<<grid, block>>>(
            n_tasks, rel_mode_i, precision, l_promote_thresh, nr,
            d_tie, d_tip, d_tl, d_tbr, d_twf,
            d_proto_z, d_proto_imt, d_proto_ieval, d_proto_rmt, d_proto_h, d_proto_r,
            d_energies, d_v0_re, d_v0_im, mt.ef_tr_ry, d_vre, d_vim, n_p,
            d_ldre, d_ldim, d_pmre, d_pmim,
            d_wf_pre, d_wf_pim, d_wf_qre, d_wf_qim, d_prom);
    }

    std::vector<double> h_ldre(n_tasks), h_ldim(n_tasks), h_pmre(n_tasks), h_pmim(n_tasks);
    cudaMemcpy(h_ldre.data(), d_ldre, n_tasks * sizeof(double), cudaMemcpyDeviceToHost);
    cudaMemcpy(h_ldim.data(), d_ldim, n_tasks * sizeof(double), cudaMemcpyDeviceToHost);
    cudaMemcpy(h_pmre.data(), d_pmre, n_tasks * sizeof(double), cudaMemcpyDeviceToHost);
    cudaMemcpy(h_pmim.data(), d_pmim, n_tasks * sizeof(double), cudaMemcpyDeviceToHost);

    int h_promoted = 0;
    cudaMemcpy(&h_promoted, d_prom, sizeof(int), cudaMemcpyDeviceToHost);

    std::vector<double> h_wf_pre, h_wf_pim, h_wf_qre, h_wf_qim;
    if (wf_slot_count > 0) {
        h_wf_pre.resize(wf_elems);
        h_wf_pim.resize(wf_elems);
        h_wf_qre.resize(wf_elems);
        h_wf_qim.resize(wf_elems);
        cudaMemcpy(h_wf_pre.data(), d_wf_pre, wf_elems * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(h_wf_pim.data(), d_wf_pim, wf_elems * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(h_wf_qre.data(), d_wf_qre, wf_elems * sizeof(double), cudaMemcpyDeviceToHost);
        cudaMemcpy(h_wf_qim.data(), d_wf_qim, wf_elems * sizeof(double), cudaMemcpyDeviceToHost);
    }

    vt.free_ptr(d_proto_z, n_p);
    vt.free_ptr(d_proto_imt, n_p);
    vt.free_ptr(d_proto_ieval, n_p);
    vt.free_ptr(d_proto_rmt, n_p);
    vt.free_ptr(d_proto_h, n_p);
    vt.free_ptr(d_proto_r, proto_r.size());
    vt.free_ptr(d_proto_rho, proto_rho.size());
    vt.free_ptr(d_proto_vcoul, proto_vcoul.size());
    vt.free_ptr(d_energies, n_e);
    vt.free_ptr(d_imfp_vim, n_e);
    vt.free_ptr(d_v0_re, n_e);
    vt.free_ptr(d_v0_im, n_e);
    vt.free_ptr(d_vre, n_pot);
    vt.free_ptr(d_vim, n_pot);
    vt.free_ptr(d_tie, n_tasks);
    vt.free_ptr(d_tip, n_tasks);
    vt.free_ptr(d_tl, n_tasks);
    vt.free_ptr(d_tbr, n_tasks);
    vt.free_ptr(d_twf, n_tasks);
    vt.free_ptr(d_ldre, n_tasks);
    vt.free_ptr(d_ldim, n_tasks);
    vt.free_ptr(d_pmre, n_tasks);
    vt.free_ptr(d_pmim, n_tasks);
    vt.free_ptr(d_prom, 1);
    if (wf_slot_count > 0) {
        vt.free_ptr(d_wf_pre, wf_elems);
        vt.free_ptr(d_wf_pim, wf_elems);
        vt.free_ptr(d_wf_qre, wf_elems);
        vt.free_ptr(d_wf_qim, wf_elems);
    }

    /* 3. Host FP64 Bessel matching & wavefunction normalization */
    const cd i_unit(0.0, 1.0);
    const bool is_real_pot = opt.real_phases_only || ((!has_imfp_override) && (opt.gamma_ry <= 0.0) && (
        mt.xc == mt::XcType::XAlphaReal ||
        mt.xc == mt::XcType::DiracHaraReal ||
        mt.xc == mt::XcType::HedinLundqvistReal));
    double max_u = 0.0;
    int global_l = 0;

    for (int ie = 0; ie < n_e; ++ie) {
        const cd k_eff = k_eff_vec[ie];
        const cd v0_ry = v0_ry_vec[ie];

        for (int ip = 0; ip < n_p; ++ip) {
            const size_t eidx = static_cast<size_t>(ie) * n_p + ip;
            const int l_cap = entry_lcap[eidx];
            const double r_mt = proto_rmt[ip];
            const int i_mt = proto_imt[ip];
            const cd z_mt = k_eff * r_mt;

            std::vector<double> jr(l_cap + 1), ji(l_cap + 1), yr(l_cap + 1), yi(l_cap + 1);
            std::vector<double> djr(l_cap + 1), dji(l_cap + 1), dyr(l_cap + 1), dyi(l_cap + 1);
            detail::complex_bessel_jy_impl(
                z_mt.real(), z_mt.imag(), l_cap,
                jr.data(), ji.data(), yr.data(), yi.data(),
                djr.data(), dji.data(), dyr.data(), dyi.data());

            cont::PrototypeEnergyScattering ent{};
            ent.proto_idx = ip;
            ent.energy_idx = ie;
            ent.e_kin_ry = energies_ry[ie];
            ent.k_eff = k_eff;
            ent.v0_ry = v0_ry;

            int t_cursor = entry_task_offset[eidx];
            int consecutive_small = 0;

            for (int l = 0; l <= l_cap; ++l) {
                const cd j_l(jr[l], ji[l]);
                const cd y_l(yr[l], yi[l]);
                const cd dj_l(djr[l], dji[l]);
                const cd dy_l(dyr[l], dyi[l]);
                const cd h_plus = j_l + i_unit * y_l;

                cont::EnergyChannelResult ch{};
                ch.l = l;

                const int idx0 = t_cursor++;
                const cd log_d0(h_ldre[idx0], h_ldim[idx0]);
                const cd p_mt0(h_pmre[idx0], h_pmim[idx0]);
                const cd tan_d0 = matching_tan_delta_host(k_eff, log_d0, j_l, y_l, dj_l, dy_l);
                ch.t = tan_delta_to_t_host(tan_d0, &ch.delta);
                if (opt.real_phases_only) {
                    const double dre = ch.delta.real();
                    ch.delta = cd(dre, 0.0);
                    ch.t = cd(std::cos(dre), std::sin(dre)) * std::sin(dre);
                }

                if (task_wf_slot[idx0] >= 0) {
                    const size_t base = static_cast<size_t>(task_wf_slot[idx0]) * nr;
                    const cd ext_mt = r_mt * (j_l + i_unit * ch.t * h_plus);
                    const cd norm = (std::abs(p_mt0) > 1e-300) ? (ext_mt / p_mt0) : cd(1.0, 0.0);
                    ch.p_plus.assign(nr, cd(0.0, 0.0));
                    ch.q_plus.assign(nr, cd(0.0, 0.0));
                    for (int k = 0; k <= i_mt; ++k) {
                        ch.p_plus[k] = cd(h_wf_pre[base + k], h_wf_pim[base + k]) * norm;
                        ch.q_plus[k] = cd(h_wf_qre[base + k], h_wf_qim[base + k]) * norm;
                    }
                }

                if (opt.mode == cont::RelativisticMode::SO && l >= 1) {
                    const int idx1 = t_cursor++;
                    const cd log_d1(h_ldre[idx1], h_ldim[idx1]);
                    const cd p_mt1(h_pmre[idx1], h_pmim[idx1]);
                    const cd tan_d1 = matching_tan_delta_host(k_eff, log_d1, j_l, y_l, dj_l, dy_l);
                    ch.t_minus = tan_delta_to_t_host(tan_d1, &ch.delta_minus);
                    if (opt.real_phases_only) {
                        const double dre = ch.delta_minus.real();
                        ch.delta_minus = cd(dre, 0.0);
                        ch.t_minus = cd(std::cos(dre), std::sin(dre)) * std::sin(dre);
                    }
                    if (task_wf_slot[idx1] >= 0) {
                        const size_t base = static_cast<size_t>(task_wf_slot[idx1]) * nr;
                        const cd ext_mt = r_mt * (j_l + i_unit * ch.t_minus * h_plus);
                        const cd norm = (std::abs(p_mt1) > 1e-300) ? (ext_mt / p_mt1) : cd(1.0, 0.0);
                        ch.p_minus.assign(nr, cd(0.0, 0.0));
                        ch.q_minus.assign(nr, cd(0.0, 0.0));
                        for (int k = 0; k <= i_mt; ++k) {
                            ch.p_minus[k] = cd(h_wf_pre[base + k], h_wf_pim[base + k]) * norm;
                            ch.q_minus[k] = cd(h_wf_qre[base + k], h_wf_qim[base + k]) * norm;
                        }
                    }
                } else if (opt.mode == cont::RelativisticMode::SO && l == 0) {
                    ch.t_minus = cd(0.0, 0.0);
                    ch.delta_minus = cd(0.0, 0.0);
                } else {
                    ch.t_minus = ch.t;
                    ch.delta_minus = ch.delta;
                    if (!ch.p_plus.empty()) {
                        ch.p_minus = ch.p_plus;
                        ch.q_minus = ch.q_plus;
                    }
                }

                const double mag2 = std::norm(ch.t);
                max_u = std::max(max_u, is_real_pot ? std::abs(ch.t.imag() - mag2) : std::max(0.0, mag2 - ch.t.imag()));
                if (opt.mode == cont::RelativisticMode::SO && l >= 1) {
                    const double mag2m = std::norm(ch.t_minus);
                    max_u = std::max(max_u, is_real_pot ? std::abs(ch.t_minus.imag() - mag2m) : std::max(0.0, mag2m - ch.t_minus.imag()));
                }

                const double mag_t = std::max(std::abs(ch.t), std::abs(ch.t_minus));
                ent.channels.push_back(std::move(ch));

                if (opt.lmax_mode == cont::LmaxMode::TrueKe && l_max_ke_override < 0) {
                    if (static_cast<double>(l) > std::max(1.0, k_eff.real()) * r_mt + 1.0 &&
                        mag_t < opt.tl_threshold) {
                        ++consecutive_small;
                        if (consecutive_small >= 2) break;
                    } else {
                        consecutive_small = 0;
                    }
                }
            }

            ent.lmax_used = static_cast<int>(ent.channels.size()) - 1;
            global_l = std::max(global_l, ent.lmax_used);
            out_sol.table[eidx] = std::move(ent);
        }
    }

    out_sol.max_l_global = global_l;

    cudaEventRecord(ev_stop);
    cudaEventSynchronize(ev_stop);
    float elapsed_ms = 0.0f;
    cudaEventElapsedTime(&elapsed_ms, ev_start, ev_stop);
    cudaEventDestroy(ev_start);
    cudaEventDestroy(ev_stop);

    if (tel) {
        tel->backend_used = 1;
        tel->precision_used = precision;
        tel->promoted_l_count = h_promoted;
        tel->cont_gpu_ms = static_cast<double>(elapsed_ms);
        tel->peak_vram_mb = std::max(tel->peak_vram_mb, vt.peak_mb());
        tel->max_unitarity_err = max_u;
    }
    return 0;
}

}  // namespace taris::gpu
