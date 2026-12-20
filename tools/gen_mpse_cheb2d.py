#!/usr/bin/env python3
"""
Generate offline mpmath-certified zero-subtraction 2D Chebyshev tables for the
universal single-pole Lundqvist correlation kernel sigma_hat_c^{Re}(xk, w_tilde).

Design:
  - Zero analytic subtraction (no fermi_term / b1_term blowup or cancellation).
  - Smooth positive scaling factor: S(x_k, w_tilde) = w_tilde * sqrt(w_tilde + x_k^2).
  - 12 bands in w_tilde in [1e-6, 1e5], split strictly at WT_STAR:
      * Bands 0..6 (<= WT_STAR): 4 patches ([1, x_half], [x_half, x_A], [x_A, x_mid], [x_mid, x_max])
      * Bands 7..11 (> WT_STAR): 5 patches ([1, x_half], [x_half, x_B], [x_B, x_A], [x_A, x_mid], [x_mid, x_max])
    With XKM_MAX = 2500.0 (x_max = 2501.0), 1 < x_B < x_A < x_max holds strictly
    for ALL w_tilde in (WT_STAR, 1e5] with zero special cases.
  - Band 7 ([WT_STAR, 4.5]) uses v = sqrt(w_tilde - WT_STAR) so the Branch-2
    square-root bifurcation of x_B(w_tilde) is C^inf; all other bands use v = ln(w_tilde).
  - Endpoint stretching uses degree-4 (t^4 / (1-t)^4) only.
  - Payload: (7*4 + 5*5) * 26 * 18 + tail(24) + dilute(28) = 24,856 doubles (194.2 KiB).

Usage:
  python3 tools/gen_mpse_cheb2d.py
"""

from __future__ import annotations

import math
import multiprocessing as mp_pool
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import mpmath as mp

XK_STAR = (3.0 + math.sqrt(19.0 / 3.0)) / 2.0
WT_STAR = (XK_STAR - 1.0) * math.sqrt(XK_STAR - 1.0 / 3.0)

WT_MIN = 1.0e-6
WT_MAX = 1.0e5
XKM_MAX = 2500.0
X_MAX = 1.0 + XKM_MAX

C_CH = float(4 * mp.sqrt(mp.pi) * mp.gamma(mp.mpf("0.75")) / mp.gamma(mp.mpf("0.25")))

# 12 bands split strictly at WT_STAR (band 7 is [WT_STAR, 4.5] using sqrt(wt - WT_STAR))
WT_EDGES = [
    1.0e-6,
    1.0e-5,
    1.0e-4,
    1.0e-3,
    1.0e-2,
    0.1,
    0.7,
    WT_STAR,
    4.5,
    15.0,
    100.0,
    2000.0,
    1.0e5,
]
SQRT_BAND_IDX = 7  # band [WT_EDGES[7], WT_EDGES[8]] == [WT_STAR, 4.5]

N_U = 26
N_V = 18
N_TAIL = 24
N_DILUTE = 28

CPP_GEN_SRC = r"""
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <vector>

using ld = long double;
constexpr ld kPi = 3.141592653589793238462643383279502884L;
constexpr ld kOneThird = 1.0L / 3.0L;
constexpr ld kSqrt3 = 1.732050807568877293527446341505872367L;

constexpr ld kX8[4] = {
    0.96028985649753623168L, 0.79666647741362673959L,
    0.52553240991632898582L, 0.18343464249564980494L
};
constexpr ld kW8[4] = {
    0.10122853629037625915L, 0.22238103445337447054L,
    0.31370664587788728734L, 0.36268378337836198297L
};
constexpr ld kX16[8] = {
    0.98940093499164993260L, 0.94457502307323257608L,
    0.86563120238783174388L, 0.75540440835500303390L,
    0.61787624440264374845L, 0.45801677765722738634L,
    0.28160355077925891323L, 0.09501250983763744019L
};
constexpr ld kW16[8] = {
    0.02715245941175409485L, 0.06225352393864789286L,
    0.09515851168249278481L, 0.12462897125553387205L,
    0.14959598881657673208L, 0.16915651939500253819L,
    0.18260341504492358887L, 0.18945061045506849629L
};

ld wq_l(ld q, ld wt) {
    ld q2 = q * q;
    return std::sqrt(wt * wt + kOneThird * q2 + 0.25L * q2 * q2);
}

template <typename Fn>
ld adaptive_gl(Fn&& fn, ld a, ld b, ld tol = 1e-14L, int max_depth = 18) {
    if (b <= a) return 0.0L;
    ld min_h = 1e-17L * std::max(1.0L, std::abs(a) + std::abs(b));
    auto rec = [&](auto& self, ld lo, ld hi, int d) -> ld {
        ld mid = 0.5L * (lo + hi);
        ld h = 0.5L * (hi - lo);
        ld s8 = 0.0L, s16 = 0.0L;
        for (int i = 0; i < 4; ++i) { ld dx = h * kX8[i]; s8 += kW8[i] * (fn(mid + dx) + fn(mid - dx)); }
        s8 *= h;
        for (int i = 0; i < 8; ++i) { ld dx = h * kX16[i]; s16 += kW16[i] * (fn(mid + dx) + fn(mid - dx)); }
        s16 *= h;
        if (!std::isfinite(s16 - s8) || !std::isfinite(s16) ||
            std::abs(s16 - s8) <= tol * (1e-4L + std::abs(s16)) ||
            d >= max_depth || h <= min_h) {
            return s16;
        }
        return self(self, lo, mid, d + 1) + self(self, mid, hi, d + 1);
    };
    return rec(rec, a, b, 0);
}

template <typename Fn>
ld split_quad(Fn&& fn, ld a, ld b, const std::vector<ld>& sp) {
    if (b <= a) return 0.0L;
    std::vector<ld> pts;
    pts.push_back(a);
    for (ld r : sp) if (r > a + 1e-16L && r < b - 1e-16L) pts.push_back(r);
    pts.push_back(b);
    std::sort(pts.begin(), pts.end());
    std::vector<ld> u;
    u.push_back(pts[0]);
    for (size_t i = 1; i < pts.size(); ++i)
        if (pts[i] - u.back() > 1e-16L * (1.0L + std::abs(u.back()))) u.push_back(pts[i]);
    ld tot = 0.0L;
    for (size_t i = 0; i + 1 < u.size(); ++i) {
        ld lo = u[i], hi = u[i + 1], h = 0.5L * (hi - lo);
        auto fl = [&](ld t) { ld t2 = t * t; return fn(lo + h * t2 * t) * (3.0L * h * t2); };
        auto fr = [&](ld t) { ld t2 = t * t; return fn(hi - h * t2 * t) * (3.0L * h * t2); };
        tot += adaptive_gl(fl, 0.0L, 1.0L) + adaptive_gl(fr, 0.0L, 1.0L);
    }
    return tot;
}

ld sigma_re_hat_ld(ld xk, ld wt) {
    ld xkm = xk - 1.0L;
    ld xkp = xk + 1.0L;
    ld em = -0.5L * xkm * xkp;
    auto f2 = [&](ld q) -> ld {
        ld w = wq_l(q, wt);
        ld t1 = em - w;
        ld t2 = 0.5L * q * (q - 2.0L * xk) - w;
        ld t3 = t2 + 2.0L * w;
        ld t4 = em + w;
        ld num = std::abs(t1 * t3), den = std::abs(t2 * t4);
        if (num == 0.0L || den == 0.0L) return 0.0L;
        ld r = num / den;
        return (r > 0.0L && std::isfinite(r)) ? std::log(r) / (w * q) : 0.0L;
    };
    auto f3 = [&](ld q) -> ld {
        ld w = wq_l(q, wt);
        ld t1 = std::abs(0.5L * q * (q + 2.0L * xk) + w);
        ld t2 = std::abs(0.5L * q * (q - 2.0L * xk) + w);
        if (t1 == 0.0L || t2 == 0.0L) return 0.0L;
        ld r = t1 / t2;
        return (r > 0.0L && std::isfinite(r)) ? std::log(r) / (w * q) : 0.0L;
    };
    auto f1 = [&](ld y) -> ld { ld q = 1.0L / y; return f3(q) * q * q; };

    std::vector<ld> rs;
    ld A = (xk * xk - kOneThird) / xk;
    ld C = wt * wt / xk;
    if (A > 0.0L) {
        ld qm = 2.0L * kOneThird * A;
        if (qm * qm * (qm - A) + C <= 0.0L) {
            ld c1 = 27.0L * C / (2.0L * A * A * A);
            ld phi = std::acos(std::clamp(1.0L - c1, -1.0L, 1.0L));
            ld phit = phi * kOneThird;
            rs.push_back(A * kOneThird * (1.0L - std::cos(phit) + kSqrt3 * std::sin(phit)));
            rs.push_back(A * kOneThird * (1.0L + 2.0L * std::cos(phit)));
        } else if (qm > 0.0L && qm < 2.0L * xk) {
            rs.push_back(qm);
        }
    }
    ld rhs = 0.5L * xkm * xkp;
    if (rhs > wt) {
        ld disc = kOneThird * kOneThird - (wt * wt - rhs * rhs);
        if (disc >= 0.0L) {
            ld u = 2.0L * (-kOneThird + std::sqrt(disc));
            if (u > 0.0L) rs.push_back(std::sqrt(u));
        }
    }
    if (wt < 10.0L * xkp) rs.push_back(wt);
    std::vector<ld> sp1;
    for (ld r : rs) if (r > xkp) sp1.push_back(1.0L / r);
    ld I2 = split_quad(f2, xkm, xkp, rs);
    ld I3 = split_quad(f3, 0.0L, xkp, rs);
    ld I1 = split_quad(f1, 0.0L, 1.0L / xkp, sp1);
    return -(I2 + I3 + I1) / xk;
}

int main() {
    std::vector<std::pair<ld, ld>> qs;
    ld xk, wt;
    while (std::cin >> xk >> wt) qs.emplace_back(xk, wt);
    std::vector<double> out(qs.size(), 0.0);
    #pragma omp parallel for schedule(dynamic, 16)
    for (size_t i = 0; i < qs.size(); ++i) {
        out[i] = static_cast<double>(sigma_re_hat_ld(qs[i].first, qs[i].second));
    }
    for (double v : out) std::cout << std::setprecision(17) << v << "\n";
    return 0;
}
"""


def scale_fn(xk: float, wt: float) -> float:
    return wt * math.sqrt(wt + xk * xk)


def xA_of_wt(wt: float) -> float:
    lo, hi = 1.0, max(3.0, 2.0 + 2.0 * (wt ** (2.0 / 3.0)))
    while (hi - 1.0) * math.sqrt(hi - 1.0 / 3.0) < wt:
        hi *= 2.0
    for _ in range(80):
        m = 0.5 * (lo + hi)
        if (m - 1.0) * math.sqrt(m - 1.0 / 3.0) < wt:
            lo = m
        else:
            hi = m
    return 0.5 * (lo + hi)


def xB_of_wt(wt: float) -> float:
    if wt <= WT_STAR:
        return xA_of_wt(wt)
    lo, hi = XK_STAR, max(XK_STAR * 2.0, 2.0 + 3.0 * wt)
    for _ in range(80):
        m = 0.5 * (lo + hi)
        val = (2.0 / (3.0 * math.sqrt(3.0) * m)) * (m * m - 1.0 / 3.0) ** 1.5
        if val < wt:
            lo = m
        else:
            hi = m
    return 0.5 * (lo + hi)


def band_wt_from_vn(bi: int, vn: float) -> float:
    w0 = WT_EDGES[bi]
    w1 = WT_EDGES[bi + 1]
    t = 0.5 * (vn + 1.0)
    if bi == SQRT_BAND_IDX:
        s = t * math.sqrt(w1 - w0)
        return w0 + s * s
    v0 = math.log(w0)
    v1 = math.log(w1)
    return math.exp(v0 + t * (v1 - v0))


def band_vn_from_wt(bi: int, wt: float) -> float:
    w0 = WT_EDGES[bi]
    w1 = WT_EDGES[bi + 1]
    if bi == SQRT_BAND_IDX:
        t = math.sqrt(max(0.0, wt - w0) / max(1e-30, w1 - w0))
        return max(-1.0, min(1.0, 2.0 * t - 1.0))
    v0 = math.log(w0)
    v1 = math.log(w1)
    return max(-1.0, min(1.0, (2.0 * math.log(wt) - (v0 + v1)) / (v1 - v0)))


def band_n_patches(bi: int) -> int:
    return 4 if bi < SQRT_BAND_IDX else 5


def x_mid_of_xA(xA: float) -> float:
    # Strictly smooth C^inf function lying strictly inside (xA, X_MAX) for all xA in (1, X_MAX)
    return xA + (4.0 * (xA - 1.0) * (X_MAX - xA)) / (X_MAX + 3.0 * xA - 4.0)


def map_patch_xk(bi: int, pi: int, un: float, wt: float) -> float:
    t = 0.5 * (un + 1.0)
    xA = xA_of_wt(wt)
    x_mid = x_mid_of_xA(xA)
    if bi < SQRT_BAND_IDX:
        x_half = 0.5 * (1.0 + xA)
        if pi == 0:
            return 1.0 + (x_half - 1.0) * (t ** 4)
        elif pi == 1:
            return xA - (xA - x_half) * ((1.0 - t) ** 4)
        elif pi == 2:
            return xA + (x_mid - xA) * (t ** 4)
        else:
            ln0 = math.log(x_mid - 1.0)
            ln1 = math.log(X_MAX - 1.0)
            return 1.0 + math.exp(ln0 + t * (ln1 - ln0))
    else:
        xB = xB_of_wt(wt)
        x_half = 0.5 * (1.0 + xB)
        if pi == 0:
            return 1.0 + (x_half - 1.0) * (t ** 4)
        elif pi == 1:
            return xB - (xB - x_half) * ((1.0 - t) ** 4)
        elif pi == 2:
            return xA - (xA - xB) * ((1.0 - t) ** 4)
        elif pi == 3:
            return xA + (x_mid - xA) * (t ** 4)
        else:
            ln0 = math.log(x_mid - 1.0)
            ln1 = math.log(X_MAX - 1.0)
            return 1.0 + math.exp(ln0 + t * (ln1 - ln0))


def inv_patch_xk(bi: int, xk: float, wt: float) -> tuple[int, float]:
    xA = xA_of_wt(wt)
    x_mid = x_mid_of_xA(xA)
    if bi < SQRT_BAND_IDX:
        x_half = 0.5 * (1.0 + xA)
        if xk <= x_half:
            pi = 0
            t = max(0.0, min(1.0, (xk - 1.0) / max(1e-30, x_half - 1.0))) ** 0.25
        elif xk <= xA:
            pi = 1
            t = 1.0 - max(0.0, min(1.0, (xA - xk) / max(1e-30, xA - x_half))) ** 0.25
        elif xk <= x_mid:
            pi = 2
            t = max(0.0, min(1.0, (xk - xA) / max(1e-30, x_mid - xA))) ** 0.25
        else:
            pi = 3
            ln0 = math.log(x_mid - 1.0)
            ln1 = math.log(X_MAX - 1.0)
            t = (math.log(max(1e-30, xk - 1.0)) - ln0) / (ln1 - ln0)
    else:
        xB = xB_of_wt(wt)
        x_half = 0.5 * (1.0 + xB)
        if xk <= x_half:
            pi = 0
            t = max(0.0, min(1.0, (xk - 1.0) / max(1e-30, x_half - 1.0))) ** 0.25
        elif xk <= xB:
            pi = 1
            t = 1.0 - max(0.0, min(1.0, (xB - xk) / max(1e-30, xB - x_half))) ** 0.25
        elif xk <= xA:
            pi = 2
            t = 1.0 - max(0.0, min(1.0, (xA - xk) / max(1e-30, xA - xB))) ** 0.25
        elif xk <= x_mid:
            pi = 3
            t = max(0.0, min(1.0, (xk - xA) / max(1e-30, x_mid - xA))) ** 0.25
        else:
            pi = 4
            ln0 = math.log(x_mid - 1.0)
            ln1 = math.log(X_MAX - 1.0)
            t = (math.log(max(1e-30, xk - 1.0)) - ln0) / (ln1 - ln0)
    return pi, max(-1.0, min(1.0, 2.0 * t - 1.0))


def cheb_nodes(n: int) -> list[float]:
    return [math.cos(math.pi * (k + 0.5) / n) for k in range(n)]


def dct_1d(vals: list[float]) -> list[float]:
    n = len(vals)
    c = [0.0] * n
    scale = 2.0 / n
    for j in range(n):
        s = 0.0
        for k in range(n):
            s += vals[k] * math.cos(math.pi * j * (k + 0.5) / n)
        c[j] = s * scale
    return c


def eval_cheb_1d(c: list[float], x: float) -> float:
    b1 = 0.0
    b2 = 0.0
    x2 = 2.0 * x
    for j in range(len(c) - 1, 0, -1):
        b0 = x2 * b1 - b2 + c[j]
        b2 = b1
        b1 = b0
    return x * b1 - b2 + 0.5 * c[0]


def eval_cheb_2d(coeffs: list[float], nu: int, nv: int, u: float, v: float) -> float:
    row = [eval_cheb_1d(coeffs[jv * nu : (jv + 1) * nu], u) for jv in range(nv)]
    return eval_cheb_1d(row, v)


def sigma_re_hat_mp(xk_f: float, wt_f: float, dps: int = 35) -> float:
    with mp.workdps(dps):
        xk = mp.mpf(xk_f)
        wt = mp.mpf(wt_f)
        one = mp.mpf(1)
        half = mp.mpf("0.5")
        third = one / 3
        xkm = xk - one
        xkp = xk + one

        def wq(q):
            return mp.sqrt(wt * wt + third * q * q + mp.mpf("0.25") * q**4)

        def f2(q):
            w = wq(q)
            em = -half * xkm * xkp
            t1 = em - w
            t2 = half * q * (q - 2 * xk) - w
            t3 = t2 + 2 * w
            t4 = em + w
            if t2 == 0 or t4 == 0 or t1 == 0 or t3 == 0:
                return mp.mpf(0)
            return mp.log(abs((t1 * t3) / (t2 * t4))) / (w * q)

        def f3(q):
            w = wq(q)
            t1 = half * q * (q + 2 * xk) + w
            t2 = half * q * (q - 2 * xk) + w
            if t1 == 0 or t2 == 0:
                return mp.mpf(0)
            return mp.log(abs(t1 / t2)) / (w * q)

        def f1(y):
            q = one / y
            return f3(q) * q * q

        rs = []
        A = (xk * xk - third) / xk
        C = wt * wt / xk
        if A > 0:
            qm = 2 * A * third
            if qm * qm * (qm - A) + C <= 0:
                phi = mp.acos(max(-one, min(one, one - 27 * C / (2 * A**3))))
                rs.append(A * third * (one - mp.cos(phi * third) + mp.sqrt(3) * mp.sin(phi * third)))
                rs.append(A * third * (one + 2 * mp.cos(phi * third)))
        rhs = half * xkm * xkp
        if rhs > wt:
            disc = third * third - (wt * wt - rhs * rhs)
            if disc >= 0 and 2 * (-third + mp.sqrt(disc)) > 0:
                rs.append(mp.sqrt(2 * (-third + mp.sqrt(disc))))
        if wt < 10 * xkp:
            rs.append(wt)
        rs = sorted([r for r in rs if r > 0])

        def dedup(pts):
            out = [pts[0]]
            for p in pts[1:]:
                if p - out[-1] > mp.mpf("1e-26") * (one + abs(out[-1])):
                    out.append(p)
            return out

        pts2 = dedup([xkm] + [r for r in rs if xkm < r < xkp] + [xkp])
        pts3 = dedup([mp.mpf(0)] + [r for r in rs if 0 < r < xkp] + [xkp])
        pts1 = dedup([mp.mpf(0)] + sorted([one / r for r in rs if r > xkp]) + [one / xkp])

        I2 = sum(mp.quad(f2, [pts2[i], pts2[i + 1]], maxdegree=6) for i in range(len(pts2) - 1))
        I3 = sum(mp.quad(f3, [pts3[i], pts3[i + 1]], maxdegree=6) for i in range(len(pts3) - 1))
        I1 = sum(mp.quad(f1, [pts1[i], pts1[i + 1]], maxdegree=6) for i in range(len(pts1) - 1))
        return float(-(I2 + I3 + I1) / xk)


def eval_table_re(bands, xk: float, wt: float) -> float:
    wt_q = max(WT_MIN, min(WT_MAX, wt))
    bi = len(WT_EDGES) - 2
    for i in range(len(WT_EDGES) - 1):
        if wt_q <= WT_EDGES[i + 1]:
            bi = i
            break
    vn = band_vn_from_wt(bi, wt_q)
    pi, un = inv_patch_xk(bi, xk, wt_q)
    return eval_cheb_2d(bands[bi][pi], N_U, N_V, un, vn) / scale_fn(xk, wt_q)


def _mp_worker(args):
    xk, wt = args
    return xk, wt, sigma_re_hat_mp(xk, wt, dps=35)


def fmt_double(x: float) -> str:
    return f"{x:.17g}"


def main():
    t0 = time.time()
    n_bands = len(WT_EDGES) - 1
    us = cheb_nodes(N_U)
    vs = cheb_nodes(N_V)

    band_offsets = []
    band_npatches = []
    cur = 0
    for bi in range(n_bands):
        np_b = band_n_patches(bi)
        band_offsets.append(cur)
        band_npatches.append(np_b)
        cur += np_b
    total_patches = cur

    pts: list[tuple[float, float]] = []
    for bi in range(n_bands):
        for pi in range(band_n_patches(bi)):
            for vn in vs:
                wt = band_wt_from_vn(bi, vn)
                for un in us:
                    pts.append((map_patch_xk(bi, pi, un, wt), wt))

    t_max = 1.0 / math.sqrt(WT_MAX)
    tail_nodes = cheb_nodes(N_TAIL)
    tail_idx = []
    for tn in tail_nodes:
        t = 0.5 * (tn + 1.0) * t_max
        if t <= 1e-12:
            tail_idx.append(-1)
        else:
            tail_idx.append(len(pts))
            pts.append((1.5, 1.0 / (t * t)))

    xk_dil = 1000.0
    dil_nodes = cheb_nodes(N_DILUTE)
    dil_idx = []
    for dn in dil_nodes:
        u = 0.5 * (dn + 1.0)
        zeta = 10.0 ** (-4.0 + 6.0 * u)
        dil_idx.append(len(pts))
        pts.append((xk_dil, 0.5 * zeta * xk_dil * xk_dil))

    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "gen_eval.cpp"
        exe = Path(tmp) / "gen_eval"
        src.write_text(CPP_GEN_SRC, encoding="utf-8")
        subprocess.run(["g++", "-O3", "-fopenmp", "-std=c++20", str(src), "-o", str(exe)], check=True)
        inp = "".join(f"{x:.17g} {w:.17g}\n" for x, w in pts)
        print(f"Evaluating {len(pts)} nodes ({total_patches} patches x {N_U}x{N_V}) in 80-bit long double...")
        proc = subprocess.run([str(exe)], input=inp, text=True, capture_output=True, check=True)
        vals = [float(line) for line in proc.stdout.strip().splitlines()]
        assert len(vals) == len(pts), (len(vals), len(pts))
    print(f"  Evaluated in {time.time() - t0:.2f}s")

    bands = []
    pos = 0
    for bi in range(n_bands):
        b_patches = []
        for pi in range(band_n_patches(bi)):
            tmp_rows = []
            for vn in vs:
                wt = band_wt_from_vn(bi, vn)
                row = []
                for un in us:
                    xk = map_patch_xk(bi, pi, un, wt)
                    row.append(vals[pos] * scale_fn(xk, wt))
                    pos += 1
                tmp_rows.append(dct_1d(row))
            coeffs = [0.0] * (N_U * N_V)
            for ju in range(N_U):
                col = [tmp_rows[jv][ju] for jv in range(N_V)]
                cc = dct_1d(col)
                for jv in range(N_V):
                    coeffs[jv * N_U + ju] = cc[jv]
            b_patches.append(coeffs)
        bands.append(b_patches)

    tail_vals = []
    for idx in tail_idx:
        if idx < 0:
            tail_vals.append(C_CH)
        else:
            _, wt = pts[idx]
            tail_vals.append(-vals[idx] * (wt ** 1.5))
    tail_coeffs = dct_1d(tail_vals)

    dil_vals = [(xk_dil ** 3) * vals[idx] for idx in dil_idx]
    dil_coeffs = dct_1d(dil_vals)

    # Independent verification against 35-digit mpmath across ALL 12 bands!
    verify_pts = []
    for bi in range(n_bands):
        for fw in (0.19, 0.77):
            wt = band_wt_from_vn(bi, 2.0 * fw - 1.0)
            xA = xA_of_wt(wt)
            x_mid = x_mid_of_xA(xA)
            if bi < SQRT_BAND_IDX:
                verify_pts.append((1.0 + 0.31 * (xA - 1.0), wt))
                verify_pts.append((1.0 + 0.92 * (xA - 1.0), wt))
                verify_pts.append((xA + 0.23 * (x_mid - xA), wt))
                verify_pts.append((1.0 + math.sqrt((x_mid - 1.0) * XKM_MAX), wt))
            else:
                xB = xB_of_wt(wt)
                verify_pts.append((1.0 + 0.43 * (xB - 1.0), wt))
                verify_pts.append((xB + 0.47 * (xA - xB), wt))
                verify_pts.append((xA + 0.23 * (x_mid - xA), wt))
                verify_pts.append((1.0 + math.sqrt((x_mid - 1.0) * XKM_MAX), wt))

    n_workers = min(os.cpu_count() or 4, 16)
    print(f"Verifying {len(verify_pts)} independent 35-digit mpmath points on {n_workers} cores...")
    with mp_pool.Pool(n_workers) as pool:
        refs = pool.map(_mp_worker, verify_pts)

    per_band_pure = [0.0] * n_bands
    per_band_phys = [0.0] * n_bands
    max_pure_core = 0.0
    max_phys_all = 0.0
    worst = None
    for xk, wt, ref in refs:
        got = eval_table_re(bands, xk, wt)
        aerr = abs(got - ref)
        pure = aerr / max(1e-30, abs(ref))
        phys = (wt * wt * aerr) / (1.0 + wt * wt * abs(ref))
        bi = n_bands - 1
        for i in range(n_bands):
            if wt <= WT_EDGES[i + 1]:
                bi = i
                break
        per_band_pure[bi] = max(per_band_pure[bi], pure)
        per_band_phys[bi] = max(per_band_phys[bi], phys)
        if 1.0e-3 <= wt <= 1.0e4:
            max_pure_core = max(max_pure_core, pure)
        if phys > max_phys_all:
            max_phys_all = phys
            worst = (bi, xk, wt, ref, got, pure, phys)

    for bi in range(n_bands):
        print(f"  Band {bi:2d} [{WT_EDGES[bi]:.3e}, {WT_EDGES[bi+1]:.3e}] ({band_n_patches(bi)}p): "
              f"pure_rel={per_band_pure[bi]:.3e}, phys_wt2={per_band_phys[bi]:.3e}")
    print(f"CORE (1e-3..1e4) max_pure_rel = {max_pure_core:.3e}")
    print(f"ALL BANDS max_phys_wt2 = {max_phys_all:.3e}, worst = {worst}")
    print(f"Total elapsed: {time.time() - t0:.2f}s")

    out_path = Path(__file__).resolve().parents[1] / "src" / "core" / "mpse_cheb2d_data.cpp"
    total_doubles = total_patches * N_U * N_V + N_TAIL + N_DILUTE
    lines = [
        "// AUTO-GENERATED by tools/gen_mpse_cheb2d.py — do not edit by hand.",
        f"// Table size: {n_bands} bands ({total_patches} patches) x ({N_U}x{N_V}) "
        f"+ tail({N_TAIL}) + dilute({N_DILUTE}) = {total_doubles} doubles ({total_doubles * 8 / 1024:.1f} KiB).",
        f"// Verified vs 35-digit mpmath: core_pure_rel={max_pure_core:.3e}, all_phys_wt2={max_phys_all:.3e}.",
        "",
        '#include "taris/mpse.hpp"',
        "",
        "namespace taris::mpse::cheb2d {",
        "",
        f"extern const int kNBands = {n_bands};",
        f"extern const int kSqrtBandIdx = {SQRT_BAND_IDX};",
        f"extern const int kNU = {N_U};",
        f"extern const int kNV = {N_V};",
        f"extern const int kNTail = {N_TAIL};",
        f"extern const int kNDilute = {N_DILUTE};",
        f"extern const double kXkStar = {fmt_double(XK_STAR)};",
        f"extern const double kWtStar = {fmt_double(WT_STAR)};",
        f"extern const double kWtMin = {fmt_double(WT_MIN)};",
        f"extern const double kWtMax = {fmt_double(WT_MAX)};",
        f"extern const double kXkmMax = {fmt_double(XKM_MAX)};",
        f"extern const double kCoulombHoleC = {fmt_double(C_CH)};",
        "",
        "extern const double kWtEdges[] = {",
        "    " + ", ".join(fmt_double(x) for x in WT_EDGES),
        "};",
        "",
        "extern const int kBandPatchOffsets[] = {",
        "    " + ", ".join(str(x) for x in band_offsets),
        "};",
        "",
        "extern const int kBandNPatches[] = {",
        "    " + ", ".join(str(x) for x in band_npatches),
        "};",
        "",
        "extern const double kTailCoeffs[] = {",
        "    " + ", ".join(fmt_double(x) for x in tail_coeffs),
        "};",
        "",
        "extern const double kDiluteCoeffs[] = {",
        "    " + ", ".join(fmt_double(x) for x in dil_coeffs),
        "};",
        "",
        f"extern const double kPatchCoeffs[{total_patches} * {N_U} * {N_V}] = {{",
    ]
    for bi in range(n_bands):
        for pi in range(band_n_patches(bi)):
            c = bands[bi][pi]
            lines.append(f"    // band {bi}, patch {pi}")
            for i in range(0, len(c), 8):
                lines.append("    " + ", ".join(fmt_double(x) for x in c[i : i + 8]) + ",")
    lines.append("};")
    lines.append("")
    lines.append("}  // namespace taris::mpse::cheb2d")
    lines.append("")
    out_path.write_text("\n".join(lines), encoding="utf-8")
    print(f"Wrote {out_path} ({total_doubles * 8 / 1024:.1f} KiB payload)")


if __name__ == "__main__":
    main()
