"""Analytical scattering oracles and general non-relativistic radial ODE wrappers."""

from __future__ import annotations

import ctypes
import math
import numpy as np

from ._lib import get_lib

_C_DBL_P = ctypes.POINTER(ctypes.c_double)


def spherical_bessel_jy(x: float, lmax: int) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return (j, y, dj/dx, dy/dx) arrays of length lmax + 1."""
    nl = int(lmax) + 1
    j = np.empty(nl, dtype=np.float64)
    y = np.empty(nl, dtype=np.float64)
    dj = np.empty(nl, dtype=np.float64)
    dy = np.empty(nl, dtype=np.float64)
    rc = get_lib().taris_spherical_bessel_jy(
        float(x),
        int(lmax),
        j.ctypes.data_as(_C_DBL_P),
        y.ctypes.data_as(_C_DBL_P),
        dj.ctypes.data_as(_C_DBL_P),
        dy.ctypes.data_as(_C_DBL_P),
    )
    if rc != 0:
        raise ValueError(f"taris_spherical_bessel_jy failed with code {rc} (x={x}, lmax={lmax})")
    return j, y, dj, dy


def square_well_phase_shifts(
    k_au: float, v_well_ry: float, radius_bohr: float, lmax: int
) -> np.ndarray:
    """Exact analytical phase shifts delta_l(k) for a spherical square well."""
    nl = int(lmax) + 1
    delta = np.empty(nl, dtype=np.float64)
    rc = get_lib().taris_square_well_phase_shifts(
        float(k_au),
        float(v_well_ry),
        float(radius_bohr),
        int(lmax),
        delta.ctypes.data_as(_C_DBL_P),
    )
    if rc != 0:
        raise ValueError(f"taris_square_well_phase_shifts failed with code {rc}")
    return delta


def coulomb_phase_shifts(eta: float, lmax: int) -> np.ndarray:
    """Analytical Coulomb phase shifts sigma_l = arg Gamma(l + 1 + i*eta)."""
    out = np.empty(int(lmax) + 1, dtype=np.float64)
    # Use log-gamma or recurrence: exp(i*sigma_0) from Lanczos/Euler product + exact recurrence:
    # sigma_{l+1} = sigma_l + atan2(eta, l + 1).
    # For sigma_0 = arg Gamma(1 + i*eta), sum asymptotic Stirling tail at n_shift = 32:
    eta_f = float(eta)
    z_re = 1.0 + 32.0
    # Shift down from Gamma(1 + 32 + i*eta)
    arg_shifted = 0.0
    # Stirling series for Im(ln Gamma(z)) at large Re(z)=33:
    r = math.hypot(z_re, eta_f)
    theta = math.atan2(eta_f, z_re)
    inv_z2 = 1.0 / (z_re * z_re + eta_f * eta_f)
    # z = r * exp(i*theta); (z - 0.5)*theta + eta*(ln r - 1) - (sin(theta)/r)/12 + ...
    arg_shifted = (
        (z_re - 0.5) * theta
        + eta_f * (math.log(r) - 1.0)
        - (math.sin(theta) / r) / 12.0
        + (math.sin(3.0 * theta) * (inv_z2 * math.sqrt(inv_z2))) / 360.0
        - (math.sin(5.0 * theta) * (inv_z2 * inv_z2 / r)) / 1260.0
    )
    # Subtract sum_{k=1}^{32} atan2(eta, k)
    sigma0 = arg_shifted - sum(math.atan2(eta_f, float(k)) for k in range(1, 33))
    out[0] = sigma0
    for l in range(int(lmax)):
        out[l + 1] = out[l] + math.atan2(eta_f, float(l + 1))
    return out


def phase_to_tmatrix(delta: np.ndarray | list[float]) -> np.ndarray:
    """Convert real or complex phase shifts delta (radians) to dimensionless t = exp(i*delta)*sin(delta)."""
    d_arr = np.asarray(delta)
    shape = d_arr.shape
    d_flat_re = np.ascontiguousarray(d_arr.real, dtype=np.float64).ravel()
    has_im = np.iscomplexobj(d_arr)
    d_flat_im = np.ascontiguousarray(d_arr.imag, dtype=np.float64).ravel() if has_im else None
    t_re = np.empty_like(d_flat_re)
    t_im = np.empty_like(d_flat_re)
    get_lib().taris_phase_to_tmatrix(
        d_flat_re.size,
        d_flat_re.ctypes.data_as(_C_DBL_P),
        d_flat_im.ctypes.data_as(_C_DBL_P) if d_flat_im is not None else ctypes.cast(None, _C_DBL_P),
        t_re.ctypes.data_as(_C_DBL_P),
        t_im.ctypes.data_as(_C_DBL_P),
    )
    return (t_re + 1j * t_im).reshape(shape)


def unitarity_residual(t_mat: np.ndarray) -> float:
    """Return max |Im(t) - |t|^2| across all entries."""
    arr = np.asarray(t_mat, dtype=np.complex128)
    tr = np.ascontiguousarray(arr.real).ravel()
    ti = np.ascontiguousarray(arr.imag).ravel()
    return float(
        get_lib().taris_unitarity_residual(
            tr.size, tr.ctypes.data_as(_C_DBL_P), ti.ctypes.data_as(_C_DBL_P)
        )
    )


def radial_phase_shifts_nr(
    k_au: float, r_bohr: np.ndarray, v_ry: np.ndarray, lmax: int
) -> np.ndarray:
    """Integrate radial Schrodinger equation in FP64 on grid r_bohr with potential v_ry."""
    r_arr = np.ascontiguousarray(r_bohr, dtype=np.float64)
    v_arr = np.ascontiguousarray(v_ry, dtype=np.float64)
    if r_arr.ndim != 1 or v_arr.shape != r_arr.shape:
        raise ValueError("r_bohr and v_ry must be 1D arrays of identical length")
    delta = np.empty(int(lmax) + 1, dtype=np.float64)
    rc = get_lib().taris_radial_phase_shifts_nr(
        float(k_au),
        r_arr.size,
        r_arr.ctypes.data_as(_C_DBL_P),
        v_arr.ctypes.data_as(_C_DBL_P),
        int(lmax),
        delta.ctypes.data_as(_C_DBL_P),
    )
    if rc != 0:
        raise ValueError(f"taris_radial_phase_shifts_nr failed with code {rc}")
    return delta


def unwrap_phases(delta: np.ndarray, period: float = math.pi, axis: int = 0) -> np.ndarray:
    """Unwrap phase shifts smoothly modulo pi (default) along energy or momentum axis."""
    arr = np.asarray(delta, dtype=np.float64)
    scale = (2.0 * math.pi) / period
    return np.unwrap(arr * scale, axis=axis) / scale
