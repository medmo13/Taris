"""Empirical electron inelastic mean free path (IMFP) models (Tanuma-Powell-Penn TPP-2M)."""

from __future__ import annotations

import math
from collections import Counter
from collections.abc import Callable, Mapping, Sequence
from typing import Any

import numpy as np

# Curated Tanuma-Powell-Penn (1991, 1994, 2011) material parameters:
# (rho_g_cm3, n_valence, molar_mass_g_mol, band_gap_ev)
TPP2M_MATERIALS: dict[str, tuple[float, float, float, float]] = {
    "Cu": (8.96, 11.0, 63.546, 0.0),
    "Ag": (10.50, 11.0, 107.8682, 0.0),
    "Au": (19.32, 11.0, 196.96657, 0.0),
    "Al": (2.70, 3.0, 26.98154, 0.0),
    "Si": (2.33, 4.0, 28.0855, 1.12),
    "Ni": (8.90, 10.0, 58.6934, 0.0),
    "Fe": (7.87, 8.0, 55.845, 0.0),
    "W": (19.25, 6.0, 183.84, 0.0),
    "Pt": (21.45, 10.0, 195.084, 0.0),
    "Pd": (12.02, 10.0, 106.42, 0.0),
    "Cr": (7.19, 6.0, 51.9961, 0.0),
    "Co": (8.90, 9.0, 58.93319, 0.0),
    "C": (2.26, 4.0, 12.011, 0.0),
    "C_graphite": (2.26, 4.0, 12.011, 0.0),
    "C_diamond": (3.515, 4.0, 12.011, 5.47),
    "GaAs": (5.317, 8.0, 144.645, 1.42),
    "ZnS": (4.09, 8.0, 97.474, 3.68),
    "MgO": (3.58, 8.0, 40.304, 7.8),
    "TiO2": (4.23, 16.0, 79.866, 3.2),
    "SiO2": (2.20, 16.0, 60.084, 9.0),
}

# Binary compound stoichiometry bounds: (element_A, element_B, min_B_per_A, max_B_per_A) -> material_key
_STOICHIOMETRIC_COMPOUNDS: tuple[tuple[str, str, float, float, str], ...] = (
    ("Mg", "O", 0.50, 2.00, "MgO"),
    ("Ti", "O", 1.35, 3.00, "TiO2"),
    ("Si", "O", 1.35, 3.00, "SiO2"),
    ("Ga", "As", 0.50, 2.00, "GaAs"),
    ("Zn", "S", 0.50, 2.00, "ZnS"),
)


def tpp2m_imfp_angstrom(
    energies_ev: float | Sequence[float] | np.ndarray,
    *,
    rho_g_cm3: float,
    n_valence: float,
    molar_mass: float,
    band_gap_ev: float = 0.0,
) -> np.ndarray:
    """Evaluate Tanuma-Powell-Penn (TPP-2M, 1994) IMFP in Angstroms vs kinetic energy (eV)."""
    e = np.atleast_1d(np.asarray(energies_ev, dtype=np.float64))
    if e.size == 0 or not np.all(np.isfinite(e)) or np.any(e <= 0.0):
        raise ValueError("TPP-2M energies_ev must contain finite strictly positive values in eV.")
    rho = float(rho_g_cm3)
    nv = float(n_valence)
    mol_wt = float(molar_mass)
    eg = float(band_gap_ev)
    ep = 28.816 * math.sqrt(nv * rho / mol_wt)
    if rho <= 0.0:
        raise ValueError(f"TPP-2M density rho_g_cm3 must be positive, got {rho}")
    beta = -0.10 + 0.944 / math.sqrt(ep * ep + eg * eg) + 0.069 * (rho**0.1)
    gamma = 0.191 / math.sqrt(rho)
    u = (ep * ep) / 829.4
    c = 1.97 - 0.91 * u
    d = 53.4 - 20.8 * u
    denom = (ep * ep) * (beta * np.log(np.maximum(gamma * e, 1.05)) - c / e + d / (e * e))
    return e / np.maximum(denom, 1e-12)


def infer_tpp2m_material(
    symbols: Sequence[str],
    positions_angstrom: np.ndarray | Sequence[Sequence[float]] | None = None,
) -> str | None:
    real_syms = [s.strip() for s in symbols if s.strip() and s.strip().lower() != "x"]
    if not real_syms:
        return None
    counts = Counter(real_syms)
    if len(counts) == 1:
        sym = next(iter(counts))
        if sym == "C" and positions_angstrom is not None:
            pos_all = np.asarray(positions_angstrom, dtype=np.float64)
            real_mask = np.array(
                [bool(s.strip() and s.strip().lower() != "x") for s in symbols], dtype=bool
            )
            if pos_all.ndim == 2 and pos_all.shape[0] == len(symbols):
                pos = pos_all[real_mask]
                if pos.shape[0] >= 2:
                    dmat = np.linalg.norm(pos[:, None, :] - pos[None, :, :], axis=-1)
                    np.fill_diagonal(dmat, np.inf)
                    d_nn = float(np.min(dmat))
                    if 1.48 <= d_nn <= 1.65:
                        return "C_diamond"
        return sym if sym in TPP2M_MATERIALS else None
    if len(counts) == 2:
        for el_a, el_b, r_lo, r_hi, mat_key in _STOICHIOMETRIC_COMPOUNDS:
            if el_a in counts and el_b in counts:
                ratio = float(counts[el_b]) / float(counts[el_a])
                if r_lo <= ratio <= r_hi:
                    return mat_key
    return None


def resolve_imfp_angstrom(
    imfp: str | float | Sequence[float] | Callable[[np.ndarray], np.ndarray] | None,
    energies_ev: np.ndarray,
    symbols: Sequence[str],
    imfp_params: Mapping[str, Any] | None = None,
    positions_angstrom: np.ndarray | Sequence[Sequence[float]] | None = None,
) -> np.ndarray | None:
    """Resolve `Calculator(imfp=...)` specification into per-energy IMFP array (Angstroms) or None."""
    if imfp is None:
        return None
    if isinstance(imfp, str):
        key = imfp.strip().lower().replace("-", "_")
        if key in ("none", "native", "xc", ""):
            return None
        if key == "tpp2m":
            if imfp_params:
                if "material" in imfp_params:
                    mat_key = str(imfp_params["material"])
                    alias_map = {"diamond": "C_diamond", "graphite": "C_graphite"}
                    mat_key = alias_map.get(mat_key.strip().lower(), mat_key)
                    if mat_key not in TPP2M_MATERIALS:
                        raise ValueError(f"Unknown TPP-2M material: {mat_key!r}")
                    rho, nv, mw, eg = TPP2M_MATERIALS[mat_key]
                else:
                    rho = float(imfp_params["rho_g_cm3"])
                    nv = float(imfp_params["n_valence"])
                    mw = float(imfp_params["molar_mass"])
                    eg = float(imfp_params.get("band_gap_ev", 0.0))
            else:
                mat_key = infer_tpp2m_material(symbols, positions_angstrom=positions_angstrom)
                if mat_key is None:
                    raise ValueError(
                        f"Cannot auto-infer bulk TPP-2M parameters for composition {dict(Counter(s for s in symbols if s.strip().lower() != 'x'))}; "
                        "pass imfp_params={'material': ...} or {'rho_g_cm3': ..., 'n_valence': ..., 'molar_mass': ...}."
                    )
                rho, nv, mw, eg = TPP2M_MATERIALS[mat_key]
            return tpp2m_imfp_angstrom(
                energies_ev, rho_g_cm3=rho, n_valence=nv, molar_mass=mw, band_gap_ev=eg
            )
        raise ValueError(f"Unknown IMFP specification: {imfp!r}")

    if callable(imfp):
        vals = np.asarray(imfp(energies_ev), dtype=np.float64)
        if vals.ndim == 0:
            vals = np.full(energies_ev.shape, float(vals), dtype=np.float64)
    elif np.ndim(imfp) == 0:
        vals = np.full(energies_ev.shape, float(np.asarray(imfp).item()), dtype=np.float64)
    else:
        vals = np.asarray(imfp, dtype=np.float64)

    if vals.shape != energies_ev.shape:
        raise ValueError(f"IMFP shape {vals.shape} must match energies shape {energies_ev.shape}")
    if not np.all(np.isfinite(vals)) or np.any(vals <= 0.0):
        raise ValueError("Custom IMFP values must be finite and strictly positive (in Angstroms).")
    return vals
