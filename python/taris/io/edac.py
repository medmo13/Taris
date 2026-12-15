"""EDAC phases file parser and writer (matching edac.cpp atomic_scattering::read_phases)."""

from __future__ import annotations

import pathlib
import numpy as np


def _token_stream(text: str) -> list[str]:
    tokens: list[str] = []
    for line in text.splitlines():
        clean = line.split("#", 1)[0].strip()
        if clean:
            tokens.extend(clean.split())
    return tokens


def read_phases(path: str | pathlib.Path) -> dict:
    """Read an EDAC external phase/t-matrix file (`phases` format in edac.cpp:12726)."""
    toks = _token_stream(pathlib.Path(path).read_text(encoding="utf-8"))
    pos = 0
    n_k = int(toks[pos]); pos += 1
    units = "k(A)"
    if n_k > 1:
        units = toks[pos]; pos += 1
    lmax = int(toks[pos]); pos += 1
    mode = toks[pos].lower(); pos += 1
    if mode not in ("regular", "ex", "so"):
        raise ValueError(f"Unsupported EDAC phases mode: {mode}")
    n_c = 1 if mode == "regular" else 2
    comp_str = toks[pos].lower(); pos += 1
    if comp_str == "tl":
        comp_str = "tmatrix"
    if comp_str not in ("real", "complex", "tmatrix"):
        raise ValueError(f"Unsupported EDAC component tag: {comp_str}")

    nl = lmax + 1
    k_vals = np.zeros(n_k, dtype=np.float64)
    if comp_str == "real":
        data = np.zeros((n_k, n_c, nl), dtype=np.float64)
    else:
        data = np.zeros((n_k, n_c, nl), dtype=np.complex128)

    for ik in range(n_k):
        if n_k > 1:
            k_vals[ik] = float(toks[pos]); pos += 1
        for ic in range(n_c):
            for l in range(nl):
                re_v = float(toks[pos]); pos += 1
                if comp_str == "real":
                    data[ik, ic, l] = re_v
                else:
                    im_v = float(toks[pos]); pos += 1
                    data[ik, ic, l] = re_v + 1j * im_v

    return {
        "n_k": n_k,
        "units": units,
        "lmax": lmax,
        "mode": mode,
        "comp": comp_str,
        "k": k_vals,
        "data": data,
    }


def write_phases(
    path: str | pathlib.Path,
    k_vals: np.ndarray,
    data: np.ndarray,
    mode: str = "regular",
    comp: str = "complex",
    units: str = "k(A)",
) -> None:
    """Write an EDAC-compatible external scattering file (`regular`/`ex`/`so` & `real`/`complex`/`tmatrix`)."""
    k_arr = np.asarray(k_vals, dtype=np.float64)
    d_arr = np.asarray(data)
    if d_arr.ndim == 2:
        d_arr = d_arr[:, np.newaxis, :]
    n_k, n_c, nl = d_arr.shape
    lmax = nl - 1
    mode_l = mode.lower()
    comp_l = comp.lower()

    lines = [f"{n_k} {units} {lmax} {mode_l} {comp_l}" if n_k > 1 else f"1 {lmax} {mode_l} {comp_l}"]
    for ik in range(n_k):
        row = [f"{k_arr[ik]:.8f}"] if n_k > 1 else []
        for ic in range(n_c):
            for l in range(nl):
                val = d_arr[ik, ic, l]
                if comp_l == "real":
                    row.append(f"{float(np.real(val)):.10e}")
                else:
                    row.append(f"{float(np.real(val)):.10e} {float(np.imag(val)):.10e}")
        lines.append(" ".join(row))
    pathlib.Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_rmat(
    path: str | pathlib.Path,
    k_vals: np.ndarray,
    e1: np.ndarray,
    l0: int,
    units: str = "k(A)",
) -> None:
    """Write an EDAC-compatible radial matrix file (`rmat <file>`, `regular2` Re/Im format).

    EDAC expects rmat[0] = E1(l0 -> l0 + 1) and rmat[1] = E1(l0 -> l0 - 1) (zero when l0 == 0).
    """
    k_arr = np.asarray(k_vals, dtype=np.float64)
    e1_arr = np.asarray(e1, dtype=np.complex128)
    n_k = len(k_arr)
    header = (
        f"{n_k} {units} regular2 {int(l0)}"
        if n_k > 1
        else f"1 regular2 {int(l0)}"
    )
    lines = [header]
    for ik in range(n_k):
        row = [f"{k_arr[ik]:.8f}"] if n_k > 1 else []
        # EDAC order: column 0 = l0 + 1 (e1[ik, 1]), column 1 = l0 - 1 (e1[ik, 0])
        for ch in (1, 0):
            v = e1_arr[ik, ch]
            row.append(f"{float(v.real):.10e} {float(v.imag):.10e}")
        lines.append(" ".join(row))
    pathlib.Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
