"""MsSpec / PHAGEN drop-in adapters (tmatrix.tl / fort.35, tmatrix.rad / fort.55, cluster.clu)."""

from __future__ import annotations

import pathlib
import re
import numpy as np

from ..constants import BOHR_TO_ANGSTROM, RY_TO_EV

_FLOAT_RE = re.compile(r"[+-]?(?:\d+\.\d*|\.\d+)(?:[EeDd][+-]?\d+)?")


def read_tmatrix_tl(path: str | pathlib.Path) -> dict:
    """Parse MsSpec fort.35 / tmatrix.tl into structured arrays."""
    lines = pathlib.Path(path).read_text(encoding="utf-8").splitlines()
    idx = 0
    header = [int(x) for x in lines[idx].split()]
    idx += 1
    nat, ne, itl, ipot, lmax_mode = header[:5]
    energies_ev = []
    lmax_all = np.zeros((nat, ne), dtype=int)
    tl_all = [[None for _ in range(ne)] for _ in range(nat)]

    for ie in range(ne):
        while idx < len(lines) and not lines[idx].strip():
            idx += 1
        if idx < len(lines) and "KINETIC ENERGY POINT" in lines[idx]:
            m = re.search(r":\s*([+-]?[0-9.eEdD+-]+)\s*eV", lines[idx])
            energies_ev.append(float(m.group(1)) if m else float("nan"))
            idx += 1
        lmaxs: list[int] = []
        while len(lmaxs) < nat and idx < len(lines):
            toks = lines[idx].split()
            if toks and all(re.match(r"^[+-]?\d+$", t) for t in toks):
                lmaxs.extend(int(t) for t in toks)
                idx += 1
            else:
                break
        lmax_all[:, ie] = lmaxs[:nat]
        for ia in range(nat):
            while idx < len(lines) and "ATOM" not in lines[idx]:
                idx += 1
            if idx >= len(lines):
                raise ValueError(f"Unexpected EOF in {path} at ie={ie}, ia={ia}")
            idx += 1
            nl = lmax_all[ia, ie] + 1
            rows = []
            for _ in range(nl):
                vals = [float(x.replace("D", "E").replace("d", "e")) for x in _FLOAT_RE.findall(lines[idx])]
                rows.append(vals)
                idx += 1
            tl_all[ia][ie] = np.asarray(rows, dtype=np.float64)

    return {
        "nat": nat,
        "ne": ne,
        "itl": itl,
        "ipot": ipot,
        "lmax_mode": lmax_mode,
        "energies_ev": np.asarray(energies_ev, dtype=np.float64),
        "lmax": lmax_all,
        "tl": tl_all,
    }


def write_tmatrix_tl(
    path: str | pathlib.Path,
    k_angs: np.ndarray,
    tl: list[list[np.ndarray]],
    energies_ev: np.ndarray | None = None,
    itl: int = 1,
    ipot: int = 2,
    lmax_mode: int = 0,
    tl_spin: list[list[np.ndarray]] | None = None,
) -> None:
    """Write MsSpec-compatible fort.35 / tmatrix.tl file matching PHAGEN/do_main.f."""
    del energies_ev  # Fortran tmatrix.tl carries no kinetic-energy text banner
    nat = len(tl)
    ne = len(k_angs)
    k_arr = np.asarray(k_angs, dtype=np.complex128)
    out_lines = [f"{nat:9d}{ne:9d}{itl:9d}{ipot:9d}{lmax_mode:9d}"]

    for ie in range(ne):
        lmax_row = [tl[ia][ie].shape[0] - 1 for ia in range(nat)]
        for start in range(0, nat, 4):
            chunk = lmax_row[start : start + 4]
            out_lines.append("".join(f"{val:9d}" for val in chunk))
        kr = float(k_arr[ie].real)
        ki = float(k_arr[ie].imag)
        for ia in range(nat):
            out_lines.append(f"--------------------------  ATOM {ia + 1:3d}  -----------------------")
            arr = np.asarray(tl[ia][ie], dtype=np.complex128)
            arr2 = np.asarray(tl_spin[ia][ie], dtype=np.complex128) if tl_spin is not None else None
            for l in range(arr.shape[0]):
                base = f"   {kr:9.4f} {ki:9.4f}     {arr[l].real:13.6E}     {arr[l].imag:13.6E}"
                if arr2 is not None:
                    base += f"     {arr2[l].real:13.6E}     {arr2[l].imag:13.6E}"
                out_lines.append(base)

    pathlib.Path(path).write_text("\n".join(out_lines) + "\n", encoding="utf-8")


def read_cluster_clu(path: str | pathlib.Path) -> tuple[np.ndarray, np.ndarray, int]:
    """Read MsSpec cluster.clu -> (positions, proto_indices_1based, ipha)."""
    lines = [ln.rstrip("\r\n") for ln in pathlib.Path(path).read_text(encoding="utf-8").splitlines() if ln.strip()]
    ipha = int(lines[0].split()[0])
    atom_lines = lines[1:]
    nat = len(atom_lines)
    pos = np.zeros((nat, 3), dtype=np.float64)
    proto = np.zeros(nat, dtype=int)
    for i, ln in enumerate(atom_lines):
        if len(ln) >= 51 and "." in ln[20:30] and "." in ln[30:40] and "." in ln[40:50]:
            pos[i, 0] = float(ln[20:30])
            pos[i, 1] = float(ln[30:40])
            pos[i, 2] = float(ln[40:50])
            proto[i] = int(ln[50:].strip().split()[0])
        else:
            toks = ln.split()
            pos[i, 0] = float(toks[3])
            pos[i, 1] = float(toks[4])
            pos[i, 2] = float(toks[5])
            proto[i] = int(toks[6])
    return pos, proto, ipha


def read_tmatrix_rad_values(path: str | pathlib.Path) -> np.ndarray:
    """Extract numeric radial matrix element floats from fort.55 / tmatrix.rad."""
    vals = []
    for ln in pathlib.Path(path).read_text(encoding="utf-8").splitlines():
        if "irregular" in ln.lower() and "==" in ln:
            continue
        for tok in _FLOAT_RE.findall(ln):
            vals.append(float(tok.replace("D", "E").replace("d", "e")))
    return np.asarray(vals, dtype=np.float64)


def write_cluster_clu(
    path: str | pathlib.Path,
    positions_angstrom: np.ndarray,
    proto_indices_1based: np.ndarray,
    symbols: list[str] | None = None,
    ipha: int = 2,
    atomic_numbers: np.ndarray | None = None,
) -> None:
    """Write MsSpec-compatible cluster.clu matching Fortran FORMAT 779 (11X,A2,5X,I2,3F10.4,I5)."""
    pos = np.asarray(positions_angstrom, dtype=np.float64)
    proto = np.asarray(proto_indices_1based, dtype=np.int64)
    n = pos.shape[0]
    lines = [f"{int(ipha):31d}"]
    for i in range(n):
        sym = (symbols[i] if symbols is not None else "X").strip()[:2]
        z_val = int(atomic_numbers[i]) if atomic_numbers is not None else 0
        # Cols: 1..5 idx, 6..11 spaces (total 11 chars), 12..13 sym, 14..18 spaces (5), 19..20 Z (I2), 21..50 XYZ (3F10.4), 51..55 proto (I5)
        lines.append(
            f"{i + 1:5d}      {sym:>2s}     {z_val:2d}"
            f"{pos[i, 0]:10.4f}{pos[i, 1]:10.4f}{pos[i, 2]:10.4f}{int(proto[i]):5d}"
        )
    pathlib.Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_tmatrix_rad(
    path: str | pathlib.Path,
    k_eff_bohr: np.ndarray,
    e1: np.ndarray,
    e2: np.ndarray,
    t_e1: np.ndarray,
    t_e2: np.ndarray,
    relativity: str = "sr",
    spectroscopy: str = "PED",
    e1_so: np.ndarray | None = None,
    e2_so: np.ndarray | None = None,
    t_e1_so: np.ndarray | None = None,
    t_e2_so: np.ndarray | None = None,
) -> None:
    """Write MsSpec-compatible fort.55 / tmatrix.rad file (version 1.1 format)."""
    spec_tag = "XAS " if spectroscopy.upper() == "XAS" else "PED "
    rel_l = relativity.lower()
    corr_map = {
        "nr": "non-relativistic    ",
        "sr": "scalar relativistic ",
        "so": "spin-orbit          ",
    }
    corr = corr_map.get(rel_l, "scalar relativistic ")
    lines = [
        "-" * 138,
        f"                                   matrix elements of {spec_tag:<4s} with corrections of type: {corr:<20s}",
        "-" * 138,
    ]
    if spectroscopy.upper() != "LEED":
        lines.extend([
            "                electric dipole radial integrals       +                      electric quadrupole radial integrals",
            "-" * 55 + "+" + "-" * 82,
            "      R(li --> li - 1)           R(li --> li + 1)      +      R(li --> li - 2)           R(li --> li)               R(li --> li + 2)",
            "-" * 55 + "+" + "-" * 82,
        ])

    def _conv(raw_val: complex, t_val: complex, k_b: complex) -> complex:
        if raw_val == 0.0 or abs(t_val) < 1e-30:
            return 0.0 + 0.0j
        val = np.conj((raw_val / t_val) * np.sqrt(k_b / np.pi))
        # Match phagen_scf.f sqrt(dmxx * xe / pi / l_f) principal square-root branch (Re >= 0).
        return -val if val.real < 0.0 else val

    def _fmt_line(d0: complex, d1: complex, q0: complex, q1: complex, q2: complex, tag: str) -> str:
        return (
            f" {d0.real:12.5E} {d0.imag:12.5E}  {d1.real:12.5E} {d1.imag:12.5E}"
            f"    {q0.real:12.5E} {q0.imag:12.5E}  {q1.real:12.5E} {q1.imag:12.5E}"
            f"  {q2.real:12.5E} {q2.imag:12.5E}    {tag}"
        )

    if spectroscopy.upper() != "LEED":
        n_e = len(k_eff_bohr)
        for ie in range(n_e):
            kb = complex(k_eff_bohr[ie])
            d0 = _conv(e1[ie, 0], t_e1[ie, 0], kb)
            d1 = _conv(e1[ie, 1], t_e1[ie, 1], kb)
            q0 = _conv(e2[ie, 0], t_e2[ie, 0], kb)
            q1 = _conv(e2[ie, 1], t_e2[ie, 1], kb)
            q2 = _conv(e2[ie, 2], t_e2[ie, 2], kb)
            lines.append(_fmt_line(d0, d1, q0, q1, q2, "regular  "))
            if rel_l == "so" and e1_so is not None and e2_so is not None and t_e1_so is not None and t_e2_so is not None:
                ds0 = _conv(e1_so[ie, 0], t_e1_so[ie, 0], kb)
                ds1 = _conv(e1_so[ie, 1], t_e1_so[ie, 1], kb)
                qs0 = _conv(e2_so[ie, 0], t_e2_so[ie, 0], kb)
                qs1 = _conv(e2_so[ie, 1], t_e2_so[ie, 1], kb)
                qs2 = _conv(e2_so[ie, 2], t_e2_so[ie, 2], kb)
                lines.append(_fmt_line(ds0, ds1, qs0, qs1, qs2, "spin-orbit"))

    pathlib.Path(path).write_text("\n".join(lines) + "\n", encoding="utf-8")
