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
    """Write MsSpec-compatible fort.35 / tmatrix.tl file."""
    nat = len(tl)
    ne = len(k_angs)
    k_arr = np.asarray(k_angs, dtype=np.complex128)
    out_lines = [f"{nat:5d}{ne:5d}{itl:5d}{ipot:5d}{lmax_mode:5d}"]

    for ie in range(ne):
        e_val = (
            float(energies_ev[ie])
            if energies_ev is not None
            else float(np.real((k_arr[ie] * BOHR_TO_ANGSTROM) ** 2) * RY_TO_EV)
        )
        out_lines.append(f"++++++++++++++  KINETIC ENERGY POINT {ie + 1:4d} : {e_val:8.2f} eV ++++++++++++++")
        lmax_row = [tl[ia][ie].shape[0] - 1 for ia in range(nat)]
        for start in range(0, nat, 4):
            chunk = lmax_row[start : start + 4]
            out_lines.append("".join(f"{val:9d}" for val in chunk))
        kr = float(k_arr[ie].real)
        ki = float(k_arr[ie].imag)
        for ia in range(nat):
            out_lines.append(f" ATOM {ia + 1:5d}")
            arr = np.asarray(tl[ia][ie], dtype=np.complex128)
            arr2 = np.asarray(tl_spin[ia][ie], dtype=np.complex128) if tl_spin is not None else None
            for l in range(arr.shape[0]):
                base = (
                    f"{kr:19.6E}{ki:18.6E}{arr[l].real:18.6E}{arr[l].imag:18.6E}"
                )
                if arr2 is not None:
                    base += f"{arr2[l].real:18.6E}{arr2[l].imag:18.6E}"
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
