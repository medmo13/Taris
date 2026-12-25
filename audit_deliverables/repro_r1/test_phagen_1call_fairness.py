#!/usr/bin/env python3
"""Audit baseline fairness: 1-call vs multi-call PHAGEN, FEFF10 SCF/atoms/energies, and compiler flags."""

from __future__ import annotations

import contextlib
import io
import json
import pathlib
import tempfile
import time
import numpy as np

import msspec
from msspec.calculator import MSSPEC
from ase import Atoms
from ase.build import bulk
import taris

OUT_PATH = pathlib.Path(
    "/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit/audit_deliverables/repro_r1/baseline_fairness_audit.json"
)


def main() -> None:
    report: dict = {"msspec_file": str(pathlib.Path(msspec.__file__).resolve())}

    # 1. Inspect FEFF10 examples/XANES/Cu/feff.inp vs FEFF6L feff.inp
    f10_inp = pathlib.Path(
        "/home/mohammed/Desktop/REAL-WORK/000000spec_CODES/online_codes/feff10/feff10_github/examples/XANES/Cu/feff.inp"
    ).read_text()
    f10_atoms = [
        ln for ln in f10_inp.split("ATOMS")[1].splitlines()
        if ln.strip() and not ln.strip().startswith("*") and not ln.strip().startswith("END")
    ]
    f6_inp = pathlib.Path(
        "/home/mohammed/Desktop/REAL-WORK/000000spec_CODES/spec_CODES/Feff6ldist/feff.inp"
    ).read_text()
    f6_atoms = [
        ln for ln in f6_inp.split("ATOMS")[1].splitlines()
        if ln.strip() and not ln.strip().startswith("*") and not ln.strip().startswith("END")
    ]
    report["feff_input_comparison"] = {
        "feff10_n_atoms": len(f10_atoms),
        "feff10_has_scf": "SCF" in f10_inp,
        "feff10_scf_line": [ln.strip() for ln in f10_inp.splitlines() if ln.strip().startswith("SCF")],
        "feff10_fms_line": [ln.strip() for ln in f10_inp.splitlines() if ln.strip().startswith("FMS")],
        "feff10_xanes_line": [ln.strip() for ln in f10_inp.splitlines() if ln.strip().startswith("XANES")],
        "feff6l_n_atoms": len(f6_atoms),
        "feff6l_has_scf": "SCF" in f6_inp,
    }

    # 2. Pure PHAGEN 1T: Native single-call multi-energy vs benchmark's per-energy fresh-folder loop
    # Case A: Cu 55-at, 37 energies (21.9..1524.0 eV, uniform delta=41.725 eV)
    cl_t = taris.make_fcc_cluster("Cu", 3.61, 5.2, core_hole_label="1s")
    cl_ase = taris.surface.cluster_to_ase(cl_t)
    cl_ase.absorber = 0
    delta_37 = (1524.0 - 21.9) / 36.0

    times_cu55_1call = []
    ne_cu55 = 0
    for _ in range(3):
        with tempfile.TemporaryDirectory() as td:
            c = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=str(pathlib.Path(td) / "p1"))
            c.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
            c.tmatrix_parameters.set_parameter("lmaxt", 12)
            c.phagen_parameters.set_parameter("relc", "sr")
            c.phagen_parameters.set_parameter("enunit", "eV")
            c.phagen_parameters.set_parameter("emin", 21.9)
            c.phagen_parameters.set_parameter("emax", 1524.0 + 0.01)
            c.phagen_parameters.set_parameter("delta", delta_37)
            c.set_atoms(cl_ase)
            t0 = time.perf_counter()
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                c.run_phagen()
            times_cu55_1call.append(time.perf_counter() - t0)
            tl = taris.io.msspec.read_tmatrix_tl(pathlib.Path(c.tmp_folder) / "output" / "tmatrix.tl")
            ne_cu55 = int(tl["ne"])

    # Case B: Disordered Cu N=200, 10 energies (100..1000 eV, delta=100 eV)
    rng = np.random.default_rng(12345)
    b = bulk("Cu", "fcc", a=3.615, cubic=True).repeat((5, 5, 5))
    pos = np.asarray(b.get_positions(), dtype=np.float64)
    pos -= np.median(pos, axis=0)
    order = np.argsort(np.linalg.norm(pos, axis=1))[:200]
    pos = pos[order]
    pos[1:] += rng.normal(0.0, 0.08, size=(199, 3))
    cl_200 = Atoms(symbols=["Cu"] * 200, positions=pos)
    cl_200.absorber = 0

    times_cu200_1call = []
    ne_cu200 = 0
    for _ in range(2):
        with tempfile.TemporaryDirectory() as td:
            c = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=str(pathlib.Path(td) / "p200"))
            c.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
            c.tmatrix_parameters.set_parameter("lmaxt", 12)
            c.phagen_parameters.set_parameter("relc", "sr")
            c.phagen_parameters.set_parameter("enunit", "eV")
            c.phagen_parameters.set_parameter("emin", 100.0)
            c.phagen_parameters.set_parameter("emax", 1000.0 + 0.01)
            c.phagen_parameters.set_parameter("delta", 100.0)
            c.set_atoms(cl_200)
            t0 = time.perf_counter()
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                c.run_phagen()
            times_cu200_1call.append(time.perf_counter() - t0)
            tl2 = taris.io.msspec.read_tmatrix_tl(pathlib.Path(c.tmp_folder) / "output" / "tmatrix.tl")
            ne_cu200 = int(tl2["ne"])

    report["phagen_1call_vs_loop"] = {
        "cu55_37e": {
            "n_energies_generated": ne_cu55,
            "native_1call_median_s": float(np.median(times_cu55_1call)),
            "native_1call_raw_s": times_cu55_1call,
            "paper_37call_loop_s": 24.519,
            "artificial_slowdown_factor": 24.519 / float(np.median(times_cu55_1call)),
        },
        "cu200_dis_10e": {
            "n_energies_generated": ne_cu200,
            "native_1call_median_s": float(np.median(times_cu200_1call)),
            "native_1call_raw_s": times_cu200_1call,
            "paper_10call_loop_s": 44.095,
            "artificial_slowdown_factor": 44.095 / float(np.median(times_cu200_1call)),
        },
    }

    OUT_PATH.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
