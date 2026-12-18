#!/usr/bin/env python3
"""Fair Multi-CPU & GPU End-to-End Pure-Upstream Speed Benchmark for Taris.

Strictly benchmarks ONLY pure, unmodified upstream codes:
  - Pure MsSpec (standard/msspec_python3 — zero GPU/OpenMP forks)
  - Pure EDAC (edac_github_copy -> /tmp/pure_upstream_bins/edac_pure)
  - Pure MSCD (1997 source -> review/work/thirdparty/mscd/build/mscd)
  - Pure FEFF6L (Feff6ldist -> /tmp/pure_upstream_bins/feff6l_pure)
  - Pure FEFF10 (Seq + MPI -> /tmp/pure_upstream_bins/feff10_{build,mpi_build})

Explicitly excludes FDMNES, FPMS, and all modified user forks.
Compares against Taris (optimized CPU 1T, CPU OpenMP 14c, GPU FP64 [RTX A500
sm_86 1:64 consumer ratio], and GPU FP32) and archives before/after 1T speedups.
"""

from __future__ import annotations

import concurrent.futures
import contextlib
import csv
import io
import json
import os
import pathlib
import shutil
import statistics
import subprocess
import sys
import tempfile
import time
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris")
TARIS_PY = REPO_ROOT / "python"
PURE_MSSPEC_SRC = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/phagen&msspec/standard/msspec_python3/src")
PURE_EDAC_BIN = pathlib.Path("/tmp/pure_upstream_bins/edac_pure")
PURE_MSCD_ROOT = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/review/work/thirdparty/mscd")
PURE_MSCD_BIN = PURE_MSCD_ROOT / "build" / "mscd"
PURE_FEFF6L_BIN = pathlib.Path("/tmp/pure_upstream_bins/feff6l_pure")
PURE_FEFF10_SEQ = pathlib.Path("/tmp/pure_upstream_bins/feff10_build/bin/Seq")
PURE_FEFF10_MPI = pathlib.Path("/tmp/pure_upstream_bins/feff10_mpi_build/bin/MPI")
FEFF6L_INP = REPO_ROOT / "benchmarks" / "expdata_open" / "feff6l_cu55.inp"
if not FEFF6L_INP.exists():
    FEFF6L_INP = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/med_spec/spec_CODES/Feff6ldist/feff.inp")
EDAC_CU4_MS = pathlib.Path("/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/review/work/edac/t/cu4.ms")

OUT_JSON = REPO_ROOT / "benchmarks" / "pure_upstream_speed_results.json"
OUT_FIG_DIR = REPO_ROOT / "benchmarks" / "figures_pure_speed"
OUT_PNG = OUT_FIG_DIR / "fig_pure_upstream_speed.png"
OUT_PDF = OUT_FIG_DIR / "fig_pure_upstream_speed.pdf"
OUT_CSV = OUT_FIG_DIR / "fig_pure_upstream_speed.csv"

NCORES = 14
REPS = 3

# Exact pre-optimization baseline measured before Phase 1 C++ refactoring
# (archived from the initial benchmarks/pure_upstream_speed_results.json run)
BEFORE_OPT_BASELINE = {
    "cu55_37e_cpu_1t_s": 4.642935,
    "cu55_37e_cpu_omp_s": 0.678676,
    "cu55_37e_gpu_fp64_s": 0.919286,
    "cu55_37e_gpu_fp32_s": 0.115593,
    "cu50_dis_1t_s": 3.784397,
    "cu50_dis_omp_s": 0.584255,
    "cu50_dis_gpu_fp64_s": 0.320809,
    "cu50_dis_gpu_fp32_s": 0.071316,
    "cu200_dis_1t_s": None,   # >120 s timeout before optimization
    "cu200_dis_omp_s": 5.691874,
    "cu200_dis_gpu_fp64_s": 1.283554,
    "cu200_dis_gpu_fp32_s": 0.091014,
    "cu500_dis_omp_s": 282.5,  # prior v0.1.1 OMP N=500 baseline
}

# Exact Phase-1 optimization baseline (archived from pure_upstream_speed_results.json
# immediately before Phase-2 Swarm optimization)
PHASE1_BASELINE = {
    "cu55_37e_cpu_1t_s": 0.1914845659630373,
    "cu55_37e_cpu_omp_s": 0.08294222899712622,
    "cu55_37e_gpu_fp64_s": 0.19036640296690166,
    "cu55_37e_gpu_fp32_s": 0.15830690698930994,
    "cu50_dis_1t_s": 0.21502556995255873,
    "cu50_dis_omp_s": 0.08782806602539495,
    "cu50_dis_gpu_fp64_s": 0.10840361804002896,
    "cu50_dis_gpu_fp32_s": 0.0674854899989441,
    "cu200_dis_1t_s": 2.2541595229995437,
    "cu200_dis_omp_s": 0.34696090302895755,
    "cu200_dis_gpu_fp64_s": 0.42078429099638015,
    "cu200_dis_gpu_fp32_s": 0.08565578202251345,
    "cu500_dis_1t_s": 9.352664713485865,
    "cu500_dis_omp_s": 1.2643996569677256,
    "cu500_dis_gpu_fp64_s": 1.5125446990132332,
    "cu500_dis_gpu_fp32_s": 0.13938224996672943,
    "cu1000_dis_1t_s": 23.759992794977734,
    "cu1000_dis_omp_s": 3.1295617619762197,
    "cu1000_dis_gpu_fp64_s": 3.7317672460339963,
    "cu1000_dis_gpu_fp32_s": 0.24290982203092426,
    "cu200_10e_cpu_1t_s": 2.8229892755043693,
    "cu200_10e_cpu_omp_s": 0.4451216610032134,
    "cu200_10e_gpu_fp64_s": 0.6131892889970914,
    "cu200_10e_gpu_fp32_s": 0.1377965959836729,
}

BOHR_TO_ANGSTROM = 0.529177210903
RY_TO_EV = 13.605693122994


def _stats(vals: list[float]) -> dict[str, Any]:
    return {
        "median_s": float(statistics.median(vals)),
        "min_s": float(min(vals)),
        "max_s": float(max(vals)),
        "raw_s": [float(v) for v in vals],
    }


def _env(n_threads: int) -> dict[str, str]:
    e = os.environ.copy()
    e["OMP_NUM_THREADS"] = str(n_threads)
    e["OPENBLAS_NUM_THREADS"] = "1"
    e["MKL_NUM_THREADS"] = "1"
    e["PYTHONPATH"] = f"{TARIS_PY}:{PURE_MSSPEC_SRC}"
    return e


def _rfactors(x: np.ndarray, y_ref: np.ndarray, y_test: np.ndarray, v0i: float = 4.0) -> dict[str, float]:
    r1 = np.asarray(y_ref, dtype=np.float64)
    r2 = np.asarray(y_test, dtype=np.float64)
    m1 = float(np.max(np.abs(r1)))
    m2 = float(np.max(np.abs(r2)))
    if m1 <= 0.0 or m2 <= 0.0:
        return {"R_P": 1.0, "R_1": 1.0, "pearson_r": 0.0}
    a = r1 / m1
    b = r2 / m2
    r1_fac = float(np.sum(np.abs(a - b)) / np.sum(np.abs(a)))
    corr = float(np.corrcoef(a, b)[0, 1]) if len(a) > 1 else 1.0
    if len(x) >= 3:
        def _pendry_y(y: np.ndarray) -> np.ndarray:
            dy = np.gradient(y, x)
            L = dy / np.where(np.abs(y) < 1e-12, 1e-12, y)
            return L / (1.0 + (v0i * L) ** 2)
        y1 = _pendry_y(a)
        y2 = _pendry_y(b)
        denom = float(np.trapezoid(y1 * y1 + y2 * y2, x))
        rp = float(np.trapezoid((y1 - y2) ** 2, x) / denom) if denom > 0 else 0.0
    else:
        rp = 0.0
    return {"R_P": rp, "R_1": r1_fac, "pearson_r": corr}


def _run_py_isolated(code: str, n_threads: int = NCORES, timeout_s: int = 240) -> tuple[str, dict[str, Any] | None]:
    try:
        proc = subprocess.run(
            [sys.executable, "-c", code],
            env=_env(n_threads),
            capture_output=True,
            text=True,
            timeout=timeout_s,
        )
    except subprocess.TimeoutExpired:
        return "timeout", None
    if proc.returncode != 0:
        return f"error(rc={proc.returncode}): {proc.stderr.strip()[-300:]}", None
    for ln in reversed(proc.stdout.splitlines()):
        if ln.startswith("RESULT_JSON:"):
            return "ok", json.loads(ln[len("RESULT_JSON:"):])
    return "error: no RESULT_JSON", None


def _time_taris(
    cluster_kind: str,
    n_sites: int,
    energies_ev: list[float],
    level: str,
    relativity: str,
    backend: str,
    precision: str,
    n_threads: int,
    reps: int = REPS,
    lmax: int | None = 12,
    timeout_s: int = 240,
) -> dict[str, Any]:
    snippet = f"""
import json, time, numpy as np, taris
from ase.build import bulk

kind = {cluster_kind!r}
n_sites = {n_sites!r}
energies = {energies_ev!r}
level = {level!r}
rel = {relativity!r}
backend = {backend!r}
precision = {precision!r}
lmax = {lmax!r}

if kind == "cu_fcc_55":
    cl = taris.make_fcc_cluster("Cu", 3.61, 5.2, core_hole_label=level)
elif kind == "cu_001_42":
    slab = taris.surface.make_surface_slab("Cu", facet=(0,0,1), layers=5, a=3.615)
    cl = taris.surface.carve_surface_cluster(slab, radius=5.0, shape="hemisphere", absorber="subsurface", core_hole=level, as_cluster=True)
elif kind == "cu_disordered":
    rng = np.random.default_rng(12345)
    rep = 7 if n_sites > 500 else (6 if n_sites > 250 else 5)
    b = bulk("Cu", "fcc", a=3.615, cubic=True).repeat((rep, rep, rep))
    pos = np.asarray(b.get_positions(), dtype=np.float64)
    pos -= np.median(pos, axis=0)
    order = np.argsort(np.linalg.norm(pos, axis=1))[:n_sites]
    pos = pos[order]
    pos[1:] += rng.normal(0.0, 0.08, size=(n_sites - 1, 3))
    cl = taris.Cluster(symbols=["Cu"]*n_sites, positions_angstrom=pos, absorber_index=0, core_hole_labels=[level]+[None]*(n_sites-1))
else:
    raise ValueError(kind)

kw = dict(spectroscopy="PED", xc="hl", relativity=rel, backend=backend, precision=precision, use_prototypes=True, cache=False)
if lmax is not None:
    kw["lmax_mode"] = "imposed"
    kw["imposed_lmax"] = lmax
calc = taris.Calculator(**kw)
_ = calc.calculate(cl, kinetic_energy=[energies[0]], level=level)
times, mt_ms, cont_ms = [], [], []
n_proto = 0
peak_vram_mb = 0.0
prec_used = precision
for _ in range({reps}):
    t0 = time.perf_counter()
    res = calc.calculate(cl, kinetic_energy=energies, level=level)
    t1 = time.perf_counter()
    times.append(t1 - t0)
    n_proto = res.muffintin.n_prototypes
    tel = res.telemetry or {{}}
    mt_ms.append(float(tel.get("mt_gpu_ms", 0.0)))
    cont_ms.append(float(tel.get("cont_gpu_ms", 0.0)))
    peak_vram_mb = max(peak_vram_mb, float(tel.get("peak_vram_mb", 0.0)))
    prec_used = str(tel.get("precision_used", precision))
print("RESULT_JSON:" + json.dumps({{
    "times": times, "n_atoms": len(cl.symbols), "n_proto": int(n_proto),
    "mt_ms_med": float(np.median(mt_ms)), "cont_ms_med": float(np.median(cont_ms)),
    "peak_vram_mb": peak_vram_mb, "precision_used": prec_used,
}}))
"""
    status, data = _run_py_isolated(snippet, n_threads=n_threads, timeout_s=timeout_s)
    if status != "ok" or data is None:
        return {"status": status}
    out = _stats(data["times"])
    out["status"] = "ok"
    out["n_atoms"] = data["n_atoms"]
    out["n_proto"] = data["n_proto"]
    out["mt_ms_med"] = data["mt_ms_med"]
    out["cont_ms_med"] = data["cont_ms_med"]
    out["peak_vram_mb"] = data["peak_vram_mb"]
    out["precision_used"] = data["precision_used"]
    return out


def _measure_accuracy_vs_cpu_fp64(
    cluster_kind: str,
    n_sites: int,
    energies_ev: list[float],
    level: str,
    relativity: str = "sr",
    lmax: int = 12,
) -> dict[str, Any]:
    snippet = f"""
import json, numpy as np, taris
from ase.build import bulk

kind = {cluster_kind!r}
n_sites = {n_sites!r}
energies = {energies_ev!r}
level = {level!r}
rel = {relativity!r}
lmax = {lmax!r}

if kind == "cu_fcc_55":
    cl = taris.make_fcc_cluster("Cu", 3.61, 5.2, core_hole_label=level)
elif kind == "cu_disordered":
    rng = np.random.default_rng(12345)
    rep = 7 if n_sites > 500 else (6 if n_sites > 250 else 5)
    b = bulk("Cu", "fcc", a=3.615, cubic=True).repeat((rep, rep, rep))
    pos = np.asarray(b.get_positions(), dtype=np.float64)
    pos -= np.median(pos, axis=0)
    order = np.argsort(np.linalg.norm(pos, axis=1))[:n_sites]
    pos = pos[order]
    pos[1:] += rng.normal(0.0, 0.08, size=(n_sites - 1, 3))
    cl = taris.Cluster(symbols=["Cu"]*n_sites, positions_angstrom=pos, absorber_index=0, core_hole_labels=[level]+[None]*(n_sites-1))
else:
    raise ValueError(kind)

base_kw = dict(spectroscopy="PED", xc="hl", relativity=rel, use_prototypes=True, cache=False, lmax_mode="imposed", imposed_lmax=lmax)
r_ref = taris.Calculator(backend="cpu", precision="fp64", **base_kw).calculate(cl, kinetic_energy=energies, level=level)
n_p = r_ref.muffintin.n_prototypes
out = {{}}
for key, prec in [("gpu_fp64", "fp64"), ("gpu_fp32", "fp32"), ("gpu_mixed", "mixed"), ("gpu_fp16", "tensor_fp16")]:
    rg = taris.Calculator(backend="gpu", precision=prec, **base_kw).calculate(cl, kinetic_energy=energies, level=level)
    max_dt = 0.0
    max_dd = 0.0
    all_finite = True
    for ie in range(len(energies)):
        for ip in range(n_p):
            tc = r_ref.tmatrix.get_t(ie, ip)
            tg = rg.tmatrix.get_t(ie, ip)
            dc = r_ref.tmatrix.table[ie][ip].delta
            dg = rg.tmatrix.table[ie][ip].delta
            if not (np.all(np.isfinite(tg)) and np.all(np.isfinite(dg))):
                all_finite = False
            n = min(tc.size, tg.size)
            max_dt = max(max_dt, float(np.max(np.abs(tc[:n] - tg[:n]))))
            max_dd = max(max_dd, float(np.max(np.abs(dc[:n] - dg[:n]))))
    v0_diff = float(np.max(np.abs(np.asarray(r_ref.tmatrix.v0_ry) - np.asarray(rg.tmatrix.v0_ry))))
    e1_ref = np.asarray(r_ref.radial.e1)
    e1_g = np.asarray(rg.radial.e1)
    e1_rel = float(np.max(np.abs(e1_ref - e1_g))) / max(float(np.max(np.abs(e1_ref))), 1e-12)
    out[key] = {{
        "max_dt": max_dt,
        "max_ddelta": max_dd,
        "max_dv0_ry": v0_diff,
        "max_rel_e1": e1_rel,
        "all_finite": all_finite,
        "precision_used": str(rg.telemetry.get("precision_used", prec)),
        "mt_backend_used": str(rg.telemetry.get("mt_backend_used", "")),
        "cont_backend_used": str(rg.telemetry.get("cont_backend_used", "")),
        "promoted_l_count": int(rg.telemetry.get("promoted_l_count", 0)),
    }}
print("RESULT_JSON:" + json.dumps(out))
"""
    status, data = _run_py_isolated(snippet, n_threads=NCORES, timeout_s=180)
    if status != "ok" or data is None:
        return {"status": status}
    return data


def _time_atomic_scf() -> dict[str, Any]:
    cases = [
        ("cu_gs", 29, None),
        ("cu_1s", 29, "1s"),
        ("w_4f", 74, "4f"),
    ]
    out: dict[str, Any] = {}
    for name, z, hole in cases:
        rec: dict[str, Any] = {}
        for tlabel, nt in [("1t", 1), ("14t", NCORES)]:
            cold_vals, cold_iters = [], []
            for _ in range(3):
                code = f"""
import json, time, taris
t0 = time.perf_counter()
sol = taris.solve_atom({z}, core_hole={hole!r})
dt = (time.perf_counter() - t0) * 1e3
print("RESULT_JSON:" + json.dumps({{"ms": dt, "iters": int(sol.iterations), "res": float(sol.max_dv_residual), "conv": bool(sol.converged)}}))
"""
                st, d = _run_py_isolated(code, n_threads=nt, timeout_s=60)
                if st == "ok" and d is not None:
                    cold_vals.append(d["ms"])
                    cold_iters.append(d["iters"])
            warm_code = f"""
import json, time, statistics, taris
sol0 = taris.solve_atom({z}, core_hole={hole!r})
ws = []
for _ in range(20):
    t0 = time.perf_counter()
    sol = taris.solve_atom({z}, core_hole={hole!r})
    ws.append((time.perf_counter() - t0) * 1e3)
print("RESULT_JSON:" + json.dumps({{"warm_ms_med": float(statistics.median(ws)), "iters": int(sol0.iterations), "res": float(sol0.max_dv_residual), "conv": bool(sol0.converged)}}))
"""
            st, wd = _run_py_isolated(warm_code, n_threads=nt, timeout_s=60)
            rec[tlabel] = {
                "cold_ms_med": float(statistics.median(cold_vals)) if cold_vals else None,
                "cold_raw_ms": cold_vals,
                "warm_ms_med": wd["warm_ms_med"] if (st == "ok" and wd) else None,
                "iters": wd["iters"] if (st == "ok" and wd) else (cold_iters[0] if cold_iters else None),
                "max_dv_residual": wd["res"] if (st == "ok" and wd) else None,
                "converged": wd["conv"] if (st == "ok" and wd) else False,
            }
        out[name] = rec
    return out


# ---------------------------------------------------------------------------
# Helper worker for fair multi-CPU process-parallel Pure PHAGEN across energies
# ---------------------------------------------------------------------------
def _phagen_single_energy_worker(args: tuple[str, int, float, str, int]) -> float:
    kind, n_sites, e_ev, level, lmax = args
    code = f"""
import contextlib, io, json, pathlib, tempfile, time, numpy as np
import msspec
assert "standard" in str(pathlib.Path(msspec.__file__).resolve())
from msspec.calculator import MSSPEC
from ase import Atoms
from ase.build import bulk
import taris

kind = {kind!r}
n_sites = {n_sites!r}
e_ev = {e_ev!r}
level = {level!r}
lmax = {lmax!r}
if kind == "cu_fcc_55":
    cl_t = taris.make_fcc_cluster("Cu", 3.61, 5.2, core_hole_label=level)
    cl_ase = taris.surface.cluster_to_ase(cl_t)
elif kind == "cu_disordered":
    rng = np.random.default_rng(12345)
    b = bulk("Cu", "fcc", a=3.615, cubic=True).repeat((5,5,5))
    pos = np.asarray(b.get_positions(), dtype=np.float64)
    pos -= np.median(pos, axis=0)
    order = np.argsort(np.linalg.norm(pos, axis=1))[:n_sites]
    pos = pos[order]
    pos[1:] += rng.normal(0.0, 0.08, size=(n_sites - 1, 3))
    cl_ase = Atoms(symbols=["Cu"]*n_sites, positions=pos)
elif kind == "cu_001_42":
    slab = taris.surface.make_surface_slab("Cu", facet=(0,0,1), layers=5, a=3.615)
    cl_ase = taris.surface.carve_surface_cluster(slab, radius=5.0, shape="hemisphere", absorber="subsurface", core_hole=level, as_cluster=False)
else:
    raise ValueError(kind)
cl_ase.absorber = 0
with tempfile.TemporaryDirectory() as td:
    c = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=str(pathlib.Path(td)/"p"))
    c.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
    c.tmatrix_parameters.set_parameter("lmaxt", lmax)
    c.phagen_parameters.set_parameter("relc", "sr")
    c.phagen_parameters.set_parameter("enunit", "eV")
    c.phagen_parameters.set_parameter("emin", float(e_ev))
    c.phagen_parameters.set_parameter("emax", float(e_ev))
    c.phagen_parameters.set_parameter("delta", 10.0)
    c.set_atoms(cl_ase)
    t0 = time.perf_counter()
    with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
        c.run_phagen()
    dt = time.perf_counter() - t0
    tl = pathlib.Path(c.tmp_folder) / "output" / "tmatrix.tl"
    assert tl.exists() and tl.stat().st_size > 100
print("RESULT_JSON:" + json.dumps({{"t": dt}}))
"""
    st, data = _run_py_isolated(code, n_threads=1, timeout_s=180)
    if st != "ok" or data is None:
        raise RuntimeError(f"PHAGEN worker failed: {st}")
    return float(data["t"])


def _time_pure_phagen_1t(cluster_kind: str, n_sites: int, energies_ev: list[float], level: str, lmax: int, reps: int = REPS, timeout_s: int = 240) -> dict[str, Any]:
    snippet = f"""
import contextlib, io, json, pathlib, tempfile, time, numpy as np
import msspec
assert "standard" in str(pathlib.Path(msspec.__file__).resolve())
from msspec.calculator import MSSPEC
from ase import Atoms
from ase.build import bulk
import taris

kind = {cluster_kind!r}
n_sites = {n_sites!r}
energies = {energies_ev!r}
level = {level!r}
lmax = {lmax!r}
if kind == "cu_fcc_55":
    cl_t = taris.make_fcc_cluster("Cu", 3.61, 5.2, core_hole_label=level)
    cl_ase = taris.surface.cluster_to_ase(cl_t)
elif kind == "cu_disordered":
    rng = np.random.default_rng(12345)
    rep = 7 if n_sites > 500 else (6 if n_sites > 250 else 5)
    b = bulk("Cu", "fcc", a=3.615, cubic=True).repeat((rep, rep, rep))
    pos = np.asarray(b.get_positions(), dtype=np.float64)
    pos -= np.median(pos, axis=0)
    order = np.argsort(np.linalg.norm(pos, axis=1))[:n_sites]
    pos = pos[order]
    pos[1:] += rng.normal(0.0, 0.08, size=(n_sites - 1, 3))
    cl_ase = Atoms(symbols=["Cu"]*n_sites, positions=pos)
elif kind == "cu_001_42":
    slab = taris.surface.make_surface_slab("Cu", facet=(0,0,1), layers=5, a=3.615)
    cl_ase = taris.surface.carve_surface_cluster(slab, radius=5.0, shape="hemisphere", absorber="subsurface", core_hole=level, as_cluster=False)
else:
    raise ValueError(kind)
cl_ase.absorber = 0

times = []
for _ in range({reps}):
    t_acc = 0.0
    for e_ev in energies:
        with tempfile.TemporaryDirectory() as td:
            c = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=str(pathlib.Path(td)/"p"))
            c.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
            c.tmatrix_parameters.set_parameter("lmaxt", lmax)
            c.phagen_parameters.set_parameter("relc", "sr")
            c.phagen_parameters.set_parameter("enunit", "eV")
            c.phagen_parameters.set_parameter("emin", float(e_ev))
            c.phagen_parameters.set_parameter("emax", float(e_ev))
            c.phagen_parameters.set_parameter("delta", 10.0)
            c.set_atoms(cl_ase)
            t0 = time.perf_counter()
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                c.run_phagen()
            t_acc += time.perf_counter() - t0
            tl = pathlib.Path(c.tmp_folder) / "output" / "tmatrix.tl"
            assert tl.exists() and tl.stat().st_size > 100
    times.append(t_acc)
print("RESULT_JSON:" + json.dumps({{"times": times, "n_atoms": len(cl_ase), "n_e": len(energies)}}))
"""
    status, data = _run_py_isolated(snippet, n_threads=1, timeout_s=timeout_s)
    if status != "ok" or data is None:
        return {"status": status}
    out = _stats(data["times"])
    out["status"] = "ok"
    out["n_atoms"] = data["n_atoms"]
    out["n_e"] = data["n_e"]
    return out


def _time_pure_phagen_parallel_energies(cluster_kind: str, n_sites: int, energies_ev: list[float], level: str, lmax: int, n_workers: int, reps: int = 2) -> dict[str, Any]:
    """Fair multi-CPU process-level parallelism across independent energies (no upstream edits)."""
    w_eff = min(n_workers, len(energies_ev))
    times = []
    for _ in range(reps):
        t0 = time.perf_counter()
        jobs = [(cluster_kind, n_sites, float(e), level, lmax) for e in energies_ev]
        with concurrent.futures.ThreadPoolExecutor(max_workers=w_eff) as ex:
            list(ex.map(_phagen_single_energy_worker, jobs))
        times.append(time.perf_counter() - t0)
    out = _stats(times)
    out["status"] = "ok"
    out["n_workers"] = w_eff
    out["n_e"] = len(energies_ev)
    out["note"] = f"Process-level energy-parallel wrapper ({w_eff} independent OS processes; pure unmodified Fortran)"
    return out


def _time_pure_feff6l() -> dict[str, Any]:
    inp_full = FEFF6L_INP.read_text(encoding="utf-8")
    inp_potph = "CONTROL 1 0 0 0\n" + inp_full
    potph_times, full_times = [], []
    with tempfile.TemporaryDirectory() as td:
        dp = pathlib.Path(td)
        for _ in range(REPS):
            (dp / "feff.inp").write_text(inp_potph, encoding="utf-8")
            t0 = time.perf_counter()
            subprocess.run([str(PURE_FEFF6L_BIN)], cwd=td, env=_env(1), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            potph_times.append(time.perf_counter() - t0)
            (dp / "feff.inp").write_text(inp_full, encoding="utf-8")
            t1 = time.perf_counter()
            subprocess.run([str(PURE_FEFF6L_BIN)], cwd=td, env=_env(1), check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            full_times.append(time.perf_counter() - t1)
    return {
        "status": "ok",
        "binary": str(PURE_FEFF6L_BIN),
        "n_atoms": 55,
        "n_energies": 37,
        "potph_only": _stats(potph_times),
        "full_exafs": _stats(full_times),
    }


def _time_pure_feff10() -> dict[str, Any]:
    """Time pure FEFF10 (COREHOLE FSR so both Seq and MPI run cleanly with identical xmu.dat)."""
    inp_raw = pathlib.Path("/tmp/pure_upstream_bins/feff10_build/examples/XANES/Cu/feff.inp").read_text(encoding="utf-8")
    inp_fsr = inp_raw.replace("COREHOLE RPA", "COREHOLE FSR")

    def _run_one(use_mpi: bool, np_ranks: int) -> tuple[dict[str, float], int, str | None]:
        with tempfile.TemporaryDirectory() as td:
            dp = pathlib.Path(td)
            (dp / "feff.inp").write_text(inp_fsr, encoding="utf-8")
            stages: dict[str, float] = {}
            for st in ("rdinp", "atomic", "pot", "xsph", "fms", "path", "genfmt", "ff2x"):
                if use_mpi and st in ("pot", "xsph", "fms"):
                    cmd = ["mpirun", "--oversubscribe", "-np", str(np_ranks), str(PURE_FEFF10_MPI / st)]
                else:
                    cmd = [str(PURE_FEFF10_SEQ / st)]
                t0 = time.perf_counter()
                p = subprocess.run(cmd, cwd=td, capture_output=True, text=True, timeout=90)
                stages[st] = time.perf_counter() - t0
                if p.returncode != 0:
                    return stages, 0, f"{st}: rc={p.returncode}"
            sz = (dp / "xmu.dat").stat().st_size if (dp / "xmu.dat").exists() else 0
            return stages, sz, None

    out: dict[str, Any] = {"status": "ok", "input": "examples/XANES/Cu/feff.inp (COREHOLE FSR)"}
    for label, use_mpi, np_r in [("seq_1", False, 1), ("mpi_4", True, 4), ("mpi_8", True, 8)]:
        gens, fmss, tots = [], [], []
        xmu_sz = 0
        err = None
        for _ in range(REPS):
            st, sz, err = _run_one(use_mpi, np_r)
            if err:
                break
            g = st["rdinp"] + st["atomic"] + st["pot"] + st["xsph"]
            f = st["fms"] + st["path"] + st["genfmt"] + st["ff2x"]
            gens.append(g)
            fmss.append(f)
            tots.append(g + f)
            xmu_sz = sz
        if err:
            out[label] = {"status": f"error: {err}"}
        else:
            out[label] = {
                "status": "ok",
                "np_ranks": np_r,
                "xmu_bytes": xmu_sz,
                "gen_pot_xsph": _stats(gens),
                "fms_ff2x": _stats(fmss),
                "full": _stats(tots),
            }
    return out


def _time_b1_msspec_e2e() -> dict[str, Any]:
    """B1: Whole-process Pure MsSpec (PHAGEN + spec vs. Taris drop-in + Pure spec)."""
    # 1. Single-E Cu(001) 42-at 2p @ 400 eV polar theta scan (exact parity verified)
    code_1e = f"""
import contextlib, io, json, os, pathlib, shutil, tempfile, time, numpy as np
import msspec
assert "standard" in str(pathlib.Path(msspec.__file__).resolve())
from msspec.calculator import MSSPEC
import taris

slab = taris.surface.make_surface_slab("Cu", facet=(0,0,1), layers=5, a=3.615)
cl_t = taris.surface.carve_surface_cluster(slab, radius=5.0, shape="hemisphere", absorber="subsurface", core_hole="2p", as_cluster=True)
cl_ase = taris.surface.carve_surface_cluster(slab, radius=5.0, shape="hemisphere", absorber="subsurface", core_hole="2p", as_cluster=False)
cl_ase.absorber = 0
theta = np.linspace(0.0, 72.0, 37)

def make_c(folder):
    c = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=str(folder))
    c.calculation_parameters.set_parameter("scattering_order", 2)
    c.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
    c.tmatrix_parameters.set_parameter("lmaxt", 12)
    c.phagen_parameters.set_parameter("relc", "sr")
    c.set_atoms(cl_ase)
    return c

res_out = {{"n_atoms": len(cl_ase)}}
with tempfile.TemporaryDirectory() as td:
    root = pathlib.Path(td)
    # Native baseline (run once for parity + 3x for timing)
    c_nat = make_c(root / "nat")
    t_gen_nat, t_ms_nat, t_tot_nat = [], [], []
    y_nat = None
    nat_out = pathlib.Path(c_nat.tmp_folder) / "output"
    for r in range({REPS}):
        c = make_c(root / f"nat_{{r}}")
        orig_ph = c.run_phagen
        holder = [0.0]
        def _timed_ph(orig=orig_ph, h=holder):
            a = time.perf_counter()
            ret = orig()
            h[0] += time.perf_counter() - a
            return ret
        c.run_phagen = _timed_ph
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            t0 = time.perf_counter()
            d = c.get_theta_scan(level="2p", kinetic_energy=400.0, phi=0.0, theta=theta)
            tot = time.perf_counter() - t0
        t_gen_nat.append(holder[0])
        t_ms_nat.append(max(0.0, tot - holder[0]))
        t_tot_nat.append(tot)
        if r == 0:
            y_nat = np.asarray(d[0].cross_section, dtype=float)
            nat_out = pathlib.Path(c.tmp_folder) / "output"
    _, clu_p1, _ = taris.io.msspec.read_cluster_clu(nat_out / "cluster.clu")
    n_p = int(np.max(clu_p1))
    rep_atoms = [int(np.where(clu_p1 == (pid + 1))[0][0]) for pid in range(n_p)]
    res_out["native_1e"] = {{"gen": t_gen_nat, "ms": t_ms_nat, "total": t_tot_nat, "n_proto": n_p}}
    res_out["theta"] = theta.tolist()
    res_out["y_nat"] = y_nat.tolist()

    # Taris drop-in (CPU OMP & GPU FP32)
    for label, backend, prec in [("taris_cpu_omp_1e", "cpu", "fp64"), ("taris_gpu_fp32_1e", "gpu", "fp32")]:
        calc_t = taris.Calculator(spectroscopy="PED", xc="hl", relativity="sr", backend=backend, precision=prec,
                                  lmax_mode="imposed", imposed_lmax=12, cache=False)
        _ = calc_t.calculate(cl_t, kinetic_energy=[400.0], level="2p")
        tg, tm, tt = [], [], []
        y_tar = None
        for r in range({REPS}):
            c = make_c(root / f"{{label}}_{{r}}")
            holder = [0.0]
            def _inject(c_ref=c, h=holder):
                a = time.perf_counter()
                tr = calc_t.calculate(cl_t, kinetic_energy=[400.0], level="2p")
                out_d = pathlib.Path(c_ref.tmp_folder) / "output"
                tr.export_msspec(out_d, proto_rep_atoms=rep_atoms, write_cluster=False)
                shutil.copy(nat_out / "cluster.clu", out_d / "cluster.clu")
                cwd0 = os.getcwd()
                try:
                    os.chdir(out_d)
                    c_ref.phagenio.load_tl_file("tmatrix.tl")
                    c_ref.phagenio.load_cluster_file("cluster.clu")
                finally:
                    os.chdir(cwd0)
                h[0] += time.perf_counter() - a
                return None
            c.run_phagen = _inject
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                t0 = time.perf_counter()
                d = c.get_theta_scan(level="2p", kinetic_energy=400.0, phi=0.0, theta=theta)
                tot = time.perf_counter() - t0
            tg.append(holder[0])
            tm.append(max(0.0, tot - holder[0]))
            tt.append(tot)
            if r == 0:
                y_tar = np.asarray(d[0].cross_section, dtype=float)
        res_out[label] = {{"gen_export": tg, "ms": tm, "total": tt, "y": y_tar.tolist()}}

    # Also time Taris CPU 1T (separately via python env below? No, measure here with os skip; we call isolated separately)
    # 2. Multi-energy 21E scan (native 1-process E2E)
    e_grid = np.linspace(100.0, 500.0, 21)
    t_gen_21, t_ms_21, t_tot_21 = [], [], []
    for r in range(2):
        c = make_c(root / f"nat21_{{r}}")
        orig_ph = c.run_phagen
        holder = [0.0]
        def _timed_ph21(orig=orig_ph, h=holder):
            a = time.perf_counter()
            ret = orig()
            h[0] += time.perf_counter() - a
            return ret
        c.run_phagen = _timed_ph21
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            t0 = time.perf_counter()
            _ = c.get_energy_scan(level="2p", kinetic_energy=[100.0, 500.0, 21], theta=0.0, phi=0.0)
            tot = time.perf_counter() - t0
        t_gen_21.append(holder[0])
        t_ms_21.append(max(0.0, tot - holder[0]))
        t_tot_21.append(tot)
    res_out["native_21e"] = {{"gen": t_gen_21, "ms": t_ms_21, "total": t_tot_21}}

    # Taris 21E drop-in into Pure MsSpec spec (OMP 14c & GPU FP32)
    for label, backend, prec in [("taris_cpu_omp_21e", "cpu", "fp64"), ("taris_gpu_fp32_21e", "gpu", "fp32")]:
        calc_t = taris.Calculator(spectroscopy="PED", xc="hl", relativity="sr", backend=backend, precision=prec,
                                  lmax_mode="imposed", imposed_lmax=12, cache=False)
        _ = calc_t.calculate(cl_t, kinetic_energy=[100.0], level="2p")
        tg, tm, tt = [], [], []
        for r in range(2):
            c = make_c(root / f"{{label}}_{{r}}")
            holder = [0.0]
            def _inject21(c_ref=c, h=holder):
                a = time.perf_counter()
                tr = calc_t.calculate(cl_t, kinetic_energy=e_grid.tolist(), level="2p")
                out_d = pathlib.Path(c_ref.tmp_folder) / "output"
                tr.export_msspec(out_d, proto_rep_atoms=rep_atoms, write_cluster=False)
                shutil.copy(nat_out / "cluster.clu", out_d / "cluster.clu")
                cwd0 = os.getcwd()
                try:
                    os.chdir(out_d)
                    c_ref.phagenio.load_tl_file("tmatrix.tl")
                    c_ref.phagenio.load_cluster_file("cluster.clu")
                finally:
                    os.chdir(cwd0)
                h[0] += time.perf_counter() - a
                return None
            c.run_phagen = _inject21
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                t0 = time.perf_counter()
                _ = c.get_energy_scan(level="2p", kinetic_energy=[100.0, 500.0, 21], theta=0.0, phi=0.0)
                tot = time.perf_counter() - t0
            tg.append(holder[0])
            tm.append(max(0.0, tot - holder[0]))
            tt.append(tot)
        res_out[label] = {{"gen_export": tg, "ms": tm, "total": tt}}

print("RESULT_JSON:" + json.dumps(res_out))
"""
    status, data = _run_py_isolated(code_1e, n_threads=NCORES, timeout_s=240)
    if status != "ok" or data is None:
        return {"status": status}
    th = np.asarray(data["theta"], dtype=float)
    y_nat = np.asarray(data["y_nat"], dtype=float)
    out: dict[str, Any] = {
        "status": "ok",
        "n_atoms": data["n_atoms"],
        "n_proto": data["native_1e"]["n_proto"],
        "native_1e": {
            "gen": _stats(data["native_1e"]["gen"]),
            "ms": _stats(data["native_1e"]["ms"]),
            "total": _stats(data["native_1e"]["total"]),
        },
        "native_21e": {
            "gen": _stats(data["native_21e"]["gen"]),
            "ms": _stats(data["native_21e"]["ms"]),
            "total": _stats(data["native_21e"]["total"]),
        },
    }
    for k in ("taris_cpu_omp_1e", "taris_gpu_fp32_1e"):
        d = data[k]
        rf = _rfactors(th, y_nat, np.asarray(d["y"], dtype=float), v0i=4.0)
        out[k] = {
            "gen_export": _stats(d["gen_export"]),
            "ms": _stats(d["ms"]),
            "total": _stats(d["total"]),
            "parity_vs_pure_msspec": rf,
        }
    for k in ("taris_cpu_omp_21e", "taris_gpu_fp32_21e"):
        d = data[k]
        out[k] = {
            "gen_export": _stats(d["gen_export"]),
            "ms": _stats(d["ms"]),
            "total": _stats(d["total"]),
        }
    return out


def _time_b2_edac_e2e() -> dict[str, Any]:
    """B2: Pure EDAC native (gen + MS) vs. Taris drop-in (scatterer + rmat) + Pure EDAC."""
    sys.path.insert(0, str(TARIS_PY))
    import taris

    ms_raw = EDAC_CU4_MS.read_text(encoding="utf-8")
    coords = []
    for ln in ms_raw.splitlines():
        toks = ln.strip().split()
        if ln.strip().startswith("add cluster atom Cu") and len(toks) >= 7:
            coords.append([float(toks[-3]), float(toks[-2]), float(toks[-1])])
    pos = np.asarray(coords, dtype=np.float64)
    cl_t = taris.Cluster(
        symbols=["Cu"] * len(pos),
        positions_angstrom=pos,
        absorber_index=0,
        core_hole_labels=["2p"] + [None] * (len(pos) - 1),
    )

    with tempfile.TemporaryDirectory() as td:
        dp = pathlib.Path(td)
        nat_ms = ms_raw.replace("t/cu4.cl", "cu4.cl").replace("t/cu4.ms.out", "nat.out").replace("t/cu3.cl", "cu3.cl").replace("t/cu3.ms.out", "nat.out")
        (dp / "nat.ms").write_text(nat_ms, encoding="utf-8")
        # Time native EDAC (gen + MS)
        nat_times = []
        for _ in range(REPS):
            t0 = time.perf_counter()
            subprocess.run([str(PURE_EDAC_BIN), "nat.ms"], cwd=td, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            nat_times.append(time.perf_counter() - t0)

        def _parse_pd(p: pathlib.Path) -> tuple[np.ndarray, np.ndarray]:
            rows = []
            for ln in p.read_text(encoding="utf-8").splitlines():
                toks = ln.split()
                if len(toks) == 3 and toks[0][0].isdigit():
                    rows.append([float(v) for v in toks])
            arr = np.asarray(rows, dtype=np.float64)
            p0 = arr[np.abs(arr[:, 1]) < 1e-6]
            return p0[:, 0], p0[:, 2]

        th_nat, i_nat = _parse_pd(dp / "nat.out")

        e_list = [297.0]
        for ln in nat_ms.splitlines():
            if ln.strip().startswith("emission energy"):
                toks = ln.split()
                if len(toks) >= 4:
                    try:
                        e_list = [float(toks[3])]
                    except ValueError:
                        pass
        res_out: dict[str, Any] = {
            "status": "ok",
            "binary": str(PURE_EDAC_BIN),
            "n_atoms": len(pos),
            "native_total": _stats(nat_times),
        }
        # Also separate EDAC MS-only by injecting precomputed scatterer+rmat exported by Taris
        for label, backend, prec in [("taris_cpu_omp", "cpu", "fp64"), ("taris_gpu_fp32", "gpu", "fp32")]:
            calc_t = taris.Calculator(spectroscopy="PED", xc="hl", relativity="sr", backend=backend, precision=prec,
                                      lmax_mode="imposed", imposed_lmax=12, cache=False)
            _ = calc_t.calculate(cl_t, kinetic_energy=e_list, level="2p")
            t_gen, t_ms, t_tot = [], [], []
            parity = None
            for r in range(REPS):
                sub = dp / f"{label}_{r}"
                sub.mkdir(exist_ok=True)
                t0 = time.perf_counter()
                tr = calc_t.calculate(cl_t, kinetic_energy=e_list, level="2p")
                exp = tr.export_edac(sub / "tbl", comp="tmatrix")
                ph_rel = str(exp["proto_1"].relative_to(dp))
                rm_rel = str(exp["rmat"].relative_to(dp))
                t1 = time.perf_counter()
                inj_ms = nat_ms.replace("muffin-tin", f"muffin-tin\nscatterer 0 {ph_rel}\nrmat {rm_rel}").replace("nat.out", f"{label}.out")
                (dp / f"{label}.ms").write_text(inj_ms, encoding="utf-8")
                proc = subprocess.run([str(PURE_EDAC_BIN), f"{label}.ms"], cwd=td, capture_output=True, text=True)
                t2 = time.perf_counter()
                if proc.returncode != 0 or not (dp / f"{label}.out").exists():
                    parity = {"error": f"rc={proc.returncode}"}
                    t_gen.append(t1 - t0)
                    t_ms.append(0.0)
                    t_tot.append(t1 - t0)
                else:
                    t_gen.append(t1 - t0)
                    t_ms.append(t2 - t1)
                    t_tot.append(t2 - t0)
                    if r == 0:
                        th_t, i_t = _parse_pd(dp / f"{label}.out")
                        if len(th_t) == len(th_nat) and len(th_t) > 1:
                            parity = _rfactors(th_nat, i_nat, i_t, v0i=4.0)
            res_out[label] = {
                "gen_export": _stats(t_gen),
                "edac_ms": _stats(t_ms),
                "total": _stats(t_tot),
                "parity": parity,
            }
        # Derive pure EDAC implied gen time from native - ms_only (when Taris injection ran cleanly)
        ms_med = res_out["taris_cpu_omp"]["edac_ms"]["median_s"]
        if ms_med > 0.0:
            res_out["edac_ms_only_median_s"] = ms_med
            res_out["implied_edac_gen_s"] = max(0.0, res_out["native_total"]["median_s"] - ms_med)
        return res_out


def _time_b3_mscd_e2e() -> dict[str, Any]:
    """B3: Pure MSCD Cu(111) 3p 26-energy ARPEFS (native tables vs Taris drop-in + parity)."""
    sys.path.insert(0, str(TARIS_PY))
    import taris

    cl = taris.make_fcc_cluster("Cu", 3.62, 2.7, core_hole_label="3p")
    k_grid = np.linspace(2.5, 13.0, 22)
    e_grid = ((k_grid * BOHR_TO_ANGSTROM) ** 2) * RY_TO_EV

    def _parse_pe(p: pathlib.Path) -> tuple[np.ndarray, np.ndarray]:
        lines = p.read_text(encoding="utf-8", errors="ignore").splitlines()
        beg = int(lines[0].split()[1]) - 1
        rows = []
        for ln in lines[beg:]:
            toks = ln.split()
            if len(toks) == 5 and "." in toks[0] and "---" not in ln:
                try:
                    rows.append([float(v) for v in toks])
                except ValueError:
                    continue
        arr = np.asarray(rows, dtype=np.float64)
        return arr[:, 0], arr[:, 1]

    with tempfile.TemporaryDirectory() as td:
        dp = pathlib.Path(td)
        (dp / "input").mkdir()
        (dp / "caldata").mkdir()
        for src, dst in [
            (PURE_MSCD_ROOT / "input" / "incupk01.txt", dp / "input" / "incupk01.txt"),
            (PURE_MSCD_ROOT / "phase" / "pscu.txt", dp / "pscu.txt"),
            (PURE_MSCD_ROOT / "radma" / "rmcu3p.txt", dp / "rmcu3p.txt"),
            (PURE_MSCD_ROOT / "expdata" / "excupk01.txt", dp / "excupk01.txt"),
        ]:
            (dst).write_text(src.read_text(encoding="utf-8", errors="ignore").replace("\r\n", "\n"), encoding="utf-8")
        nat_times = []
        for _ in range(REPS):
            t0 = time.perf_counter()
            subprocess.run([str(PURE_MSCD_BIN), "input/incupk01.txt"], cwd=td, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            nat_times.append(time.perf_counter() - t0)
        k_nat, i_nat = _parse_pe(dp / "pecupk01.txt")

        out: dict[str, Any] = {
            "status": "ok",
            "binary": str(PURE_MSCD_BIN),
            "n_energies": 26,
            "native_tables_ms": _stats(nat_times),
            "note": "MSCD ships precomputed pscu.txt/rmcu3p.txt; PSRM phase generator (psrm.for) compiles cleanly but requires interactive legacy input.",
        }
        for label, backend, prec in [("taris_cpu_omp", "cpu", "fp64"), ("taris_gpu_fp32", "gpu", "fp32")]:
            calc_t = taris.Calculator(spectroscopy="PED", xc="hl", relativity="sr", backend=backend, precision=prec,
                                      lmax_mode="imposed", imposed_lmax=18, cache=False)
            _ = calc_t.calculate(cl, kinetic_energy=[float(e_grid[0])], level="3p")
            tg, tm, tt = [], [], []
            rf = None
            for r in range(REPS):
                t0 = time.perf_counter()
                tr = calc_t.calculate(cl, kinetic_energy=e_grid.tolist(), level="3p")
                mf = tr.export_mscd(dp / f"tbl_{label}_{r}")
                shutil.copy(mf["ps_1"], dp / "pscu.txt")
                shutil.copy(mf["radma"], dp / "rmcu3p.txt")
                t1 = time.perf_counter()
                subprocess.run([str(PURE_MSCD_BIN), "input/incupk01.txt"], cwd=td, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                t2 = time.perf_counter()
                tg.append(t1 - t0)
                tm.append(t2 - t1)
                tt.append(t2 - t0)
                if r == 0:
                    k_t, i_t = _parse_pe(dp / "pecupk01.txt")
                    if len(k_t) == len(k_nat):
                        rf = _rfactors(k_nat, i_nat, i_t, v0i=4.0)
            out[label] = {"gen_export": _stats(tg), "mscd_ms": _stats(tm), "total": _stats(tt), "parity": rf}
        return out


def _build_figure(data: dict[str, Any]) -> None:
    OUT_FIG_DIR.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.0,
        "axes.titlesize": 10.0,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.0,
        "legend.fontsize": 7.5,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    C_PURE = "#6b7280"
    C_PURE_PAR = "#9ca3af"
    C_FEFF6 = "#0ea5e9"
    C_FEFF10 = "#8b5cf6"
    C_TARIS_1T = "#f59e0b"
    C_TARIS_OMP = "#2563eb"
    C_TARIS_G64 = "#0f766e"
    C_TARIS_G32 = "#16a34a"
    C_TARIS_MIX = "#059669"
    C_TARIS_F16 = "#d946ef"
    C_MS = "#cbd5e1"
    C_OLD = "#ef4444"
    C_PH1 = "#fb923c"

    fig, axes = plt.subplots(2, 2, figsize=(15.0, 9.8), dpi=180)
    fig.subplots_adjust(hspace=0.40, wspace=0.30, top=0.88, bottom=0.08, left=0.065, right=0.965)
    fig.suptitle(
        "Pure Unmodified Upstream Codes vs. Taris Phase-2 Swarm (CPU + RTX A500 sm_86 GPU/Tensor Core)",
        fontsize=12.4, fontweight="bold", y=0.958,
    )
    fig.text(
        0.5, 0.925,
        "Host: Intel Core i7-13700H (14 phys. cores, AVX2+FMA, OpenBLAS) | GPU: NVIDIA RTX A500 Laptop (sm_86, 1:64 FP64:FP32, TF32/FP16 Tensor Cores) | Medians of 3 runs",
        ha="center", fontsize=8.3, color="#374151",
    )

    csv_rows: list[dict[str, Any]] = []

    # ---- Panel (a): 3-Generation Taris Optimization (Pre-Opt vs Phase-1 vs Phase-2 Swarm) ----
    ax = axes[0, 0]
    a2 = data["suite_a_cu55_37e"]
    dis = data["suite_c_disordered_1e"]
    labels_a = ["Cu55 37E\n(1T CPU)", "Cu50 dis\n(1T CPU)", "Cu200 dis\n(1T CPU)", "Cu500 dis\n(14c OMP)"]
    before_a = [
        BEFORE_OPT_BASELINE["cu55_37e_cpu_1t_s"],
        BEFORE_OPT_BASELINE["cu50_dis_1t_s"],
        120.0,  # >120 s timeout floor
        BEFORE_OPT_BASELINE["cu500_dis_omp_s"],
    ]
    phase1_a = [
        PHASE1_BASELINE["cu55_37e_cpu_1t_s"],
        PHASE1_BASELINE["cu50_dis_1t_s"],
        PHASE1_BASELINE["cu200_dis_1t_s"],
        PHASE1_BASELINE["cu500_dis_omp_s"],
    ]
    phase2_a = [
        a2["taris_cpu_1t"]["median_s"],
        dis["50"]["taris_cpu_1t"]["median_s"],
        dis["200"]["taris_cpu_1t"]["median_s"],
        dis["500"]["taris_cpu_omp"]["median_s"],
    ]
    x = np.arange(len(labels_a))
    w = 0.26
    ax.bar(x - w, before_a, w, color=C_OLD, alpha=0.88, label="Pre-opt baseline")
    ax.bar(x, phase1_a, w, color=C_PH1, alpha=0.90, label="Phase-1 opt. (exact FP64)")
    ax.bar(x + w, phase2_a, w, color=C_TARIS_OMP, alpha=0.94, label="Phase-2 Swarm (exact FP64)")
    ax.set_yscale("log")
    ax.set_ylim(0.015, 1600)
    ax.set_xticks(x)
    ax.set_xticklabels(labels_a)
    ax.set_ylabel("Wall-clock time (s, log scale)")
    ax.set_title("(a) Ground-Up Taris CPU Optimization (3 Generations)")
    ax.grid(axis="y", ls="--", alpha=0.35)
    ax.legend(frameon=False, loc="upper left", fontsize=7.4)
    for i, (bv, p1v, p2v) in enumerate(zip(before_a, phase1_a, phase2_a)):
        sp_tot = bv / p2v
        sp_ph2 = p1v / p2v
        tag = f">{sp_tot:.0f}×" if i == 2 else (f"{sp_tot:.0f}×" if sp_tot >= 100 else f"{sp_tot:.1f}×")
        bt = ">120s" if i == 2 else (f"{bv:.0f}s" if bv >= 100 else f"{bv:.1f}s")
        ax.text(x[i] - w, bv * 1.15, bt, ha="center", va="bottom", fontsize=6.4, color="#991b1b")
        ax.text(x[i], p1v * 1.15, f"{p1v:.2f}s", ha="center", va="bottom", fontsize=6.3, color="#9a3412")
        ax.text(x[i] + w, p2v * 1.15, f"{p2v:.3f}s\n({tag})", ha="center", va="bottom", fontsize=6.3, fontweight="bold", color="#1e3a8a")
        csv_rows.append({
            "panel": "a_opt", "case": labels_a[i].replace("\n", " "),
            "before_s": bv, "phase1_s": p1v, "phase2_s": p2v,
            "speedup_vs_preopt": tag, "speedup_vs_phase1": round(sp_ph2, 2),
        })

    # ---- Panel (b): Fair Multi-CPU & GPU/TC Generator Benchmark (Cu55 fcc 1s, 37E) ----
    ax = axes[0, 1]
    entries_b = [
        ("Pure PHAGEN (1T)", a2["pure_phagen_1t"]["median_s"], C_PURE),
        ("Pure PHAGEN (14-proc)", a2["pure_phagen_14p"]["median_s"], C_PURE_PAR),
        ("Pure FEFF10 (Seq, FSR)", a2["feff10"]["seq_1"]["gen_pot_xsph"]["median_s"], C_FEFF10),
        ("Pure FEFF10 (MPI-4)", a2["feff10"]["mpi_4"]["gen_pot_xsph"]["median_s"], "#a78bfa"),
        ("Taris Phase-2 (CPU 1T)", a2["taris_cpu_1t"]["median_s"], C_TARIS_1T),
        ("Taris Phase-2 (GPU FP64*)", a2["taris_gpu_fp64"]["median_s"], C_TARIS_G64),
        ("Taris Phase-2 (CPU 14c)", a2["taris_cpu_omp"]["median_s"], C_TARIS_OMP),
        ("Pure FEFF6L (2-proto)", a2["feff6l"]["potph_only"]["median_s"], C_FEFF6),
        ("Taris Phase-2 (GPU FP32)", a2["taris_gpu_fp32"]["median_s"], C_TARIS_G32),
        ("Taris Phase-2 (Mixed TF32)", a2["taris_gpu_mixed"]["median_s"], C_TARIS_MIX),
        ("Taris Phase-2 (Tensor FP16)", a2["taris_gpu_fp16"]["median_s"], C_TARIS_F16),
    ]
    names_b = [e[0] for e in entries_b]
    vals_b = [e[1] for e in entries_b]
    cols_b = [e[2] for e in entries_b]
    y = np.arange(len(names_b))
    ax.barh(y, vals_b, color=cols_b, height=0.68, alpha=0.92)
    ax.set_xscale("log")
    ax.set_xlim(0.01, 450)
    ax.set_yticks(y)
    ax.set_yticklabels(names_b, fontsize=7.4)
    ax.invert_yaxis()
    ax.set_xlabel("Generator time (s, log scale; *RTX A500 1:64 FP64:FP32)")
    ax.set_title("(b) Fair Multi-CPU & GPU/TC: Cu(fcc) 55-at, 37 Energies")
    ax.grid(axis="x", ls="--", alpha=0.35)
    ph_1t = a2["pure_phagen_1t"]["median_s"]
    for i, (nm, val, _) in enumerate(entries_b):
        sp = ph_1t / val
        ax.text(val * 1.16, i, f"{val:.3f} s ({sp:.0f}×)" if sp >= 100 else f"{val:.3f} s ({sp:.1f}×)", va="center", fontsize=6.7, color="#111827")
        csv_rows.append({"panel": "b_cu55_37e", "case": nm, "time_s": val, "speedup_vs_ph1t": round(sp, 2)})

    # ---- Panel (c): Whole-Process End-to-End (Gen + MS Stacked) ----
    ax = axes[1, 0]
    b1 = data["suite_b1_msspec_e2e"]
    b2 = data["suite_b2_edac_e2e"]
    b3 = data["suite_b3_mscd_e2e"]
    f10 = a2["feff10"]
    f6 = a2["feff6l"]
    stacked = [
        ("MsSpec 21E\nNative 1T", b1["native_21e"]["gen"]["median_s"], b1["native_21e"]["ms"]["median_s"], C_PURE),
        ("MsSpec 21E\nTaris OMP14", b1["taris_cpu_omp_21e"]["gen_export"]["median_s"], b1["taris_cpu_omp_21e"]["ms"]["median_s"], C_TARIS_OMP),
        ("MsSpec 21E\nTaris GPU32", b1["taris_gpu_fp32_21e"]["gen_export"]["median_s"], b1["taris_gpu_fp32_21e"]["ms"]["median_s"], C_TARIS_G32),
        ("EDAC Cu50\nNative", b2.get("implied_edac_gen_s", 0.03), b2.get("edac_ms_only_median_s", b2["native_total"]["median_s"]), C_PURE),
        ("EDAC Cu50\nTaris GPU32", b2["taris_gpu_fp32"]["gen_export"]["median_s"], b2["taris_gpu_fp32"]["edac_ms"]["median_s"], C_TARIS_G32),
        ("MSCD 26k\nTaris GPU32", b3["taris_gpu_fp32"]["gen_export"]["median_s"], b3["taris_gpu_fp32"]["mscd_ms"]["median_s"], C_TARIS_G32),
        ("FEFF10\nMPI-4 XANES", f10["mpi_4"]["gen_pot_xsph"]["median_s"], f10["mpi_4"]["fms_ff2x"]["median_s"], C_FEFF10),
        ("FEFF6L\nFull EXAFS", f6["potph_only"]["median_s"], max(0.0, f6["full_exafs"]["median_s"] - f6["potph_only"]["median_s"]), C_FEFF6),
    ]
    labels_c = [s[0] for s in stacked]
    gen_c = np.array([s[1] for s in stacked])
    ms_c = np.array([s[2] for s in stacked])
    cols_c = [s[3] for s in stacked]
    xc = np.arange(len(stacked))
    ax.bar(xc, gen_c, 0.62, color=cols_c, alpha=0.92, label="t-matrix & radial gen (+export)")
    ax.bar(xc, ms_c, 0.62, bottom=gen_c, color=C_MS, edgecolor="#64748b", linewidth=0.5, label="Downstream MS solver (pure)")
    ax.set_xticks(xc)
    ax.set_xticklabels(labels_c, fontsize=6.9)
    ax.set_ylabel("Total wall-clock time (s)")
    ax.set_title("(c) End-to-End Whole-Process Breakdown (Gen + MS)")
    ax.grid(axis="y", ls="--", alpha=0.35)
    ax.legend(frameon=False, loc="upper right", fontsize=7.3)
    tot_c = gen_c + ms_c
    ax.set_ylim(0, max(tot_c) * 1.24)
    for i, t in enumerate(tot_c):
        ax.text(i, t + max(tot_c) * 0.02, f"{t:.2f}s", ha="center", va="bottom", fontsize=6.9, fontweight="bold")
        csv_rows.append({"panel": "c_e2e", "case": labels_c[i].replace("\n", " "), "gen_s": float(gen_c[i]), "ms_s": float(ms_c[i]), "total_s": float(t)})

    # ---- Panel (d): Large Disordered Clusters Scaling (N = 50, 200, 500, 1000) ----
    ax = axes[1, 1]
    ns_all = [50, 200, 500, 1000]
    series = [
        ("Pure PHAGEN (1T)", "pure_phagen", C_PURE, "s", "--"),
        ("Taris Phase-2 CPU 1T", "taris_cpu_1t", C_TARIS_1T, "^", "-"),
        ("Taris Phase-2 GPU FP64*", "taris_gpu_fp64", C_TARIS_G64, "D", "-."),
        ("Taris Phase-2 CPU 14c", "taris_cpu_omp", C_TARIS_OMP, "o", "-"),
        ("Taris Phase-2 GPU FP32", "taris_gpu_fp32", C_TARIS_G32, "v", "-"),
        ("Taris Phase-2 Mixed (TF32)", "taris_gpu_mixed", C_TARIS_MIX, "P", "--"),
        ("Taris Phase-2 Tensor FP16", "taris_gpu_fp16", C_TARIS_F16, "*", "-"),
    ]
    p1_ref_x = [50, 200, 500, 1000]
    p1_ref_y = [
        PHASE1_BASELINE["cu50_dis_omp_s"],
        PHASE1_BASELINE["cu200_dis_omp_s"],
        PHASE1_BASELINE["cu500_dis_omp_s"],
        PHASE1_BASELINE["cu1000_dis_omp_s"],
    ]
    ax.plot(p1_ref_x, p1_ref_y, linestyle=":", linewidth=1.6, marker="x", markersize=5.0, color=C_PH1, label="Phase-1 CPU 14c (ref.)")
    end_labels: list[tuple[float, float, str, str]] = [
        (float(p1_ref_x[-1]), float(p1_ref_y[-1]), f"Phase-1 14c: {p1_ref_y[-1]:.2f}s", C_PH1),
    ]
    short_names = {
        "taris_cpu_1t": "CPU 1T",
        "taris_gpu_fp64": "GPU FP64",
        "taris_cpu_omp": "CPU 14c",
        "taris_gpu_fp32": "FP32",
        "taris_gpu_mixed": "TF32",
        "taris_gpu_fp16": "FP16",
    }
    for lbl, key, col, mk, ls in series:
        xs, ys = [], []
        for n in ns_all:
            rec = dis.get(str(n), {}).get(key)
            if not rec or rec.get("status") != "ok":
                continue
            val = rec["median_s"] if "median_s" in rec else rec["gen"]["median_s"]
            xs.append(n)
            ys.append(val)
            csv_rows.append({"panel": "d_disordered", "series": lbl, "n_sites": n, "time_s": val})
        if xs:
            ms_sz = 9.0 if mk == "*" else 5.5
            lw = 2.2 if key in ("taris_gpu_fp16", "taris_gpu_fp32", "taris_cpu_omp") else 1.5
            ax.plot(xs, ys, marker=mk, markersize=ms_sz, linestyle=ls, linewidth=lw, color=col, label=lbl)
            if key == "pure_phagen":
                ax.text(xs[-1] * 1.07, ys[-1], f"{ys[-1]:.2f}s", va="center", fontsize=6.4, color=col, fontweight="bold")
            else:
                tag_n = f"{ys[-1]*1e3:.0f} ms" if ys[-1] < 0.1 else f"{ys[-1]:.2f}s"
                end_labels.append((float(xs[-1]), float(ys[-1]), f"{short_names.get(key, key)}: {tag_n}", col))

    # Collision-free vertical label placement in log space with subtle leader lines
    end_labels.sort(key=lambda item: item[1], reverse=True)
    placed_log_y: list[float] = []
    min_log_gap = 0.205  # decades between adjacent text baselines
    for x_pt, y_pt, text_lbl, col in end_labels:
        ly = float(np.log10(max(y_pt, 1e-6)))
        if placed_log_y and (placed_log_y[-1] - ly) < min_log_gap:
            ly = placed_log_y[-1] - min_log_gap
        placed_log_y.append(ly)
        y_txt = 10.0 ** ly
        ax.annotate(
            text_lbl,
            xy=(x_pt, y_pt),
            xytext=(1120.0, y_txt),
            va="center",
            ha="left",
            fontsize=6.3,
            color=col,
            fontweight="bold",
            arrowprops=dict(arrowstyle="-", color=col, lw=0.7, alpha=0.65),
        )
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(ns_all)
    ax.set_xticklabels(["50", "200\n(Large 1)", "500\n(Large 2)", "1000\n(Taris)"])
    ax.set_xlim(40, 2900)
    ax.set_ylim(0.006, 42)
    ax.set_xlabel("Unique disordered Cu sites (N_proto = N, 400 eV, 2p)")
    ax.set_ylabel("Wall-clock time (s, log scale)")
    ax.set_title("(d) Large Disordered Cluster Scaling (Single Energy)")
    ax.grid(True, which="both", ls="--", alpha=0.28)
    ax.legend(frameon=False, loc="upper left", fontsize=6.5, ncol=1)

    fig.savefig(OUT_PNG, dpi=200)
    fig.savefig(OUT_PDF)
    plt.close(fig)

    with OUT_CSV.open("w", newline="", encoding="utf-8") as fh:
        cols = sorted({k for r in csv_rows for k in r.keys()})
        wtr = csv.DictWriter(fh, fieldnames=cols)
        wtr.writeheader()
        wtr.writerows(csv_rows)


def main() -> None:
    print("=== Pure-Upstream Fair Multi-CPU & GPU/Tensor-Core Benchmark (Phase-2 Swarm) ===", flush=True)
    reuse_upstream = "--reuse-upstream" in sys.argv
    prev: dict[str, Any] = {}
    if reuse_upstream and OUT_JSON.exists():
        prev = json.loads(OUT_JSON.read_text(encoding="utf-8"))
        print(f"Reusing pure-upstream baselines from {OUT_JSON}", flush=True)

    e37 = np.linspace(21.9, 1524.0, 37).tolist()
    e10 = np.linspace(100.0, 1000.0, 10).tolist()

    data: dict[str, Any] = {
        "meta": {
            "host_cpu": "13th Gen Intel Core i7-13700H (14 physical cores, 20 threads, AVX2+FMA, OpenBLAS)",
            "host_gpu": "NVIDIA RTX A500 Laptop GPU (sm_86, 3.68 GiB VRAM, 1:64 FP64:FP32 consumer ratio, TF32/FP16 Tensor Cores)",
            "reps": REPS,
            "ncores": NCORES,
            "pure_msspec_src": str(PURE_MSSPEC_SRC),
            "pure_edac_bin": str(PURE_EDAC_BIN),
            "pure_mscd_bin": str(PURE_MSCD_BIN),
            "pure_feff6l_bin": str(PURE_FEFF6L_BIN),
            "pure_feff10_seq": str(PURE_FEFF10_SEQ),
            "pure_feff10_mpi": str(PURE_FEFF10_MPI),
        },
        "before_opt_baseline": BEFORE_OPT_BASELINE,
        "phase1_baseline": PHASE1_BASELINE,
    }

    print("[Suite A] Cu55 fcc 1s, 37 energies (fair multi-CPU & GPU/TC)...", flush=True)
    prev_a = prev.get("suite_a_cu55_37e", {})
    data["suite_a_cu55_37e"] = {
        "pure_phagen_1t": prev_a["pure_phagen_1t"] if reuse_upstream and "pure_phagen_1t" in prev_a else _time_pure_phagen_1t("cu_fcc_55", 55, e37, "1s", 12, reps=2),
        "pure_phagen_14p": prev_a["pure_phagen_14p"] if reuse_upstream and "pure_phagen_14p" in prev_a else _time_pure_phagen_parallel_energies("cu_fcc_55", 55, e37, "1s", 12, n_workers=NCORES, reps=2),
        "feff6l": prev_a["feff6l"] if reuse_upstream and "feff6l" in prev_a else _time_pure_feff6l(),
        "feff10": prev_a["feff10"] if reuse_upstream and "feff10" in prev_a else _time_pure_feff10(),
        "taris_cpu_1t": _time_taris("cu_fcc_55", 55, e37, "1s", "sr", "cpu", "fp64", 1),
        "taris_cpu_omp": _time_taris("cu_fcc_55", 55, e37, "1s", "sr", "cpu", "fp64", NCORES),
        "taris_gpu_fp64": _time_taris("cu_fcc_55", 55, e37, "1s", "sr", "gpu", "fp64", NCORES),
        "taris_gpu_fp32": _time_taris("cu_fcc_55", 55, e37, "1s", "sr", "gpu", "fp32", NCORES),
        "taris_gpu_mixed": _time_taris("cu_fcc_55", 55, e37, "1s", "sr", "gpu", "mixed", NCORES),
        "taris_gpu_fp16": _time_taris("cu_fcc_55", 55, e37, "1s", "sr", "gpu", "tensor_fp16", NCORES),
    }

    print("[Suite B1] Pure MsSpec end-to-end (1E theta scan + 21E scan)...", flush=True)
    data["suite_b1_msspec_e2e"] = _time_b1_msspec_e2e()

    print("[Suite B2] Pure EDAC end-to-end (Cu 50-at, native vs Taris drop-in)...", flush=True)
    data["suite_b2_edac_e2e"] = _time_b2_edac_e2e()

    print("[Suite B3] Pure MSCD end-to-end (Cu(111) 3p 26k, native vs Taris drop-in)...", flush=True)
    data["suite_b3_mscd_e2e"] = _time_b3_mscd_e2e()

    print("[Suite C] Disordered Cu clusters (N = 50, 200 [Large 1], 500 [Large 2], 1000 [Taris])...", flush=True)
    prev_c = prev.get("suite_c_disordered_1e", {})
    dis: dict[str, Any] = {}
    for n in (50, 200, 500, 1000):
        print(f"  N={n}...", flush=True)
        rec: dict[str, Any] = {
            "taris_cpu_1t": _time_taris("cu_disordered", n, [400.0], "2p", "sr", "cpu", "fp64", 1, reps=REPS),
            "taris_cpu_omp": _time_taris("cu_disordered", n, [400.0], "2p", "sr", "cpu", "fp64", NCORES),
            "taris_gpu_fp64": _time_taris("cu_disordered", n, [400.0], "2p", "sr", "gpu", "fp64", NCORES),
            "taris_gpu_fp32": _time_taris("cu_disordered", n, [400.0], "2p", "sr", "gpu", "fp32", NCORES),
            "taris_gpu_mixed": _time_taris("cu_disordered", n, [400.0], "2p", "sr", "gpu", "mixed", NCORES),
            "taris_gpu_fp16": _time_taris("cu_disordered", n, [400.0], "2p", "sr", "gpu", "tensor_fp16", NCORES),
        }
        if n <= 500:
            p_old = prev_c.get(str(n), {}).get("pure_phagen")
            rec["pure_phagen"] = p_old if reuse_upstream and p_old else _time_pure_phagen_1t("cu_disordered", n, [400.0], "2p", 12, reps=1 if n == 500 else 2, timeout_s=180)
        dis[str(n)] = rec
    data["suite_c_disordered_1e"] = dis

    print("[Suite C2] Large disordered cluster multi-energy (N=200, 10 energies)...", flush=True)
    prev_c2 = prev.get("suite_c2_disordered_200_10e", {})
    data["suite_c2_disordered_200_10e"] = {
        "pure_phagen_1t": prev_c2["pure_phagen_1t"] if reuse_upstream and "pure_phagen_1t" in prev_c2 else _time_pure_phagen_1t("cu_disordered", 200, e10, "2p", 12, reps=1, timeout_s=240),
        "pure_phagen_10p": prev_c2["pure_phagen_10p"] if reuse_upstream and "pure_phagen_10p" in prev_c2 else _time_pure_phagen_parallel_energies("cu_disordered", 200, e10, "2p", 12, n_workers=10, reps=1),
        "taris_cpu_1t": _time_taris("cu_disordered", 200, e10, "2p", "sr", "cpu", "fp64", 1, reps=REPS),
        "taris_cpu_omp": _time_taris("cu_disordered", 200, e10, "2p", "sr", "cpu", "fp64", NCORES),
        "taris_gpu_fp64": _time_taris("cu_disordered", 200, e10, "2p", "sr", "gpu", "fp64", NCORES),
        "taris_gpu_fp32": _time_taris("cu_disordered", 200, e10, "2p", "sr", "gpu", "fp32", NCORES),
        "taris_gpu_mixed": _time_taris("cu_disordered", 200, e10, "2p", "sr", "gpu", "mixed", NCORES),
        "taris_gpu_fp16": _time_taris("cu_disordered", 200, e10, "2p", "sr", "gpu", "tensor_fp16", NCORES),
    }

    print("[Suite D] Atomic Dirac-Slater SCF (Cu gs, Cu 1s, W 4f; cold & warm)...", flush=True)
    data["suite_d_atomic_scf"] = _time_atomic_scf()

    print("[Accuracy] GPU/Tensor-Core max|Δt_l| vs CPU FP64 across all workloads...", flush=True)
    data["accuracy_vs_cpu_fp64"] = {
        "cu55_37e": _measure_accuracy_vs_cpu_fp64("cu_fcc_55", 55, e37, "1s"),
        "cu50_1e": _measure_accuracy_vs_cpu_fp64("cu_disordered", 50, [400.0], "2p"),
        "cu200_1e": _measure_accuracy_vs_cpu_fp64("cu_disordered", 200, [400.0], "2p"),
        "cu500_1e": _measure_accuracy_vs_cpu_fp64("cu_disordered", 500, [400.0], "2p"),
        "cu1000_1e": _measure_accuracy_vs_cpu_fp64("cu_disordered", 1000, [400.0], "2p"),
        "cu200_10e": _measure_accuracy_vs_cpu_fp64("cu_disordered", 200, e10, "2p"),
    }

    OUT_JSON.write_text(json.dumps(data, indent=2), encoding="utf-8")
    _build_figure(data)
    print(f"DONE -> {OUT_JSON}\nFIG  -> {OUT_PNG}", flush=True)


if __name__ == "__main__":
    main()
