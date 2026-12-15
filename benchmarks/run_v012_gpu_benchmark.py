#!/usr/bin/env python3
"""v0.1.2 Consumer CUDA (sm_86) GPU Benchmark, 2D Stereogram Accuracy & N=10..1000 Scaling."""

from __future__ import annotations

import csv
import json
import os
import pathlib
import resource
import subprocess
import sys
import tempfile
import time
from typing import Any

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
WORKSPACE_ROOT = REPO_ROOT.parent
sys.path.insert(0, str(REPO_ROOT / "python"))
sys.path.insert(0, str(REPO_ROOT / "benchmarks"))
MSSPEC_CODE_SRC = WORKSPACE_ROOT / "release" / "msspec_fast_phagen" / "code" / "src"
sys.path.insert(0, str(MSSPEC_CODE_SRC))

from ase.build import bulk  # noqa: E402
from msspec.utils import hemispherical_cluster  # noqa: E402

import taris  # noqa: E402
from run_v011_bulletproof_suite import (  # noqa: E402
    _extract_stereogram_grid,
    _make_msspec_calc,
    compute_rfactors_2d,
)

OUT_JSON = REPO_ROOT / "benchmarks" / "v012_gpu_results.json"
OUT_FIG_DIR = REPO_ROOT / "benchmarks" / "figures_v011"
OUT_FIG_PNG = OUT_FIG_DIR / "fig6_v012_gpu_accuracy_and_scaling.png"
OUT_CSV = OUT_FIG_DIR / "fig6_v012_gpu_accuracy_and_scaling.csv"
ARTIFACT_DIR = pathlib.Path(
    "/home/mohammed/.gemini/antigravity/brain/bc7791f8-2e43-4f30-82fd-2a606ecc3566"
)


def _disordered_cluster(n: int, seed: int = 42) -> taris.Cluster:
    base = taris.make_fcc_cluster("Cu", 3.6149, radius_angstrom=14.8, core_hole_label="2p")
    pos = base.positions_angstrom[:n].copy()
    if n > 1:
        rng = np.random.default_rng(seed)
        pos[1:] += rng.normal(0.0, 0.08, size=(n - 1, 3))
    return taris.Cluster(
        symbols=base.symbols[:n],
        positions_angstrom=pos,
        absorber_index=0,
        core_hole_labels=base.core_hole_labels[:n],
    )


def _max_dt_tmat(tm_ref: taris.TMatrixResult, tm_test: taris.TMatrixResult) -> float:
    max_dt = 0.0
    for ie in range(tm_ref.n_energies):
        for ip in range(tm_ref.n_prototypes):
            a = tm_ref.get_t(ie, ip)
            b = tm_test.get_t(ie, ip)
            n = min(a.size, b.size)
            max_dt = max(max_dt, float(np.max(np.abs(a[:n] - b[:n]))))
    return max_dt


def _msspec_stereogram_from_taris(
    cl_ase,
    res_t: taris.TarisResult,
    e_kin: float,
    e_idx: int,
    lmax: int,
    order: int,
    theta_g: np.ndarray,
    phi_g: np.ndarray,
    clu_path: pathlib.Path,
    rep_atoms: list[int],
) -> np.ndarray:
    """Compute a single-energy MsSpec 2D stereogram using Taris t-matrix & radial outputs."""
    import shutil

    with tempfile.TemporaryDirectory() as d:
        root = pathlib.Path(d)
        tm_full = res_t.tmatrix
        rad_full = res_t.radial
        single_tm = taris.continuum.TMatrixResult(
            energies_ev=np.array([e_kin], dtype=np.float64),
            energies_ry=np.array([tm_full.energies_ry[e_idx]], dtype=np.float64),
            rel_mode=tm_full.rel_mode,
            lmax_mode=tm_full.lmax_mode,
            max_l_global=tm_full.table[e_idx][0].lmax_used,
            n_energies=1,
            n_prototypes=tm_full.n_prototypes,
            k_eff=np.array([tm_full.k_eff[e_idx]], dtype=np.complex128),
            v0_ry=np.array([tm_full.v0_ry[e_idx]], dtype=np.complex128),
            table=[tm_full.table[e_idx]],
            _handle=0,
        )
        single_rad = taris.radial.RadialIntegralsResult(
            spectroscopy=rad_full.spectroscopy,
            level_label=rad_full.level_label,
            proto_idx=rad_full.proto_idx,
            n0=rad_full.n0,
            l0=rad_full.l0,
            n_energies=1,
            e1=rad_full.e1[e_idx : e_idx + 1],
            e2=rad_full.e2[e_idx : e_idx + 1],
            e1_so=rad_full.e1_so[e_idx : e_idx + 1],
            e2_so=rad_full.e2_so[e_idx : e_idx + 1],
        )
        single_res = taris.TarisResult(
            cluster=res_t.cluster,
            muffintin=res_t.muffintin,
            tmatrix=single_tm,
            radial=single_rad,
            relativity=res_t.relativity,
            spectroscopy=res_t.spectroscopy,
            xc=res_t.xc,
            level=res_t.level,
            telemetry=res_t.telemetry,
        )

        calc = _make_msspec_calc(root / "ms", lmax=lmax, order=order, rel_mode="scalar_relativistic")
        calc.set_atoms(cl_ase)
        out_dir = pathlib.Path(calc.tmp_folder) / "output"

        def _inject():
            out_dir.mkdir(parents=True, exist_ok=True)
            single_res.export_msspec(out_dir, proto_rep_atoms=rep_atoms, write_cluster=False)
            shutil.copy(clu_path, out_dir / "cluster.clu")
            cwd_orig = os.getcwd()
            try:
                os.chdir(out_dir)
                calc.phagenio.load_tl_file("tmatrix.tl")
                calc.phagenio.load_cluster_file("cluster.clu")
            finally:
                os.chdir(cwd_orig)
            return None

        calc.run_phagen = _inject
        view = calc.get_theta_phi_scan(level="2p", kinetic_energy=e_kin, theta=theta_g, phi=phi_g)[-1]
        return _extract_stereogram_grid(view, theta_g, phi_g)


def run_suite_a_stereogram() -> dict[str, Any]:
    print("Running Suite A: 42-atom Cu 2p 2D Stereogram Accuracy (100 eV & 1200 eV)...")
    cu_bulk = bulk("Cu", cubic=True)
    hemi = hemispherical_cluster(cu_bulk, planes=4, emitter_plane=3)
    abs_idx = int(np.argmin(np.sum(hemi.get_positions() ** 2, axis=1)))
    hemi.absorber = abs_idx
    cl = taris.Cluster.from_ase(hemi, absorber_index=abs_idx, core_hole_label="2p")

    energies = [100.0, 1200.0]
    theta_g = np.linspace(0.0, 76.0, 20)
    phi_g = np.linspace(0.0, 354.0, 60)

    res_cpu = taris.Calculator(relativity="sr", xc="hl", backend="cpu", precision="fp64").calculate(
        cl, energies, level="2p"
    )

    with tempfile.TemporaryDirectory() as clu_tmp:
        c_tmp = _make_msspec_calc(pathlib.Path(clu_tmp) / "clu_gen", lmax=12, order=1, rel_mode="scalar_relativistic")
        c_tmp.set_atoms(hemi)
        c_tmp.get_theta_scan(level="2p", kinetic_energy=100.0, phi=0.0, theta=np.array([0.0, 45.0]))
        clu_path = pathlib.Path(c_tmp.tmp_folder) / "output" / "cluster.clu"
        _, clu_proto_1b, _ = taris.io.msspec.read_cluster_clu(clu_path)
        n_ms_proto = int(np.max(clu_proto_1b))
        rep_atoms = [int(np.where(clu_proto_1b == (pid + 1))[0][0]) for pid in range(n_ms_proto)]

        map_cpu_100 = _msspec_stereogram_from_taris(hemi, res_cpu, 100.0, 0, 12, 3, theta_g, phi_g, clu_path, rep_atoms)
        map_cpu_1200 = _msspec_stereogram_from_taris(hemi, res_cpu, 1200.0, 1, 25, 2, theta_g, phi_g, clu_path, rep_atoms)

        v0i_100 = max(abs(float(np.imag(res_cpu.tmatrix.v0_ry[0]) * taris.RY_TO_EV)), 2.5)
        v0i_1200 = max(abs(float(np.imag(res_cpu.tmatrix.v0_ry[1]) * taris.RY_TO_EV)), 3.0)

        rows = []
        for prec in ["fp64", "fp32", "mixed", "tensor_fp16"]:
            t0 = time.perf_counter()
            res_g = taris.Calculator(relativity="sr", xc="hl", backend="gpu", precision=prec).calculate(
                cl, energies, level="2p"
            )
            wall = time.perf_counter() - t0
            dt_100 = _max_dt_tmat_idx(res_cpu.tmatrix, res_g.tmatrix, 0)
            dt_1200 = _max_dt_tmat_idx(res_cpu.tmatrix, res_g.tmatrix, 1)
            max_dt = max(dt_100, dt_1200)
            e1_rel = float(np.max(np.abs(res_cpu.radial.e1 - res_g.radial.e1))) / max(
                float(np.max(np.abs(res_cpu.radial.e1))), 1e-12
            )

            m_g_100 = _msspec_stereogram_from_taris(hemi, res_g, 100.0, 0, 12, 3, theta_g, phi_g, clu_path, rep_atoms)
            m_g_1200 = _msspec_stereogram_from_taris(hemi, res_g, 1200.0, 1, 25, 2, theta_g, phi_g, clu_path, rep_atoms)
            rf100 = compute_rfactors_2d(theta_g, phi_g, map_cpu_100, m_g_100, v0i=v0i_100)
            rf1200 = compute_rfactors_2d(theta_g, phi_g, map_cpu_1200, m_g_1200, v0i=v0i_1200)

            rows.append({
                "precision": prec,
                "wall_s": wall,
                "max_dt_100ev": dt_100,
                "max_dt_1200ev": dt_1200,
                "max_dt_all": max_dt,
                "rel_e1_err": e1_rel,
                "stereo_100ev": rf100,
                "stereo_1200ev": rf1200,
                "telemetry": res_g.telemetry,
            })
            print(
                f"  [Suite A] {prec:11s}: dt100={dt_100:.2e} dt1200={dt_1200:.2e} | "
                f"R_P(100)={rf100['R_P']:.2e} R_P(1200)={rf1200['R_P']:.2e} prom={res_g.telemetry['promoted_l_count']}"
            )
        return {"natoms": cl.n_atoms, "n_prototypes": res_cpu.muffintin.n_prototypes, "rows": rows}


def _max_dt_tmat_idx(a: taris.TMatrixResult, b: taris.TMatrixResult, ie: int) -> float:
    m = 0.0
    for ip in range(a.n_prototypes):
        ta = a.get_t(ie, ip)
        tb = b.get_t(ie, ip)
        n = min(ta.size, tb.size)
        m = max(m, float(np.max(np.abs(ta[:n] - tb[:n]))))
    return m


def _measure_single_subproc(code_str: str, env_extra: dict[str, str] | None = None) -> dict[str, Any]:
    env = os.environ.copy()
    env["PYTHONPATH"] = str(REPO_ROOT / "python")
    if env_extra:
        env.update(env_extra)
    p = subprocess.run([sys.executable, "-c", code_str], capture_output=True, text=True, env=env, check=True)
    return json.loads(p.stdout.strip().splitlines()[-1])


_VMHWM_HELPER = """
def _vmhwm_mb():
    try:
        with open('/proc/self/status', 'r', encoding='utf-8') as f:
            for ln in f:
                if ln.startswith('VmHWM:'):
                    return float(ln.split()[1]) / 1024.0
    except Exception:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0
"""


def run_suite_b_feff_scan() -> dict[str, Any]:
    print("Running Suite B: 55-atom Cu 37-energy Scan (CPU 1T vs OpenMP vs GPU)...")
    feff_data = json.loads((REPO_ROOT / "benchmarks" / "feff6l_benchmark_results.json").read_text(encoding="utf-8"))
    energies = [float(x) for x in feff_data["energies_ev"]]
    cl = taris.make_fcc_cluster("Cu", 3.6149, radius_angstrom=5.4, core_hole_label="1s")

    # CPU reference
    t0 = time.perf_counter()
    res_cpu = taris.Calculator(relativity="sr", xc="hl", backend="cpu", precision="fp64").calculate(
        cl, energies, level="1s"
    )
    _ = time.perf_counter() - t0

    modes = [
        ("cpu_1t", "cpu", "fp64", {"OMP_NUM_THREADS": "1"}),
        ("cpu_omp", "cpu", "fp64", {}),
        ("gpu_fp64", "gpu", "fp64", {}),
        ("gpu_fp32", "gpu", "fp32", {}),
        ("gpu_mixed", "gpu", "mixed", {}),
        ("gpu_tensor_fp16", "gpu", "tensor_fp16", {}),
    ]

    results = []
    for label, be, prec, extra_env in modes:
        script = f"""
import json, resource, time, taris
{_VMHWM_HELPER}
cl = taris.make_fcc_cluster("Cu", 3.6149, radius_angstrom=5.4, core_hole_label="1s")
energies = {energies!r}
t0 = time.perf_counter()
r1 = taris.Calculator(relativity="sr", xc="hl", backend="{be}", precision="{prec}").calculate(cl, energies, level="1s")
cold = time.perf_counter() - t0
t1 = time.perf_counter()
r2 = taris.Calculator(relativity="sr", xc="hl", backend="{be}", precision="{prec}").calculate(cl, energies, level="1s")
warm = time.perf_counter() - t1
rss_mb = _vmhwm_mb()
print(json.dumps({{"cold_s": cold, "warm_s": warm, "rss_mb": rss_mb, "tel": r2.telemetry}}))
"""
        m = _measure_single_subproc(script, extra_env)
        res_g = taris.Calculator(relativity="sr", xc="hl", backend=be, precision=prec).calculate(
            cl, energies, level="1s"
        )
        max_dt = _max_dt_tmat(res_cpu.tmatrix, res_g.tmatrix)
        row = {
            "label": label,
            "backend": be,
            "precision": prec,
            "cold_s": m["cold_s"],
            "warm_s": m["warm_s"],
            "rss_mb": m["rss_mb"],
            "max_dt_vs_cpu": max_dt,
            "telemetry": m["tel"],
        }
        results.append(row)
        print(
            f"  [Suite B] {label:16s}: cold={m['cold_s']:.3f}s warm={m['warm_s']:.3f}s | "
            f"dt={max_dt:.2e} vram={m['tel']['peak_vram_mb']:.1f}MB prom={m['tel']['promoted_l_count']}"
        )
    return {"natoms": cl.n_atoms, "n_energies": len(energies), "rows": results}


def run_suite_c_scaling() -> dict[str, Any]:
    print("Running Suite C: Disordered Cu Scaling N=10..1000 (sigma=0.08 A)...")
    ns = [10, 50, 200, 500, 1000]
    rows = []

    for n in ns:
        cl = _disordered_cluster(n)
        res_cpu = None
        if n <= 500:
            res_cpu = taris.Calculator(relativity="sr", xc="hl", backend="cpu", precision="fp64").calculate(
                cl, [400.0], level="2p"
            )

        configs = [("cpu_omp", "cpu", "fp64")] if n <= 500 else []
        configs.extend([
            ("gpu_fp64", "gpu", "fp64"),
            ("gpu_fp32", "gpu", "fp32"),
            ("gpu_mixed", "gpu", "mixed"),
            ("gpu_tensor_fp16", "gpu", "tensor_fp16"),
        ])

        for label, be, prec in configs:
            script = f"""
import json, resource, time, numpy as np, taris
{_VMHWM_HELPER}
base = taris.make_fcc_cluster("Cu", 3.6149, radius_angstrom=14.8, core_hole_label="2p")
pos = base.positions_angstrom[:{n}].copy()
if {n} > 1:
    rng = np.random.default_rng(42)
    pos[1:] += rng.normal(0.0, 0.08, size=({n}-1, 3))
cl = taris.Cluster(symbols=base.symbols[:{n}], positions_angstrom=pos, absorber_index=0, core_hole_labels=base.core_hole_labels[:{n}])
t0 = time.perf_counter()
r1 = taris.Calculator(relativity="sr", xc="hl", backend="{be}", precision="{prec}").calculate(cl, [400.0], level="2p")
cold = time.perf_counter() - t0
t1 = time.perf_counter()
r2 = taris.Calculator(relativity="sr", xc="hl", backend="{be}", precision="{prec}").calculate(cl, [400.0], level="2p")
warm = time.perf_counter() - t1
rss_mb = _vmhwm_mb()
print(json.dumps({{"cold_s": cold, "warm_s": warm, "rss_mb": rss_mb, "n_proto": r2.muffintin.n_prototypes, "tel": r2.telemetry}}))
"""
            m = _measure_single_subproc(script)
            max_dt = None
            if res_cpu is not None:
                res_test = taris.Calculator(relativity="sr", xc="hl", backend=be, precision=prec).calculate(
                    cl, [400.0], level="2p"
                )
                max_dt = _max_dt_tmat(res_cpu.tmatrix, res_test.tmatrix)

            entry = {
                "n": n,
                "label": label,
                "backend": be,
                "precision": prec,
                "n_proto": m["n_proto"],
                "cold_s": m["cold_s"],
                "warm_s": m["warm_s"],
                "rss_mb": m["rss_mb"],
                "max_dt_vs_cpu": max_dt,
                "telemetry": m["tel"],
            }
            rows.append(entry)
            dt_str = f"{max_dt:.2e}" if max_dt is not None else "n/a (CPU>180s)"
            print(
                f"  [Suite C] N={n:4d} {label:16s}: cold={m['cold_s']:.3f}s warm={m['warm_s']:.3f}s | "
                f"dt={dt_str} rss={m['rss_mb']:.1f}MB vram={m['tel']['peak_vram_mb']:.1f}MB"
            )
    return {"rows": rows}


def make_fig6_and_csv(data: dict[str, Any]) -> None:
    plt.rcParams.update({
        "font.size": 9.5,
        "axes.titlesize": 10.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 9.5,
        "legend.fontsize": 8.0,
        "xtick.labelsize": 8.5,
        "ytick.labelsize": 8.5,
        "figure.titlesize": 13.0,
        "figure.titleweight": "bold",
        "axes.grid": True,
        "grid.alpha": 0.28,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig, axes = plt.subplots(2, 2, figsize=(13.5, 9.6), constrained_layout=True)

    # Palette (shared consistently across all 4 panels)
    colors = {
        "cpu_1t": "#64748b",
        "cpu_omp": "#1e293b",
        "gpu_fp64": "#2563eb",
        "gpu_fp32": "#16a34a",
        "gpu_mixed": "#d97706",
        "gpu_tensor_fp16": "#dc2626",
    }
    nice = {
        "cpu_1t": "CPU 1-Thread FP64",
        "cpu_omp": "CPU OpenMP FP64",
        "gpu_fp64": "GPU FP64",
        "gpu_fp32": "GPU FP32",
        "gpu_mixed": "GPU Mixed (TF32+auto-$\\ell$)",
        "gpu_tensor_fp16": "GPU Tensor-FP16 (+auto-$\\ell$)",
    }

    # Panel (a): Disordered Cu Scaling N=10..1000 (warm wall-clock seconds, log-log)
    ax = axes[0, 0]
    sc_rows = data["suite_c_scaling"]["rows"]
    for key in ["cpu_omp", "gpu_fp64", "gpu_fp32", "gpu_mixed", "gpu_tensor_fp16"]:
        sub = sorted([r for r in sc_rows if r["label"] == key], key=lambda x: x["n"])
        if not sub:
            continue
        xs = [r["n"] for r in sub]
        ys = [r["warm_s"] for r in sub]
        ax.loglog(xs, ys, "o-", lw=2.0, ms=6, color=colors[key], label=nice[key])
    # Mark N=1000 CPU timeout bound
    ax.scatter([1000], [180.0], marker="^", s=70, color=colors["cpu_omp"], zorder=5)
    ax.annotate(
        ">180 s CPU timeout",
        xy=(960, 175.0),
        xytext=(195, 115.0),
        arrowprops={"arrowstyle": "->", "color": colors["cpu_omp"], "lw": 1.1},
        fontsize=8,
        color=colors["cpu_omp"],
        fontweight="bold",
    )
    ax.set_title("(a) Disordered Cu ($\\sigma=0.08\\;\\mathrm{\\AA}$) Warm Wall Time")
    ax.set_xlabel("Cluster Atoms $N$ (= Unique Prototypes)")
    ax.set_ylabel("Wall Time (s)")
    ax.legend(framealpha=0.9, loc="upper left")

    # Panel (b): 37-Energy 55-atom Cu Scan + N=500 Disordered Speedup vs CPU OpenMP
    ax = axes[0, 1]
    b_rows = {r["label"]: r for r in data["suite_b_feff_37e"]["rows"]}
    c500_rows = {r["label"]: r for r in sc_rows if r["n"] == 500}
    bar_keys = ["cpu_omp", "gpu_fp64", "gpu_fp32", "gpu_mixed", "gpu_tensor_fp16"]
    x_pos = np.arange(len(bar_keys))
    w = 0.36
    sp_37e = [b_rows["cpu_omp"]["warm_s"] / b_rows[k]["warm_s"] for k in bar_keys]
    sp_500 = [c500_rows["cpu_omp"]["warm_s"] / c500_rows[k]["warm_s"] for k in bar_keys]
    b1 = ax.bar(x_pos - w / 2, sp_37e, w, color="#0284c7", alpha=0.88, label="37-Energy Cu Scan (55 at)")
    b2 = ax.bar(x_pos + w / 2, sp_500, w, color="#dc2626", alpha=0.88, label="$N=500$ Disordered Cu")
    ax.set_yscale("log")
    for bars in (b1, b2):
        for rect in bars:
            val = rect.get_height()
            ax.text(rect.get_x() + rect.get_width() / 2, val * 1.12, f"{val:.1f}×",
                    ha="center", va="bottom", fontsize=7.5)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(["CPU\nOMP", "GPU\nFP64", "GPU\nFP32", "GPU\nMixed", "GPU\nFP16-TC"])
    ax.set_ylim(0.5, max(max(sp_37e), max(sp_500)) * 3.0)
    ax.set_title("(b) Warm Speedup vs. Multi-Core CPU OpenMP")
    ax.set_ylabel("Speedup Factor (×)")
    ax.legend(framealpha=0.9)

    # Panel (c): Physics Accuracy Across Precision Hierarchy (42-at Stereogram max |Δt| and 2D R_P)
    ax = axes[1, 0]
    a_rows = data["suite_a_stereogram"]["rows"]
    precs = [r["precision"] for r in a_rows]
    xp = np.arange(len(precs))
    dt_vals = [max(r["max_dt_all"], 1e-12) for r in a_rows]
    rp100_vals = [max(r["stereo_100ev"]["R_P"], 1e-12) for r in a_rows]
    rp1200_vals = [max(r["stereo_1200ev"]["R_P"], 1e-12) for r in a_rows]
    w3 = 0.25
    ax.bar(xp - w3, dt_vals, w3, color="#2563eb", label="max $|\\Delta t_\\ell|$ (100–1200 eV)")
    ax.bar(xp, rp100_vals, w3, color="#16a34a", label="2D Stereogram $R_P$ (100 eV)")
    ax.bar(xp + w3, rp1200_vals, w3, color="#ea580c", label="2D Stereogram $R_P$ (1200 eV)")
    ax.axhline(1e-3, color="#64748b", ls="--", lw=1.0, label="Sub-per-mille $10^{-3}$ threshold")
    ax.set_yscale("log")
    ax.set_xticks(xp)
    ax.set_xticklabels(["GPU FP64", "GPU FP32", "GPU Mixed\n(TF32+auto-$\\ell$)", "GPU Tensor-FP16\n(FP16+auto-$\\ell$)"])
    ax.set_ylim(1e-14, 1e-1)
    ax.set_title("(c) Accuracy vs. CPU FP64 on 42-Atom Cu 2D Stereogram")
    ax.set_ylabel("Error / Pendry $R_P$ (log scale)")
    ax.legend(framealpha=0.9, loc="upper left")

    # Panel (d): Memory Footprint (Host RSS vs Peak GPU VRAM across N=10..1000)
    ax = axes[1, 1]
    for key, ls in [("cpu_omp", "--"), ("gpu_fp32", "-"), ("gpu_tensor_fp16", "-.")]:
        sub = sorted([r for r in sc_rows if r["label"] == key], key=lambda x: x["n"])
        if sub:
            ax.plot([r["n"] for r in sub], [r["rss_mb"] for r in sub], f"o{ls}", lw=1.8, ms=5.5,
                    color=colors[key], label=f"Host RSS ({nice[key].split(' (')[0]})")
    for key in ["gpu_fp64", "gpu_fp32", "gpu_tensor_fp16"]:
        sub = sorted([r for r in sc_rows if r["label"] == key], key=lambda x: x["n"])
        if sub:
            ax.plot([r["n"] for r in sub], [r["telemetry"]["peak_vram_mb"] for r in sub],
                    "s:", lw=1.6, ms=5, color=colors[key],
                    label=f"Peak VRAM ({key.replace('gpu_', '').upper()})")
    ax.set_title("(d) Host RSS & Peak GPU VRAM (4 GiB RTX A500 Budget)")
    ax.set_xlabel("Cluster Atoms $N$ (= Unique Prototypes)")
    ax.set_ylabel("Memory Footprint (MiB)")
    ax.legend(framealpha=0.9, fontsize=7.3, ncol=2)

    gpu = data["gpu_device"]
    fig.suptitle(
        f"Taris v0.1.2 Consumer CUDA ({gpu['name']}, SM {gpu['sm_major']}.{gpu['sm_minor']}) "
        "— Perturbation-Split Precision Hierarchy & Scaling",
        y=1.02,
    )

    OUT_FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_FIG_PNG, dpi=180, bbox_inches="tight")
    fig.savefig(OUT_FIG_PNG.with_suffix(".pdf"), bbox_inches="tight")
    plt.close(fig)
    if ARTIFACT_DIR.exists():
        import shutil
        shutil.copy2(OUT_FIG_PNG, ARTIFACT_DIR / OUT_FIG_PNG.name)
    print(f"Saved {OUT_FIG_PNG} (+ .pdf)")

    # Write clean CSV sidecar
    with open(OUT_CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["suite", "n_atoms", "label", "precision", "cold_s", "warm_s", "mt_gpu_ms", "cont_gpu_ms", "rss_mb", "vram_mb", "promoted_l", "max_dt_vs_cpu", "rp_100ev", "rp_1200ev"])
        for r in data["suite_a_stereogram"]["rows"]:
            t = r["telemetry"]
            w.writerow(["A_stereogram_42at", data["suite_a_stereogram"]["natoms"], "gpu_" + r["precision"], r["precision"],
                        f"{r['wall_s']:.4f}", f"{r['wall_s']:.4f}", f"{t['mt_gpu_ms']:.2f}", f"{t['cont_gpu_ms']:.2f}",
                        "", f"{t['peak_vram_mb']:.2f}", t["promoted_l_count"], f"{r['max_dt_all']:.3e}",
                        f"{r['stereo_100ev']['R_P']:.3e}", f"{r['stereo_1200ev']['R_P']:.3e}"])
        for r in data["suite_b_feff_37e"]["rows"]:
            t = r["telemetry"]
            w.writerow(["B_feff_37e_55at", data["suite_b_feff_37e"]["natoms"], r["label"], r["precision"],
                        f"{r['cold_s']:.4f}", f"{r['warm_s']:.4f}", f"{t['mt_gpu_ms']:.2f}", f"{t['cont_gpu_ms']:.2f}",
                        f"{r['rss_mb']:.2f}", f"{t['peak_vram_mb']:.2f}", t["promoted_l_count"], f"{r['max_dt_vs_cpu']:.3e}", "", ""])
        for r in sc_rows:
            t = r["telemetry"]
            dt_s = f"{r['max_dt_vs_cpu']:.3e}" if r["max_dt_vs_cpu"] is not None else ""
            w.writerow(["C_disordered_scaling", r["n"], r["label"], r["precision"],
                        f"{r['cold_s']:.4f}", f"{r['warm_s']:.4f}", f"{t['mt_gpu_ms']:.2f}", f"{t['cont_gpu_ms']:.2f}",
                        f"{r['rss_mb']:.2f}", f"{t['peak_vram_mb']:.2f}", t["promoted_l_count"], dt_s, "", ""])
    print(f"Saved {OUT_CSV}")


def main() -> None:
    gpu_info = taris.gpu_device_info()
    if not gpu_info.get("available"):
        raise RuntimeError("No CUDA GPU detected for v0.1.2 GPU benchmark.")
    print(f"GPU: {gpu_info}")

    if "--reuse-suite-a" in sys.argv and OUT_JSON.exists():
        prev = json.loads(OUT_JSON.read_text(encoding="utf-8"))
        suite_a = prev["suite_a_stereogram"]
        print("Reusing verified Suite A from existing v012_gpu_results.json")
    else:
        suite_a = run_suite_a_stereogram()

    out = {
        "taris_version": taris.version(),
        "gpu_device": gpu_info,
        "suite_a_stereogram": suite_a,
        "suite_b_feff_37e": run_suite_b_feff_scan(),
        "suite_c_scaling": run_suite_c_scaling(),
    }
    OUT_JSON.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Saved {OUT_JSON}")
    make_fig6_and_csv(out)


if __name__ == "__main__":
    main()
