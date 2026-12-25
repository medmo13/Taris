#!/usr/bin/env python3
"""Generate the 4-calculation Taris NOMAD reference upload bundle and manifest."""

from __future__ import annotations

import json
import pathlib
import sys

import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "python"))

import taris
from taris.io import nomad as nomad_io
from taris.optimize import optimize_empty_spheres


def _make_diamond_cluster(symbol: str, a: float, radius: float = 4.6, level: str = "2p") -> taris.Cluster:
    from ase.build import bulk
    atoms = bulk(symbol, "diamond", a=a, cubic=True).repeat((2, 2, 2))
    pos = atoms.get_positions()
    center = pos.mean(axis=0)
    d = np.linalg.norm(pos - center, axis=1)
    idx_abs = int(np.argmin(d))
    pos = pos - pos[idx_abs]
    d2 = np.linalg.norm(pos, axis=1)
    keep = d2 <= radius
    syms = [atoms[i].symbol for i in np.where(keep)[0]]
    p_keep = pos[keep]
    abs_new = int(np.argmin(np.linalg.norm(p_keep, axis=1)))
    return taris.Cluster(symbols=syms, positions_angstrom=p_keep, absorber_index=abs_new, core_hole_labels=[level if i == abs_new else None for i in range(len(syms))])


def _make_zincblende_cluster(sym_a: str, sym_b: str, a: float, radius: float = 4.6, level: str = "3d") -> taris.Cluster:
    from ase.build import bulk
    atoms = bulk(sym_a + sym_b, "zincblende", a=a, cubic=True).repeat((2, 2, 2))
    pos = atoms.get_positions()
    center = pos.mean(axis=0)
    d = np.linalg.norm(pos - center, axis=1)
    # Pick cation (sym_a) nearest to center as absorber
    cand = [i for i in range(len(atoms)) if atoms[i].symbol == sym_a]
    idx_abs = min(cand, key=lambda i: d[i])
    pos = pos - pos[idx_abs]
    d2 = np.linalg.norm(pos, axis=1)
    keep = d2 <= radius
    syms = [atoms[i].symbol for i in np.where(keep)[0]]
    p_keep = pos[keep]
    abs_new = int(np.argmin(np.linalg.norm(p_keep, axis=1)))
    return taris.Cluster(symbols=syms, positions_angstrom=p_keep, absorber_index=abs_new, core_hole_labels=[level if i == abs_new else None for i in range(len(syms))])


def main() -> None:
    out_dir = REPO_ROOT / "benchmarks"
    zip_path = out_dir / "taris_nomad_showcase.zip"
    manifest_path = out_dir / "taris_nomad_showcase_manifest.json"

    # 1. Cu(001) 42-atom 2p PED (100..1200 eV, HL, SR)
    from ase.build import fcc100
    slab_cu = fcc100("Cu", size=(5, 5, 4), a=3.615, vacuum=8.0)
    cl_cu001 = taris.surface.carve_surface_cluster(
        slab_cu, radius=5.6, shape="hemisphere", absorber="surface", core_hole="2p", as_cluster=True
    )
    if cl_cu001.n_atoms > 42:
        d = np.linalg.norm(cl_cu001.positions_angstrom - cl_cu001.positions_angstrom[cl_cu001.absorber_index], axis=1)
        keep = np.argsort(d)[:42]
        syms = [cl_cu001.symbols[i] for i in keep]
        pos = cl_cu001.positions_angstrom[keep]
        cl_cu001 = taris.Cluster(symbols=syms, positions_angstrom=pos, absorber_index=0, core_hole_labels=["2p"] + [None] * 41)
    cfg1 = taris.TarisConfig.for_ped(level="2p", xc="hl", relativistic="sr", backend="cpu", precision="fp64")
    e1 = np.linspace(100.0, 1200.0, 23)
    res1 = taris.Calculator(config=cfg1).calculate(cl_cu001, e1, level="2p")

    # 2. Cu(fcc) 55-atom 1s XAS with built-in TPP-2M optical damping (50..1000 eV)
    cl_cu111 = taris.make_fcc_cluster("Cu", 3.615, 5.15, core_hole_label="1s")
    cfg2 = taris.TarisConfig.for_xas(level="1s", xc="hl", relativistic="sr", backend="cpu", precision="fp64")
    cfg2.optical.imfp = "tpp2m"
    e2 = np.linspace(50.0, 1000.0, 20)
    res2 = taris.Calculator(config=cfg2).calculate(cl_cu111, e2, level="1s")

    # 3. Diamond Si 2p + 10 BO Z=0 empty spheres (60..400 eV, PED)
    cl_si = _make_diamond_cluster("Si", 5.431, radius=4.6, level="2p")
    bo_si = optimize_empty_spheres(cl_si, max_empty_spheres=10, n_init=4, n_iter=4, seed=7)
    cfg3 = taris.TarisConfig.for_ped(level="2p", xc="hl", relativistic="sr", backend="cpu", precision="fp64")
    e3 = np.linspace(60.0, 400.0, 18)
    res3 = taris.Calculator(config=cfg3).calculate(bo_si.best_cluster, e3, level="2p")

    # 4. Zincblende GaAs 3d + 10 BO Z=0 empty spheres (80..400 eV, PED)
    cl_gaas = _make_zincblende_cluster("Ga", "As", 5.653, radius=4.75, level="3d")
    bo_gaas = optimize_empty_spheres(cl_gaas, max_empty_spheres=10, n_init=4, n_iter=4, seed=11)
    cfg4 = taris.TarisConfig.for_ped(level="3d", xc="hl", relativistic="sr", backend="cpu", precision="fp64")
    e4 = np.linspace(80.0, 400.0, 17)
    res4 = taris.Calculator(config=cfg4).calculate(bo_gaas.best_cluster, e4, level="3d")

    si_emt_base = float(bo_si.baseline_metrics["interstitial_std_ev"])
    si_emt_best = float(bo_si.best_metrics["interstitial_std_ev"])
    ga_emt_base = float(bo_gaas.baseline_metrics["interstitial_std_ev"])
    ga_emt_best = float(bo_gaas.best_metrics["interstitial_std_ev"])

    entries = [
        ("cu001_2p_ped", res1, "Cu(001) 42-atom cluster, 2p PED, scalar-relativistic Hedin-Lundqvist (100-1200 eV)"),
        ("cu111_1s_xas", res2, "Cu(fcc) 55-atom cluster, 1s XAS with built-in TPP-2M optical damping (50-1000 eV)"),
        ("si_diamond_2p_bo_es", res3, f"Diamond Si 2p PED + 10 Bayesian-optimized Z=0 empty spheres (E_MT {si_emt_base:.2f} -> {si_emt_best:.2f} eV)"),
        ("gaas_zb_3d_bo_es", res4, f"Zincblende GaAs 3d PED + 10 Bayesian-optimized Z=0 empty spheres (E_MT {ga_emt_base:.2f} -> {ga_emt_best:.2f} eV)"),
    ]
    manifest = nomad_io.build_nomad_upload_bundle(
        entries,
        zip_path,
        bundle_title=f"Taris v{taris.version()} Reference Calculations (PED, XAS/TPP-2M, BO Empty Spheres)",
        include_full_tensors=True,
        include_potentials=True,
    )
    manifest["bo_emt_ev"] = {
        "si_diamond_2p_bo_es": {"baseline_ev": si_emt_base, "best_ev": si_emt_best, "baseline_loss": float(bo_si.baseline_loss), "best_loss": float(bo_si.best_loss)},
        "gaas_zb_3d_bo_es": {"baseline_ev": ga_emt_base, "best_ev": ga_emt_best, "baseline_loss": float(bo_gaas.baseline_loss), "best_loss": float(bo_gaas.best_loss)},
    }
    manifest["bo_losses"] = {
        "si_diamond_2p_bo_es": {"baseline_ev": si_emt_base, "best_ev": si_emt_best},
        "gaas_zb_3d_bo_es": {"baseline_ev": ga_emt_base, "best_ev": ga_emt_best},
    }
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    pub_manifest = REPO_ROOT / "paper" / "pub1_cpc" / "data" / "taris_nomad_showcase_manifest.json"
    if pub_manifest.parent.exists():
        pub_manifest.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {zip_path} ({manifest['zip_bytes']} bytes, {manifest['n_entries']} entries)")
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
