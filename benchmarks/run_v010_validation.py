"""Comprehensive 4-Tier Validation & Live Drop-In Injection Suite for Taris v0.1.0."""

from __future__ import annotations

import json
import os
import pathlib
import shutil
import subprocess
import sys
import tempfile
import time
from typing import Any

import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[1]
WORKSPACE_ROOT = REPO_ROOT.parent
sys.path.insert(0, str(REPO_ROOT / "python"))

import taris  # noqa: E402
from taris.constants import ANGSTROM_TO_BOHR, BOHR_TO_ANGSTROM, EV_TO_RY, RY_TO_EV  # noqa: E402
from taris.radial import compute_radial_integrals  # noqa: E402

MSSPEC_CODE_SRC = WORKSPACE_ROOT / "release" / "msspec_fast_phagen" / "code" / "src"
EDAC_BIN = WORKSPACE_ROOT / "review" / "work" / "edac" / "edac_fast"
EDAC_CU3_MS = WORKSPACE_ROOT / "review" / "work" / "edac" / "t" / "cu3.ms"
MSCD_ROOT = WORKSPACE_ROOT / "review" / "work" / "thirdparty" / "mscd"
MSCD_BIN = MSCD_ROOT / "build" / "mscd"


def compute_rfactors(x: np.ndarray, y_ref: np.ndarray, y_test: np.ndarray, v0i: float) -> dict[str, float]:
    """Compute Pendry R_P, R_1, R_2, and Pearson correlation between two spectra."""
    x = np.asarray(x, dtype=np.float64)
    a = np.asarray(y_ref, dtype=np.float64)
    b = np.asarray(y_test, dtype=np.float64)
    c = float(np.sum(a) / np.maximum(np.sum(b), 1e-30))
    b_scaled = b * c
    r1 = float(np.sum(np.abs(a - b_scaled)) / np.maximum(np.sum(np.abs(a)), 1e-30))
    r2 = float(np.sum((a - b_scaled) ** 2) / np.maximum(np.sum(a**2), 1e-30))

    def pendry_y(y: np.ndarray) -> np.ndarray:
        dy = np.gradient(y, x)
        lval = dy / np.maximum(np.abs(y), 1e-30) * np.sign(np.where(y >= 0.0, 1.0, -1.0))
        return lval / (1.0 + (lval * v0i) ** 2)

    ya = pendry_y(a)
    yb = pendry_y(b_scaled)
    rp = float(np.sum((ya - yb) ** 2) / np.maximum(np.sum(ya**2 + yb**2), 1e-30))
    corr = float(np.corrcoef(a, b_scaled)[0, 1]) if a.size >= 3 and np.std(a) > 0 and np.std(b_scaled) > 0 else 1.0
    return {"R_P": rp, "R_1": r1, "R_2": r2, "pearson_r": corr}


def tier1_analytical_oracles() -> dict[str, Any]:
    """Tier 1: Exact analytical/conservation benchmarks."""
    # Complex Bessel Wronskian up to l=45
    max_wronskian = 0.0
    for z in (0.35 + 0.02j, 7.2 + 0.4j, 25.0 + 1.8j, np.pi + 0j):
        j, y, dj, dy = taris.complex_spherical_bessel_jy(z, 45)
        w = j * dy - dj * y
        rel = float(np.max(np.abs(w - 1.0 / (z * z))) / abs(1.0 / (z * z)))
        max_wronskian = max(max_wronskian, rel)

    # Square-well exact analytical parity
    k_au = 2.5
    v_well = -3.0
    rad_b = 2.2
    delta_an = taris.square_well_phase_shifts(k_au, v_well, rad_b, 8)
    r_unif = np.linspace(1e-4, rad_b, 5000)
    delta_num = taris.radial_phase_shifts_nr(k_au, r_unif, np.full_like(r_unif, v_well), 8)
    sq_diff = float(np.max(np.abs(np.unwrap(2.0 * (delta_num - delta_an)) * 0.5)))

    # Real-XC optical-theorem unitarity across NR/SR/SO on Cu and W
    cl_cu = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
    mt_cu_real = taris.build_muffintin(cl_cu, xc="dirac_hara_real")
    max_unitarity = 0.0
    for rel_mode in ("nr", "sr", "so"):
        tm = taris.compute_tmatrix(mt_cu_real, [150.0, 600.0, 1100.0], relativity=rel_mode)
        for row in tm.table:
            for ent in row:
                max_unitarity = max(max_unitarity, taris.unitarity_residual(ent.t))
                if rel_mode == "so" and ent.lmax_used >= 1:
                    max_unitarity = max(max_unitarity, taris.unitarity_residual(ent.t_minus[1:]))

    # Cu 3p -> d Cooper minimum behavior (k ~ 3.0..6.0 A^-1)
    cl_3p = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="3p")
    mt_3p = taris.build_muffintin(cl_3p, xc="hl")
    k_scan = np.array([2.5, 3.0, 3.5, 4.5, 6.0, 8.0])
    e_scan = ((k_scan * BOHR_TO_ANGSTROM) ** 2) * RY_TO_EV
    tm_3p = taris.compute_tmatrix(mt_3p, e_scan, relativity="sr", lmax_mode="imposed", imposed_lmax=6)
    rad_3p = compute_radial_integrals(mt_3p, tm_3p, level="3p", spectroscopy="PED")
    d_mags = np.abs(rad_3p.e1[:, 1])

    return {
        "complex_bessel_wronskian_max_rel_err": max_wronskian,
        "square_well_nr_phase_max_err_rad": sq_diff,
        "real_xc_max_unitarity_residual": max_unitarity,
        "cu_3p_to_d_cooper_dip_at_low_k": float(np.min(d_mags[:2])),
        "cu_3p_to_d_peak_at_mid_k": float(np.max(d_mags[3:5])),
        "passed": bool(
            max_wronskian < 1e-12
            and sq_diff < 1e-6
            and max_unitarity < 1e-13
            and np.min(d_mags[:2]) < np.max(d_mags[3:5])
        ),
    }


def tier2_same_potential_vs_edac_salvat() -> dict[str, Any]:
    """Tier 2: Feed identical Taris static V_coul+V_xalpha into EDAC's Salvat::phases solver."""
    if not EDAC_BIN.is_file():
        return {"skipped": True, "reason": "edac_fast binary missing"}

    cl = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
    mt = taris.build_muffintin(cl, xc="xalpha_real")
    proto = mt.prototypes[1]  # non-absorber Cu neighbor
    e_ev = 297.0
    v_re, _, v0_re, _ = proto.eval_potential(e_ev * EV_TO_RY, 0.0)
    # Truncate cleanly at exact R_MT so both solvers integrate the identical radial domain
    r_mesh = proto.r_bohr
    mask = r_mesh <= proto.r_mt_bohr
    r_sub = np.append(r_mesh[mask], proto.r_mt_bohr)
    v_shifted_ha = 0.5 * (np.append(v_re[mask], v0_re) - v0_re)

    # Energy above shifted V0 = 0 zero matching Taris internal k_eff^2
    e_internal_ev = e_ev + (mt.ef_tr_ry - v0_re) * RY_TO_EV
    tm_taris_sr = taris.compute_tmatrix(mt, [e_ev], relativity="sr", lmax_mode="imposed", imposed_lmax=10)
    tm_taris_nr = taris.compute_tmatrix(mt, [e_ev], relativity="nr", lmax_mode="imposed", imposed_lmax=10)
    t_taris_sr = tm_taris_sr.table[0][1].t
    t_taris_nr = tm_taris_nr.table[0][1].t

    with tempfile.TemporaryDirectory() as d:
        dp = pathlib.Path(d)
        pot_lines = [
            "potential",
            f"{len(r_sub)} {proto.z} l(au) E(au) rV",
        ]
        for rr, vv in zip(r_sub, v_shifted_ha):
            pot_lines.append(f"{rr:.12e} {rr * vv:.12e}")
        (dp / "cu_same.pot").write_text("\n".join(pot_lines) + "\n", encoding="utf-8")

        edac_script = "\n".join([
            "verbose off",
            "scatterer 0 cu_same.pot",
            f"emission energy E(eV) {e_internal_ev:.6f} {e_internal_ev:.6f} 1",
            "lmax 10",
            "scan scatterer 0 phase-shifts edac_same_ph.dat",
            "end",
        ])
        (dp / "same.ms").write_text(edac_script + "\n", encoding="utf-8")
        proc = subprocess.run([str(EDAC_BIN), "same.ms"], cwd=d, capture_output=True, text=True)
        out_file = dp / "edac_same_ph.dat"
        if proc.returncode != 0 or not out_file.is_file():
            return {
                "executed": False,
                "returncode": proc.returncode,
                "stdout_tail": proc.stdout[-300:],
            }
        parsed = taris.io.edac.read_phases(out_file)
        # EDAC `scan scatterer` outputs t_l directly (`comp == "tmatrix"` / `tl`)
        t_edac = parsed["data"][0, 0, :11]
        max_diff_sr = float(np.max(np.abs(t_taris_sr[:11] - t_edac)))
        mean_diff_sr = float(np.mean(np.abs(t_taris_sr[:11] - t_edac)))
        max_diff_nr = float(np.max(np.abs(t_taris_nr[:11] - t_edac)))
        mean_diff_nr = float(np.mean(np.abs(t_taris_nr[:11] - t_edac)))
        return {
            "executed": True,
            "max_abs_t_diff_sr": max_diff_sr,
            "mean_abs_t_diff_sr": mean_diff_sr,
            "max_abs_t_diff_nr": max_diff_nr,
            "mean_abs_t_diff_nr": mean_diff_nr,
            "l0_taris_sr": [float(t_taris_sr[0].real), float(t_taris_sr[0].imag)],
            "l0_edac": [float(t_edac[0].real), float(t_edac[0].imag)],
            "l2_taris_sr": [float(t_taris_sr[2].real), float(t_taris_sr[2].imag)],
            "l2_edac": [float(t_edac[2].real), float(t_edac[2].imag)],
        }


def tier3_and_tier4_msspec() -> dict[str, Any]:
    """Tier 3 + Tier 4A: Direct comparison and live drop-in injection into MsSpec (PHAGEN vs Taris)."""
    if not MSSPEC_CODE_SRC.is_dir():
        return {"skipped": True, "reason": "release/msspec_fast_phagen not found"}

    if str(MSSPEC_CODE_SRC) not in sys.path:
        sys.path.insert(0, str(MSSPEC_CODE_SRC))

    from ase.build import bulk
    from msspec.calculator import MSSPEC
    from msspec.utils import hemispherical_cluster

    at = bulk("Cu", cubic=True)
    cl_ase = hemispherical_cluster(at, planes=2, emitter_plane=1)
    cl_ase.absorber = 0

    theta_grid = np.linspace(0.0, 70.0, 36)
    e_kin = 400.0
    lmax_test = 10

    with tempfile.TemporaryDirectory() as d:
        root = pathlib.Path(d)
        f_nat = root / "nat"
        calc_nat = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=str(f_nat), txt=None)
        calc_nat.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
        calc_nat.tmatrix_parameters.set_parameter("lmaxt", lmax_test)
        calc_nat.tmatrix_parameters.set_parameter("exchange_correlation", "hedin_lundqvist_complex")
        calc_nat.muffintin_parameters.set_parameter("relativistic_mode", "scalar_relativistic")
        calc_nat.calculation_parameters.set_parameter("scattering_order", 2)
        calc_nat.calculation_parameters.set_parameter("RA_cutoff", 2)
        calc_nat.set_atoms(cl_ase)
        d_nat = calc_nat.get_theta_scan(level="2p", kinetic_energy=e_kin, theta=theta_grid)
        cs_nat = np.asarray(d_nat[0].cross_section, dtype=np.float64)

        nat_out = pathlib.Path(calc_nat.tmp_folder) / "output"
        tl_nat = taris.io.msspec.read_tmatrix_tl(nat_out / "tmatrix.tl")
        rad_nat_vals = taris.io.msspec.read_tmatrix_rad_values(nat_out / "tmatrix.rad")

        # Now compute Taris single-site scattering on the EXACT same cluster
        t0 = time.perf_counter()
        cl_t = taris.Cluster.from_ase(cl_ase, absorber_index=0, core_hole_label="2p")
        res = taris.Calculator(
            spectroscopy="PED", xc="hl", relativity="sr",
            lmax_mode="imposed", imposed_lmax=lmax_test,
        ).calculate(cl_t, kinetic_energy=e_kin, level="2p")
        t_taris = time.perf_counter() - t0

        f_inj = root / "inj"
        calc_inj = MSSPEC(spectroscopy="PED", algorithm="expansion", folder=str(f_inj), txt=None)
        calc_inj.tmatrix_parameters.set_parameter("lmax_mode", "imposed")
        calc_inj.tmatrix_parameters.set_parameter("lmaxt", lmax_test)
        calc_inj.tmatrix_parameters.set_parameter("exchange_correlation", "hedin_lundqvist_complex")
        calc_inj.muffintin_parameters.set_parameter("relativistic_mode", "scalar_relativistic")
        calc_inj.calculation_parameters.set_parameter("scattering_order", 2)
        calc_inj.calculation_parameters.set_parameter("RA_cutoff", 2)
        calc_inj.set_atoms(cl_ase)

        # Determine MsSpec prototype representative atom indices from native cluster.clu
        _, clu_proto_1b, _ = taris.io.msspec.read_cluster_clu(nat_out / "cluster.clu")
        n_ms_proto = int(np.max(clu_proto_1b))
        rep_atoms = [int(np.where(clu_proto_1b == (pid + 1))[0][0]) for pid in range(n_ms_proto)]

        # Monkeypatch only this instance's run_phagen so MsSpec executes its genuine diffraction backend
        # directly on Taris-generated fort.35 / fort.55 aligned to MsSpec's cluster prototypes
        def _inject_taris_run_phagen():
            out_dir = pathlib.Path(calc_inj.tmp_folder) / "output"
            res.export_msspec(out_dir, proto_rep_atoms=rep_atoms, write_cluster=False)
            shutil.copy(nat_out / "cluster.clu", out_dir / "cluster.clu")
            cwd_orig = os.getcwd()
            try:
                os.chdir(out_dir)
                calc_inj.phagenio.load_tl_file("tmatrix.tl")
                calc_inj.phagenio.load_cluster_file("cluster.clu")
            finally:
                os.chdir(cwd_orig)
            return None

        calc_inj.run_phagen = _inject_taris_run_phagen
        d_inj = calc_inj.get_theta_scan(level="2p", kinetic_energy=e_kin, theta=theta_grid)
        cs_inj = np.asarray(d_inj[0].cross_section, dtype=np.float64)

        tl_tar = taris.io.msspec.read_tmatrix_tl(pathlib.Path(calc_inj.tmp_folder) / "output" / "tmatrix.tl")
        rad_tar_vals = taris.io.msspec.read_tmatrix_rad_values(
            pathlib.Path(calc_inj.tmp_folder) / "output" / "tmatrix.rad"
        )

        # Compare t_l Argand-norm error on absorber prototype (ia=0)
        ph_arr = tl_nat["tl"][0][0][:, 2] + 1j * tl_nat["tl"][0][0][:, 3]
        ta_arr = tl_tar["tl"][0][0][:, 2] + 1j * tl_tar["tl"][0][0][:, 3]
        max_tl_diff = float(np.max(np.abs(ta_arr - ph_arr)))
        mean_tl_diff = float(np.mean(np.abs(ta_arr - ph_arr)))

        # Compare E1 dipole magnitudes in fort.55
        e1_nat = np.array([
            complex(rad_nat_vals[0], rad_nat_vals[1]),
            complex(rad_nat_vals[2], rad_nat_vals[3]),
        ])
        e1_tar = np.array([
            complex(rad_tar_vals[0], rad_tar_vals[1]),
            complex(rad_tar_vals[2], rad_tar_vals[3]),
        ])
        e1_mag_rel = np.abs(np.abs(e1_tar) - np.abs(e1_nat)) / np.maximum(np.abs(e1_nat), 1e-12)

        rf = compute_rfactors(theta_grid, cs_nat, cs_inj, v0i=4.0)
        return {
            "taris_compute_s": t_taris,
            "tier3_tmatrix_max_argand_diff": max_tl_diff,
            "tier3_tmatrix_mean_argand_diff": mean_tl_diff,
            "tier3_fort55_e1_abs_rel_diff": [float(x) for x in e1_mag_rel],
            "tier4_downstream_diffraction_rfactors": rf,
        }


def tier3_and_tier4_edac() -> dict[str, Any]:
    """Tier 3 + Tier 4B: Direct comparison and live drop-in injection into EDAC (cu3.ms)."""
    if not EDAC_BIN.is_file() or not EDAC_CU3_MS.is_file():
        return {"skipped": True, "reason": "edac_fast or cu3.ms not found"}

    # Build 13-atom Cu FCC cluster matching cu3.ms lattice
    cl = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
    # Bracket 297 eV cleanly (EDAC adds V0 ~10 eV internally, so internal energy ~307 eV)
    e_grid = np.array([285.0, 297.0, 310.0, 325.0])
    t0 = time.perf_counter()
    res = taris.Calculator(
        spectroscopy="PED", xc="hl", relativity="sr",
        lmax_mode="imposed", imposed_lmax=12,
    ).calculate(cl, kinetic_energy=e_grid, level="2p")
    t_taris = time.perf_counter() - t0

    with tempfile.TemporaryDirectory() as d:
        dp = pathlib.Path(d)
        ms_nat = EDAC_CU3_MS.read_text(encoding="utf-8")
        ms_nat = ms_nat.replace("t/cu3.cl", "cu3.cl").replace("t/cu3.ms.out", "cu3_nat.out")
        (dp / "nat.ms").write_text(ms_nat, encoding="utf-8")
        subprocess.run([str(EDAC_BIN), "nat.ms"], cwd=d, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)

        exported = res.export_edac(dp / "taris_edac", comp="tmatrix")
        ph_rel = str(exported["proto_1"].relative_to(dp))
        rm_rel = str(exported["rmat"].relative_to(dp))

        ms_inj = (
            ms_nat.replace("muffin-tin", f"muffin-tin\nscatterer 0 {ph_rel}\nrmat {rm_rel}")
            .replace("cu3_nat.out", "cu3_inj.out")
        )
        (dp / "inj.ms").write_text(ms_inj, encoding="utf-8")
        proc = subprocess.run([str(EDAC_BIN), "inj.ms"], cwd=d, capture_output=True, text=True)
        if proc.returncode != 0 or not (dp / "cu3_inj.out").is_file():
            return {
                "executed": False,
                "returncode": proc.returncode,
                "stderr": proc.stderr[-300:],
                "stdout": proc.stdout[-300:],
            }

        def _parse_pd(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray]:
            rows = []
            for ln in path.read_text(encoding="utf-8").splitlines():
                toks = ln.split()
                if len(toks) == 3 and toks[0][0].isdigit():
                    rows.append([float(v) for v in toks])
            arr = np.asarray(rows, dtype=np.float64)
            # Filter phi == 0.0 polar scan
            phi0 = arr[np.abs(arr[:, 1]) < 1e-6]
            return phi0[:, 0], phi0[:, 2]

        th_nat, i_nat = _parse_pd(dp / "cu3_nat.out")
        th_inj, i_inj = _parse_pd(dp / "cu3_inj.out")
        rf = compute_rfactors(th_nat, i_nat, i_inj, v0i=4.0)
        return {
            "executed": True,
            "taris_compute_s": t_taris,
            "n_theta": int(th_nat.size),
            "tier4_edac_diffraction_rfactors": rf,
        }


def tier3_and_tier4_mscd() -> dict[str, Any]:
    """Tier 3 + Tier 4C: Direct comparison & live injection into MSCD (Cu(111)-3p ARPEFS)."""
    if not MSCD_BIN.is_file():
        return {"skipped": True, "reason": "mscd binary not found"}

    ref_ps = taris.io.mscd.read_phase_file(MSCD_ROOT / "phase" / "pscu.txt")
    ref_rm = taris.io.mscd.read_radma_file(MSCD_ROOT / "radma" / "rmcu3p.txt")

    # Compute Taris on Cu bulk spanning beyond k = 3.0..12.0 A^-1 so MSCD retains all 68 points
    cl = taris.make_fcc_cluster("Cu", 3.62, 2.7, core_hole_label="3p")
    k_grid_a = np.linspace(2.5, 13.0, 22)
    e_grid_ev = ((k_grid_a * BOHR_TO_ANGSTROM) ** 2) * RY_TO_EV
    # Shift by ~0 eV vacuum vs Fermi reference; note mscd inner potential V0 = 7.5 eV
    t0 = time.perf_counter()
    res = taris.Calculator(
        spectroscopy="PED", xc="hl", relativity="sr",
        lmax_mode="imposed", imposed_lmax=min(18, int(ref_ps["lmax"])),
    ).calculate(cl, kinetic_energy=e_grid_ev, level="3p")
    t_taris = time.perf_counter() - t0

    # Tier 3 phase comparison at common k (e.g. k=6.0 A^-1, l=0..5 modulo pi)
    idx_ref = int(np.argmin(np.abs(ref_ps["k_angs"] - 6.0)))
    idx_tar = int(np.argmin(np.abs((res.tmatrix.k_eff.real / BOHR_TO_ANGSTROM) - 6.0)))
    ph_ref_k6 = ref_ps["phases"][idx_ref, :6]
    ph_tar_k6 = np.real(res.tmatrix.table[idx_tar][0].delta[:6])
    wrapped_diff = np.abs(np.angle(np.exp(1j * (ph_tar_k6 - ph_ref_k6))))

    # Tier 4 live MSCD injection on incupk01.txt
    with tempfile.TemporaryDirectory() as d:
        dp = pathlib.Path(d)
        (dp / "input").mkdir()
        (dp / "caldata").mkdir()

        def _copy_lf(src: pathlib.Path, dst: pathlib.Path) -> None:
            dst.write_text(src.read_text(encoding="utf-8", errors="ignore").replace("\r\n", "\n"), encoding="utf-8")

        _copy_lf(MSCD_ROOT / "input" / "incupk01.txt", dp / "input" / "incupk01.txt")
        _copy_lf(MSCD_ROOT / "phase" / "pscu.txt", dp / "pscu.txt")
        _copy_lf(MSCD_ROOT / "radma" / "rmcu3p.txt", dp / "rmcu3p.txt")
        _copy_lf(MSCD_ROOT / "expdata" / "excupk01.txt", dp / "excupk01.txt")

        subprocess.run(
            [str(MSCD_BIN), "input/incupk01.txt"], cwd=d, check=True,
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )
        shutil.move(str(dp / "pecupk01.txt"), str(dp / "pecupk01_nat.txt"))

        # Isolated ablation: Taris phases + native MSCD radma
        mscd_files = res.export_mscd(dp / "taris_mscd")
        shutil.copy(mscd_files["ps_1"], dp / "pscu.txt")
        subprocess.run(
            [str(MSCD_BIN), "input/incupk01.txt"], cwd=d, check=True,
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        )
        shutil.move(str(dp / "pecupk01.txt"), str(dp / "pecupk01_ps_only.txt"))

        # Full Taris injection: Taris phases + Taris radma
        shutil.copy(mscd_files["radma"], dp / "rmcu3p.txt")

        proc = subprocess.run(
            [str(MSCD_BIN), "input/incupk01.txt"], cwd=d,
            capture_output=True, text=True,
        )
        if proc.returncode != 0 or not (dp / "pecupk01.txt").is_file():
            return {
                "executed": False,
                "mscdout": (dp / "mscdout.txt").read_text(encoding="utf-8", errors="ignore") if (dp / "mscdout.txt").is_file() else "",
            }

        def _parse_mscd_pe(path: pathlib.Path) -> tuple[np.ndarray, np.ndarray]:
            lines = path.read_text(encoding="utf-8").splitlines()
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

        k_nat, i_nat = _parse_mscd_pe(dp / "pecupk01_nat.txt")
        k_ps, i_ps = _parse_mscd_pe(dp / "pecupk01_ps_only.txt")
        k_inj, i_inj = _parse_mscd_pe(dp / "pecupk01.txt")

        def _align_rf(k_other: np.ndarray, i_other: np.ndarray) -> tuple[int, dict[str, float]]:
            k_lo = max(float(k_nat[0]), float(k_other[0]))
            k_hi = min(float(k_nat[-1]), float(k_other[-1]))
            mask = (k_nat >= k_lo - 1e-6) & (k_nat <= k_hi + 1e-6)
            kc = k_nat[mask]
            return int(kc.size), compute_rfactors(kc, i_nat[mask], np.interp(kc, k_other, i_other), v0i=0.20)

        n_pts, rf_full = _align_rf(k_inj, i_inj)
        _, rf_ps_only = _align_rf(k_ps, i_ps)
        return {
            "executed": True,
            "taris_compute_s": t_taris,
            "tier3_k6_phase_mod_pi_mean_diff_rad": float(np.mean(wrapped_diff)),
            "n_k_points": n_pts,
            "tier4_mscd_ps_only_rfactors": rf_ps_only,
            "tier4_mscd_diffraction_rfactors": rf_full,
        }


def write_markdown_report(results: dict[str, Any], out_md: pathlib.Path) -> None:
    t1 = results["tier1_oracles"]
    t2 = results["tier2_same_potential_edac"]
    ms = results["tier3_4_msspec"]
    ed = results["tier3_4_edac"]
    mc = results["tier3_4_mscd"]

    lines = [
        "# Taris `v0.1.0` Validation & Multi-Code Drop-In Report",
        "",
        "## Tier 1 — Analytical & Conservation Oracles",
        f"- Complex Bessel Wronskian max rel. error (`l <= 45`): `{t1['complex_bessel_wronskian_max_rel_err']:.3e}`",
        f"- Square-well NR RK4 vs analytical max phase error: `{t1['square_well_nr_phase_max_err_rad']:.3e} rad`",
        f"- Real-XC optical-theorem unitarity (`NR`/`SR`/`SO`) max residual: `{t1['real_xc_max_unitarity_residual']:.3e}`",
        f"- `Cu 3p -> d` Cooper minimum ratio (peak / low-k dip): `{t1['cu_3p_to_d_peak_at_mid_k']:.5f} / {t1['cu_3p_to_d_cooper_dip_at_low_k']:.5f}`",
        "",
        "## Tier 2 — Same-Potential Parity (`EDAC Salvat::phases`)",
        f"- Executed: `{t2.get('executed', False)}` | Summary: `{json.dumps(t2)}`",
        "",
        "## Tier 3 & Tier 4 — Cross-Code Parity & Live Drop-In Diffraction Ablation",
        "",
        "| Target Code | Case | Tier 3 Phase / T-Mat Metric | Pendry `R_P` | `R_1` | `R_2` | Pearson `r` |",
        "|---|---|---|---|---|---|---|",
    ]
    if not ms.get("skipped"):
        rf = ms["tier4_downstream_diffraction_rfactors"]
        lines.append(
            f"| **MsSpec** (`PHAGEN` vs `Taris`) | Cu 2p @ 400 eV (`theta=0..70`) | mean `|dt|={ms['tier3_tmatrix_mean_argand_diff']:.4f}` | `{rf['R_P']:.4f}` | `{rf['R_1']:.4f}` | `{rf['R_2']:.4f}` | `{rf['pearson_r']:.4f}` |"
        )
    if ed.get("executed"):
        rf = ed["tier4_edac_diffraction_rfactors"]
        lines.append(
            f"| **EDAC** (`native MT` vs `Taris`) | Cu 2p @ 297 eV (`cu3.ms`) | live `phases` + `rmat` injection | `{rf['R_P']:.4f}` | `{rf['R_1']:.4f}` | `{rf['R_2']:.4f}` | `{rf['pearson_r']:.4f}` |"
        )
    if mc.get("executed"):
        rf_ps = mc["tier4_mscd_ps_only_rfactors"]
        rf = mc["tier4_mscd_diffraction_rfactors"]
        lines.append(
            f"| **MSCD** (`native` vs `Taris ps` + `MSCD rm`) | Cu(111)-3p ARPEFS (`k=5..12`) | mean `|d delta|={mc['tier3_k6_phase_mod_pi_mean_diff_rad']:.4f} rad` | `{rf_ps['R_P']:.4f}` | `{rf_ps['R_1']:.4f}` | `{rf_ps['R_2']:.4f}` | `{rf_ps['pearson_r']:.4f}` |"
        )
        lines.append(
            f"| **MSCD** (`native` vs full `Taris ps`+`rm`) | Cu(111)-3p ARPEFS (`k=5..12`) | core-hole relaxed `0..R_MT` | `{rf['R_P']:.4f}` | `{rf['R_1']:.4f}` | `{rf['R_2']:.4f}` | `{rf['pearson_r']:.4f}` |"
        )
    lines.append("")
    out_md.write_text("\n".join(lines), encoding="utf-8")


def main() -> None:
    results = {
        "taris_version": taris.__version__,
        "tier1_oracles": tier1_analytical_oracles(),
        "tier2_same_potential_edac": tier2_same_potential_vs_edac_salvat(),
        "tier3_4_msspec": tier3_and_tier4_msspec(),
        "tier3_4_edac": tier3_and_tier4_edac(),
        "tier3_4_mscd": tier3_and_tier4_mscd(),
    }
    bench_dir = REPO_ROOT / "benchmarks"
    bench_dir.mkdir(parents=True, exist_ok=True)
    json_path = bench_dir / "v010_validation_results.json"
    md_path = bench_dir / "v010_validation_report.md"
    json_path.write_text(json.dumps(results, indent=2), encoding="utf-8")
    write_markdown_report(results, md_path)
    print(md_path.read_text(encoding="utf-8"))


if __name__ == "__main__":
    main()
