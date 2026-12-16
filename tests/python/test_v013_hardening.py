"""Comprehensive v0.1.3 hardening tests: full Z=1..103 SCF sweep, invariances, edge cases,
negative input guards, IMFP+SO/real-XC/E2 combinations, and repeated-call memory stability.
"""

from __future__ import annotations

import math
import os
import pathlib
import subprocess
import sys
import unittest

import numpy as np

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT / "python"))

import taris  # noqa: E402


def _loggrid_integral(r: np.ndarray, y: np.ndarray) -> float:
    n = r.size
    h = math.log(float(r[-1] / r[0])) / float(n - 1)
    w = np.ones(n, dtype=np.float64)
    w[0] = w[-1] = 3.0 / 8.0
    w[1] = w[-2] = 7.0 / 6.0
    w[2] = w[-3] = 23.0 / 24.0
    return float(np.sum(w * h * r * y))


def _mgo_cluster(radius: float = 3.5) -> taris.Cluster:
    a = 4.212
    h = 0.5 * a
    coords = []
    syms = []
    max_n = int(math.ceil(radius / h)) + 1
    for ix in range(-max_n, max_n + 1):
        for iy in range(-max_n, max_n + 1):
            for iz in range(-max_n, max_n + 1):
                p = np.array([ix * h, iy * h, iz * h], dtype=np.float64)
                if float(np.linalg.norm(p)) <= radius + 1e-6:
                    syms.append("O" if (ix + iy + iz) % 2 == 0 else "Mg")
                    coords.append(p)
    pos = np.asarray(coords, dtype=np.float64)
    origin_idx = int(np.argmin(np.linalg.norm(pos, axis=1)))
    holes: list[str | None] = [None] * len(syms)
    holes[origin_idx] = "1s"
    return taris.Cluster(
        symbols=syms,
        positions_angstrom=pos,
        absorber_index=origin_idx,
        core_hole_labels=holes,
    )


class TestHardeningV013(unittest.TestCase):
    def test_full_periodic_table_z1_to_z103_dirac_scf(self) -> None:
        for z in range(1, 104):
            at = taris.solve_atom(z, relativistic=True)
            self.assertTrue(
                at.converged,
                f"Z={z} ({at.symbol}) Dirac SCF failed to converge (res={at.max_dv_residual})",
            )
            self.assertTrue(np.all(np.isfinite(at.rho_rad)), f"Z={z} non-finite rho_rad")
            q_tot = _loggrid_integral(at.r, at.rho_rad)
            self.assertAlmostEqual(q_tot, float(z), delta=1e-3, msg=f"Z={z} charge mismatch: {q_tot}")
            for orb in at.orbitals:
                norm = _loggrid_integral(at.r, orb.p ** 2 + orb.q ** 2)
                self.assertAlmostEqual(
                    norm, 1.0, delta=1e-4, msg=f"Z={z} ({orb.n},{orb.l},{orb.kappa}) norm={norm}"
                )

    def test_rigid_rotation_translation_and_permutation_invariance(self) -> None:
        cl = _mgo_cluster(radius=3.5)
        calc = taris.Calculator(spectroscopy="PED", xc="hl", relativity="sr", lmax_mode="imposed", imposed_lmax=12)
        res0 = calc.calculate(cl, kinetic_energy=[120.0, 450.0], level="1s")
        abs_p0 = int(res0.muffintin.atom_to_proto[res0.cluster.absorber_index])

        # Arbitrary SO(3) rotation via QR + large rigid translation
        a_mat = np.array([[1.2, -0.7, 0.5], [0.4, 1.5, -0.9], [-0.8, 0.3, 1.1]], dtype=np.float64)
        q_mat, _ = np.linalg.qr(a_mat)
        if np.linalg.det(q_mat) < 0.0:
            q_mat[:, 0] *= -1.0
        shift = np.array([12.3, -7.8, 4.1], dtype=np.float64)
        cl_rt = taris.Cluster(
            symbols=list(cl.symbols),
            positions_angstrom=cl.positions_angstrom @ q_mat.T + shift,
            absorber_index=cl.absorber_index,
            core_hole_labels=list(cl.core_hole_labels or []),
        )
        res_rt = calc.calculate(cl_rt, kinetic_energy=[120.0, 450.0], level="1s")
        abs_prt = int(res_rt.muffintin.atom_to_proto[res_rt.cluster.absorber_index])

        self.assertEqual(res_rt.muffintin.n_prototypes, res0.muffintin.n_prototypes)
        for ip in range(res0.muffintin.n_prototypes):
            self.assertAlmostEqual(
                res_rt.muffintin.prototypes[ip].r_mt_bohr,
                res0.muffintin.prototypes[ip].r_mt_bohr,
                delta=1e-12,
            )
        np.testing.assert_allclose(res_rt.tmatrix.v0_ry, res0.tmatrix.v0_ry, atol=1e-12)
        for ie in range(2):
            np.testing.assert_allclose(
                res_rt.tmatrix.get_t(ie, abs_prt), res0.tmatrix.get_t(ie, abs_p0), atol=1e-12
            )
        np.testing.assert_allclose(res_rt.radial.e1, res0.radial.e1, atol=1e-12)

        # Deterministic permutation of atom indices
        rng = np.random.default_rng(42)
        perm = rng.permutation(cl.n_atoms)
        inv_perm = np.empty_like(perm)
        inv_perm[perm] = np.arange(cl.n_atoms)
        cl_perm = taris.Cluster(
            symbols=[cl.symbols[i] for i in perm],
            positions_angstrom=cl.positions_angstrom[perm],
            absorber_index=int(inv_perm[cl.absorber_index]),
            core_hole_labels=[cl.core_hole_labels[i] for i in perm] if cl.core_hole_labels else None,
        )
        res_perm = calc.calculate(cl_perm, kinetic_energy=[120.0, 450.0], level="1s")
        abs_pp = int(res_perm.muffintin.atom_to_proto[res_perm.cluster.absorber_index])
        np.testing.assert_allclose(res_perm.tmatrix.v0_ry, res0.tmatrix.v0_ry, atol=1e-12)
        for ie in range(2):
            np.testing.assert_allclose(
                res_perm.tmatrix.get_t(ie, abs_pp), res0.tmatrix.get_t(ie, abs_p0), atol=1e-12
            )
        np.testing.assert_allclose(res_perm.radial.e1, res0.radial.e1, atol=1e-12)

    def test_batch_vs_single_energy_and_openmp_determinism(self) -> None:
        cl = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
        calc = taris.Calculator(xc="hl", relativity="sr", backend="cpu", precision="fp64")
        res_batch = calc.calculate(cl, kinetic_energy=[100.0, 400.0], level="2p")
        res_e0 = calc.calculate(cl, kinetic_energy=[100.0], level="2p")
        res_e1 = calc.calculate(cl, kinetic_energy=[400.0], level="2p")

        np.testing.assert_allclose(res_batch.tmatrix.v0_ry[0], res_e0.tmatrix.v0_ry[0], atol=1e-13)
        np.testing.assert_allclose(res_batch.tmatrix.v0_ry[1], res_e1.tmatrix.v0_ry[0], atol=1e-13)
        np.testing.assert_allclose(res_batch.tmatrix.get_t(0, 0), res_e0.tmatrix.get_t(0, 0), atol=1e-13)
        np.testing.assert_allclose(res_batch.tmatrix.get_t(1, 0), res_e1.tmatrix.get_t(0, 0), atol=1e-13)
        np.testing.assert_allclose(res_batch.radial.e1[0], res_e0.radial.e1[0], atol=1e-13)
        np.testing.assert_allclose(res_batch.radial.e1[1], res_e1.radial.e1[0], atol=1e-13)

        # OpenMP thread-count determinism on thermally disordered Cu cluster
        script = (
            "import sys, numpy as np, taris; "
            "cl0 = taris.make_fcc_cluster('Cu', 3.615, 3.8, core_hole_label='2p'); "
            "n = cl0.n_atoms; "
            "rng = np.random.default_rng(7); "
            "pos = cl0.positions_angstrom.copy(); "
            "pos[1:] += rng.normal(0.0, 0.06, size=(n - 1, 3)); "
            "cl = taris.Cluster(cl0.symbols, pos, absorber_index=0, core_hole_labels=['2p']+[None]*(n - 1)); "
            "r = taris.Calculator(xc='hl', relativity='sr', backend='cpu').calculate(cl, [150.0, 600.0], level='2p'); "
            "np.save(sys.argv[1], np.concatenate([r.tmatrix.get_t(0,0), r.tmatrix.get_t(1,0)]))"
        )
        out1 = "/tmp/taris_omp_t1.npy"
        out4 = "/tmp/taris_omp_t4.npy"
        try:
            for n_thr, outp in (("1", out1), ("4", out4)):
                env = dict(os.environ, OMP_NUM_THREADS=n_thr, PYTHONPATH=str(REPO_ROOT / "python"))
                subprocess.run([sys.executable, "-c", script, outp], env=env, check=True)
            a1 = np.load(out1)
            a4 = np.load(out4)
            np.testing.assert_allclose(a1, a4, atol=1e-13)
        finally:
            for p in (out1, out4):
                if os.path.exists(p):
                    os.remove(p)

    def test_edge_cases_single_atom_and_extreme_energies(self) -> None:
        # Single isolated atom N=1 (zero neighbors)
        cl_1 = taris.Cluster(symbols=["Cu"], positions_angstrom=[[0.0, 0.0, 0.0]], core_hole_labels=["2p"])
        res_1 = taris.Calculator(xc="hl", relativity="sr", backend="cpu").calculate(cl_1, 200.0, level="2p")
        t_1 = res_1.tmatrix.get_t(0, 0)
        self.assertTrue(np.all(np.isfinite(t_1)))
        self.assertTrue(np.all(np.isfinite(res_1.radial.e1)))

        # Low KE (5 eV) & HAXPES high KE (3000 eV)
        cl_cu = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
        res_ext = taris.Calculator(
            xc="hl", relativity="sr", lmax_mode="true_ke", backend="cpu"
        ).calculate(cl_cu, kinetic_energy=[5.0, 3000.0], level="2p")
        for ie in (0, 1):
            t_arr = res_ext.tmatrix.get_t(ie, 0)
            self.assertGreater(t_arr.size, 3)
            self.assertTrue(np.all(np.isfinite(t_arr)))
        self.assertTrue(np.all(np.isfinite(res_ext.radial.e1)))
        self.assertTrue(np.all(np.isfinite(res_ext.radial.e2)))

    def test_negative_input_validation_guards(self) -> None:
        with self.assertRaises(ValueError):
            taris.Cluster(symbols=[], positions_angstrom=np.zeros((0, 3)))
        with self.assertRaises(ValueError):
            taris.Cluster(symbols=["Cu", "Cu"], positions_angstrom=[[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]])
        with self.assertRaises(ValueError):
            taris.Cluster(symbols=["Cu"], positions_angstrom=[[0.0, 0.0, 0.0]], absorber_index=3)
        with self.assertRaises(ValueError):
            taris.Cluster(symbols=["Cu"], positions_angstrom=[[float("nan"), 0.0, 0.0]])

        cl = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
        calc = taris.Calculator()
        for bad_e in ([], 0.0, -10.0, float("nan"), [100.0, -5.0]):
            with self.assertRaises(ValueError):
                calc.calculate(cl, kinetic_energy=bad_e, level="2p")

        with self.assertRaises(ValueError):
            taris.Calculator(xc="unknown_xc")
        with self.assertRaises(ValueError):
            taris.Calculator(backend="tpu")
        with self.assertRaises(ValueError):
            taris.Calculator(precision="int2")

        for bad_imfp in (0.0, -5.0, lambda e: np.full_like(e, np.nan)):
            with self.assertRaises(ValueError):
                taris.Calculator(imfp=bad_imfp).calculate(cl, kinetic_energy=[100.0], level="2p")

        cl_alloy = taris.Cluster(
            symbols=["Cu", "W"],
            positions_angstrom=[[0.0, 0.0, 0.0], [2.6, 0.0, 0.0]],
            core_hole_labels=["2p", None],
        )
        with self.assertRaises(ValueError):
            taris.Calculator(imfp="tpp2m").calculate(cl_alloy, kinetic_energy=[200.0], level="2p")

    def test_imfp_so_real_xc_and_haxpes_quadrupole_combinations(self) -> None:
        # Spin-orbit W 4f with imfp="tpp2m"
        cl_w = taris.make_fcc_cluster("W", 3.1652, 3.3, core_hole_label="4f")
        es = [150.0, 500.0]
        res_w_nat = taris.Calculator(relativity="so", xc="hl", lmax_mode="imposed", imposed_lmax=10).calculate(
            cl_w, kinetic_energy=es, level="4f"
        )
        res_w_tpp = taris.Calculator(
            relativity="so", xc="hl", lmax_mode="imposed", imposed_lmax=10, imfp="tpp2m"
        ).calculate(cl_w, kinetic_energy=es, level="4f")
        np.testing.assert_allclose(np.real(res_w_tpp.tmatrix.v0_ry), np.real(res_w_nat.tmatrix.v0_ry), atol=1e-12)
        rho, nv, mw, eg = taris.TPP2M_MATERIALS["W"]
        exp_w = taris.tpp2m_imfp_angstrom(es, rho_g_cm3=rho, n_valence=nv, molar_mass=mw, band_gap_ev=eg)
        np.testing.assert_allclose(res_w_tpp.tmatrix.imfp_angstrom, exp_w, rtol=1e-10, atol=1e-10)
        self.assertGreater(
            float(np.max(np.abs(res_w_tpp.tmatrix.table[1][0].t - res_w_tpp.tmatrix.table[1][0].t_minus))),
            1e-2,
        )

        # Real XC modes + imfp="tpp2m"
        cl_cu = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
        rho_c, nv_c, mw_c, eg_c = taris.TPP2M_MATERIALS["Cu"]
        exp_cu = taris.tpp2m_imfp_angstrom([200.0], rho_g_cm3=rho_c, n_valence=nv_c, molar_mass=mw_c, band_gap_ev=eg_c)
        for xc_mode in ("xalpha_real", "dirac_hara_real", "hl_real"):
            r_nat = taris.Calculator(xc=xc_mode, relativity="sr", lmax_mode="imposed", imposed_lmax=10).calculate(
                cl_cu, [200.0], level="2p"
            )
            r_tpp = taris.Calculator(
                xc=xc_mode, relativity="sr", lmax_mode="imposed", imposed_lmax=10, imfp="tpp2m"
            ).calculate(cl_cu, [200.0], level="2p")
            np.testing.assert_allclose(np.real(r_tpp.tmatrix.v0_ry), np.real(r_nat.tmatrix.v0_ry), atol=1e-12)
            np.testing.assert_allclose(r_tpp.tmatrix.imfp_angstrom, exp_cu, rtol=1e-10, atol=1e-10)

        # HAXPES E2 quadrupole + AED/EIG spectroscopies
        r_e2 = taris.Calculator(spectroscopy="PED", xc="hl", relativity="sr").calculate(
            cl_cu, [3000.0], level="2p"
        )
        self.assertTrue(np.all(np.isfinite(r_e2.radial.e2)))
        self.assertGreater(float(np.max(np.abs(r_e2.radial.e2))), 1e-6)
        for spec in ("AED", "EIG"):
            rs = taris.Calculator(spectroscopy=spec, xc="hl", relativity="sr").calculate(
                cl_cu, [300.0], level="2p"
            )
            self.assertIsNotNone(rs.radial)
            self.assertTrue(np.all(np.isfinite(rs.radial.e1)))

    def test_repeated_calls_memory_stability(self) -> None:
        def _rss_mb() -> float | None:
            if not os.path.exists("/proc/self/status"):
                return None
            with open("/proc/self/status", encoding="utf-8") as f:
                for line in f:
                    if line.startswith("VmRSS:"):
                        return float(line.split()[1]) / 1024.0
            return None

        cl = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
        calc_cpu = taris.Calculator(xc="hl", relativity="sr", backend="cpu", precision="fp64")
        for _ in range(3):
            calc_cpu.calculate(cl, [150.0, 500.0], level="2p")
        rss0 = _rss_mb()
        for _ in range(25):
            calc_cpu.calculate(cl, [150.0, 500.0], level="2p")
        rss1 = _rss_mb()
        if rss0 is not None and rss1 is not None:
            self.assertLess(rss1 - rss0, 64.0, f"Host RSS grew by {rss1 - rss0:.2f} MiB over 25 CPU calls")

        if taris.gpu_available():
            calc_gpu = taris.Calculator(xc="hl", relativity="sr", backend="gpu", precision="fp32")
            v0 = float(calc_gpu.calculate(cl, [150.0, 500.0], level="2p").telemetry["peak_vram_mb"])
            rss_g0 = _rss_mb()
            v1 = v0
            for _ in range(25):
                v1 = float(calc_gpu.calculate(cl, [150.0, 500.0], level="2p").telemetry["peak_vram_mb"])
            rss_g1 = _rss_mb()
            if rss_g0 is not None and rss_g1 is not None:
                self.assertLess(rss_g1 - rss_g0, 64.0)
            self.assertLess(v1 - v0, 32.0)


if __name__ == "__main__":
    unittest.main()
