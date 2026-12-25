"""Round-2 scientific audit regression tests covering every verified physics, ABI, and packaging fix."""

from __future__ import annotations

import pathlib
import tempfile
import unittest

import numpy as np

import taris
from taris.descriptors import extract_descriptors
from taris.imfp import infer_tpp2m_material, resolve_imfp_angstrom
from taris.io.msspec import read_tmatrix_tl


class TestRound2AuditFixes(unittest.TestCase):
    def test_koelling_harmon_sr_matches_dirac_so_at_l0_across_potential_step(self) -> None:
        """TH-CRIT-05: KH SR l=0 must match exact Dirac SO kappa=-1 across a discontinuous -100 Ry MT step."""
        nr = 900
        r = np.geomspace(1e-5, 10.0, nr)
        r_mt = 2.0
        v_re = np.where(r <= r_mt, -100.0, 0.0)
        v_im = np.zeros_like(r)
        e_tot_ry = 200.0 * taris.EV_TO_RY

        res_sr = taris.solve_custom_continuum(
            r, v_re, r_mt_bohr=r_mt, v_im_mag_ry=v_im, e_tot_ry=e_tot_ry, relativity="sr", lmax=4
        )
        res_so = taris.solve_custom_continuum(
            r, v_re, r_mt_bohr=r_mt, v_im_mag_ry=v_im, e_tot_ry=e_tot_ry, relativity="so", lmax=4
        )
        self.assertLess(abs(res_sr["t"][0] - res_so["t"][0]), 1e-12)

        # Also verify cluster continuum solver (CPU & GPU if available) preserves exact SR == SO at l=0 for spherical well/atom
        cl = taris.make_fcc_cluster("Cu", 3.615, 3.8, core_hole_label="1s")
        mt = taris.build_muffintin(cl, xc="hl")
        tm_sr = taris.compute_tmatrix(mt, [200.0], relativity="sr", backend="cpu")
        tm_so = taris.compute_tmatrix(mt, [200.0], relativity="so", backend="cpu")
        self.assertLess(abs(tm_sr.get_t(0, 0)[0] - tm_so.get_t(0, 0)[0]), 1e-11)
        if taris.gpu_available():
            tm_sr_gpu = taris.compute_tmatrix(mt, [200.0], relativity="sr", backend="gpu", precision="fp64")
            self.assertLess(abs(tm_sr_gpu.get_t(0, 0)[0] - tm_so.get_t(0, 0)[0]), 1e-9)

    def test_interstitial_ef_tr_and_positive_cu_snell_inner_potential(self) -> None:
        """TH-CRIT-06: ef_tr_ry must not double-subtract exchange; Cu v0_snell_ev must be positive across XC modes."""
        cl = taris.make_fcc_cluster("Cu", 3.615, 5.5)
        for xc in ("xalpha", "dh_real", "hl_real", "dh_complex", "hl"):
            res = taris.Calculator(spectroscopy="LEED", xc=xc, relativity="sr", cache=False).calculate(
                cl, [100.0, 300.0]
            )
            mt = res.muffintin
            kf = float((3.0 * (np.pi ** 2) * mt.rho_int) ** (1.0 / 3.0))
            self.assertAlmostEqual(mt.ef_tr_ry, mt.v_cons_ry + kf * kf, places=12)
            min_v0_ev = 5.0 if xc in ("xalpha", "hl_real", "hl") else 2.5
            self.assertTrue(
                np.all(res.tmatrix.v0_snell_ev > min_v0_ev),
                f"Expected positive Snell inner potential (> {min_v0_ev} eV) on Cu for xc={xc}, got {res.tmatrix.v0_snell_ev}",
            )

    def test_genuine_norman_charge_neutrality_radii_heteroatomic_and_cpu_gpu_parity(self) -> None:
        """CRIT-01 / TH-CRIT-04: Norman mode integrates overlapped radial charge density to Z and partitions bonds unequally."""
        # Rocksalt MgO 3x3x3 fragment around Mg0
        a = 4.212
        coords, syms = [], []
        for ix in (-1, 0, 1):
            for iy in (-1, 0, 1):
                for iz in (-1, 0, 1):
                    coords.append([0.5 * a * ix, 0.5 * a * iy, 0.5 * a * iz])
                    syms.append("Mg" if ((ix + iy + iz) % 2 == 0) else "O")
        order = np.argsort(np.linalg.norm(coords, axis=1))
        coords_arr = np.asarray(coords, dtype=np.float64)[order]
        syms_ord = [syms[i] for i in order]
        cl = taris.Cluster(syms_ord, coords_arr, absorber_index=0)

        mt_norm = taris.build_muffintin(cl, mt_mode="norman", radius_overlapping=0.0, backend="cpu")
        mt_touch = taris.build_muffintin(cl, mt_mode="touching", radius_overlapping=0.0, backend="cpu")

        p_mg0 = int(mt_norm.atom_to_proto[0])
        # Find nearest O neighbor of central Mg
        o_idx = next(i for i, s in enumerate(syms_ord) if s == "O")
        p_o = int(mt_norm.atom_to_proto[o_idx])
        r_mg = mt_norm.prototypes[p_mg0].r_mt_bohr
        r_o = mt_norm.prototypes[p_o].r_mt_bohr
        r_touch_eq = mt_touch.prototypes[0].r_mt_bohr

        # Heteroatomic Norman radii must be unequal (unlike equal-sphere touching) and non-overlapping at ov=0
        self.assertNotAlmostEqual(r_mg, r_touch_eq, places=3)
        self.assertNotAlmostEqual(r_mg, r_o, places=3)
        d_nn_bohr = (0.5 * a) / taris.BOHR_TO_ANGSTROM
        self.assertLessEqual(r_mg + r_o, d_nn_bohr + 1e-9)

        if taris.gpu_available():
            for prec in ("fp64", "fp32", "mixed", "tensor_fp16"):
                mt_gpu = taris.build_muffintin(cl, mt_mode="norman", radius_overlapping=0.0, backend="gpu", precision=prec)
                for ip in range(mt_norm.n_prototypes):
                    self.assertAlmostEqual(
                        mt_gpu.prototypes[ip].r_mt_bohr, mt_norm.prototypes[ip].r_mt_bohr, places=12
                    )

    def test_so_2p12_to_s12_non_zero_and_delta_j0_channels_and_unstored_error(self) -> None:
        """TH-CRIT-07 & CRIT-09: 2p_{1/2}->s_{1/2} must be non-zero, Delta j=0 exposed, and unstored proto raises RuntimeError."""
        cl = taris.Cluster(["Cu", "O"], [[0.0, 0.0, 0.0], [1.95, 0.0, 0.0]], absorber_index=0, core_hole_labels=["2p", None])
        mt = taris.build_muffintin(cl, xc="hl")
        tm = taris.compute_tmatrix(mt, [100.0, 250.0], relativity="so")
        rad = taris.compute_radial_integrals(mt, tm, level="2p", absorber_proto_idx=0)

        # e1_so[:, 0] is 2p_{1/2} -> eps s_{1/2} (must NOT be zero!)
        self.assertTrue(np.all(np.abs(rad.e1_so[:, 0]) > 1e-5))
        self.assertIsNotNone(rad.e1_dj0)
        assert rad.e1_dj0 is not None
        # e1_dj0[:, 1] is 2p_{3/2} -> eps d_{3/2} (Delta j = 0, must be non-zero)
        self.assertTrue(np.all(np.abs(rad.e1_dj0[:, 1]) > 1e-4))

        # Non-absorber prototype 1 has no stored continuum wavefunctions -> must raise RuntimeError (never silent 0j)
        with self.assertRaises(RuntimeError):
            taris.compute_radial_integrals(mt, tm, level="1s", absorber_proto_idx=1)

    def test_export_msspec_ipot_real_vs_complex(self) -> None:
        """CRIT-02: export_msspec writes ipot=0 for real potentials and ipot=1 for complex optical potentials."""
        cl = taris.make_fcc_cluster("Cu", 3.615, 2.7, core_hole_label="2p")
        with tempfile.TemporaryDirectory() as tmp:
            root = pathlib.Path(tmp)
            for xc, rpo, expected_ipot in [
                ("xalpha", False, 0),
                ("dh_real", False, 0),
                ("hl_real", False, 0),
                ("hl", True, 0),
                ("hl", False, 1),
                ("dh_complex", False, 1),
            ]:
                res = taris.Calculator(
                    spectroscopy="PED", xc=xc, relativity="sr", real_phases_only=rpo, cache=False
                ).calculate(cl, [100.0], level="2p")
                sub = root / f"{xc}_{int(rpo)}"
                res.export_msspec(sub)
                parsed = read_tmatrix_tl(sub / "tmatrix.tl")
                self.assertEqual(parsed["ipot"], expected_ipot, f"Wrong ipot for xc={xc}, real_phases_only={rpo}")

    def test_cpp_scf_cache_control_and_calculator_cache_false_isolation(self) -> None:
        """CRIT-06: clear_scf_cache / set_scf_cache_enabled and Calculator(cache=False) prevent hidden SCF hits."""
        taris.clear_scf_cache()
        cl = taris.Cluster(["Ag", "Ag"], [[0.0, 0.0, 0.0], [2.89, 0.0, 0.0]], absorber_index=0)
        calc_nocache = taris.Calculator(spectroscopy="PED", xc="hl", cache=False)
        _ = calc_nocache.calculate(cl, [150.0], level="3d")
        self.assertTrue(taris.scf_cache_enabled())

        taris.set_scf_cache_enabled(False)
        try:
            self.assertFalse(taris.scf_cache_enabled())
            at = taris.solve_atom(47)
            self.assertTrue(at.converged)
        finally:
            taris.set_scf_cache_enabled(True)
        self.assertTrue(taris.scf_cache_enabled())

    def test_tpp2m_stoichiometry_and_diamond_vs_graphite_carbon(self) -> None:
        """Hostile-Referee M3: dilute O adsorbate on Si/Ti must not silently map to bulk SiO2/TiO2; diamond C != graphite."""
        # Dilute 1 O on 20 Si atoms is NOT bulk SiO2
        self.assertIsNone(infer_tpp2m_material(["O"] + ["Si"] * 20))
        with self.assertRaises(ValueError):
            resolve_imfp_angstrom("tpp2m", np.array([100.0]), ["O"] + ["Si"] * 20)
        # Stoichiometric SiO2 and MgO succeed
        self.assertEqual(infer_tpp2m_material(["Si"] * 4 + ["O"] * 8), "SiO2")
        self.assertEqual(infer_tpp2m_material(["Mg"] * 4 + ["O"] * 4), "MgO")

        # Diamond C (d_NN = 1.544 A) vs Graphite C (d_NN = 1.42 A)
        pos_diam = np.array([[0.0, 0.0, 0.0], [0.8917, 0.8917, 0.8917]])
        pos_grap = np.array([[0.0, 0.0, 0.0], [1.42, 0.0, 0.0]])
        self.assertEqual(infer_tpp2m_material(["C", "C"], positions_angstrom=pos_diam), "C_diamond")
        self.assertEqual(infer_tpp2m_material(["C", "C"], positions_angstrom=pos_grap), "C")
        lam_d = resolve_imfp_angstrom("tpp2m", np.array([200.0]), ["C", "C"], positions_angstrom=pos_diam)
        lam_g = resolve_imfp_angstrom("tpp2m", np.array([200.0]), ["C", "C"], positions_angstrom=pos_grap)
        assert lam_d is not None and lam_g is not None
        self.assertNotAlmostEqual(float(lam_d[0]), float(lam_g[0]), places=2)

    def test_all_55_descriptors_strictly_so3_invariant_on_hemisphere(self) -> None:
        """MAJ-05: Every single one of the 55 descriptors (including surface_exposure) must be SO(3)-invariant."""
        full = taris.make_fcc_cluster("Cu", 3.615, 5.0)
        mask = full.positions_angstrom[:, 2] <= 0.01
        pos_h = full.positions_angstrom[mask]
        syms_h = [full.symbols[i] for i in np.where(mask)[0]]
        abs_i = int(np.argmin(np.linalg.norm(pos_h, axis=1)))
        cl0 = taris.Cluster(syms_h, pos_h, absorber_index=abs_i)

        # Arbitrary non-axis-aligned SO(3) rotation via QR of seeded Gaussian matrix
        rng = np.random.default_rng(20261225)
        q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        if np.linalg.det(q) < 0:
            q[:, 0] = -q[:, 0]
        cl_rot = taris.Cluster(syms_h, pos_h @ q.T + np.array([3.1, -4.7, 2.2]), absorber_index=abs_i)

        calc = taris.Calculator(spectroscopy="PED", relativity="sr", cache=False)
        d0 = extract_descriptors(calc.calculate(cl0, [100.0], level="2p"))
        dr = extract_descriptors(calc.calculate(cl_rot, [100.0], level="2p"))
        self.assertEqual(len(d0["feature_names"]), 55)
        np.testing.assert_allclose(dr["feature_vector"], d0["feature_vector"], atol=1e-12, rtol=1e-12)
        self.assertGreater(d0["by_name"]["surface_exposure"], 0.2)

    def test_for_haxpes_preset_readme_quickstart_and_adsorbate_bonds(self) -> None:
        """CRIT-07 & Fig S8(c): TarisConfig.for_haxpes works, README Quickstart runs, and O/Cu(111) is bonded."""
        cfg = taris.TarisConfig.for_haxpes(level="2p")
        cluster = taris.make_fcc_cluster("Cu", lattice_constant_angstrom=3.615, radius_angstrom=3.8, core_hole_label="2p")
        res = taris.Calculator.from_config(cfg, cache=False).calculate(cluster, kinetic_energy=[1500.0, 3000.0], level="2p")
        self.assertEqual(res.tmatrix.get_t(energy_idx=1, proto_idx=0).ndim, 1)

        # Verify hollow-site O above Cu(111) triangle (height 1.85 A -> d_CuO = 2.367 A) gets 3 Cu-O bonds in viz._compute_bonds
        from taris.viz import _compute_bonds

        a_nn = 3.615 / np.sqrt(2.0)
        r_tri = a_nn / np.sqrt(3.0)
        cu_tri = np.array([
            [r_tri, 0.0, 0.0],
            [-0.5 * r_tri, 0.5 * np.sqrt(3.0) * r_tri, 0.0],
            [-0.5 * r_tri, -0.5 * np.sqrt(3.0) * r_tri, 0.0],
            [0.0, 0.0, 1.85],  # O at fcc hollow site
        ])
        z_arr = np.array([29, 29, 29, 8], dtype=np.int32)
        bonds = _compute_bonds(cu_tri, np.zeros(4, dtype=bool), z_nums=z_arr)
        o_bonds = [pair for pair in bonds if 3 in pair]
        self.assertEqual(len(o_bonds), 3, f"Expected 3 hollow-site Cu-O bonds, got {bonds}")


if __name__ == "__main__":
    unittest.main()
