"""Comprehensive verification of Taris v0.1.4 parameters, ASE surface toolkit, caching, descriptors, and HDF5/NOMAD I/O."""

from __future__ import annotations

import pathlib
import tempfile
import unittest

import numpy as np

import taris
from taris import (
    CacheConfig,
    Calculator,
    Cluster,
    CoreHole,
    EV_TO_RY,
    TarisCache,
    TarisConfig,
    extract_descriptors,
    gpu_available,
    io,
    solve_atom,
    surface,
)


class TestV014Ecosystem(unittest.TestCase):
    def test_fractional_core_hole_atomic_and_cluster(self) -> None:
        cache = TarisCache()
        gs = solve_atom("Cu", core_hole="2p", core_hole_fraction=0.0, charge_relaxation=True, cache=cache)
        half = solve_atom("Cu", core_hole="2p", core_hole_fraction=0.5, charge_relaxation=True, cache=cache)
        full = solve_atom("Cu", core_hole="2p", core_hole_fraction=1.0, charge_relaxation=True, cache=cache)
        # Repeat hit should register in L1 SCF cache
        full2 = solve_atom("Cu", core_hole="2p", core_hole_fraction=1.0, charge_relaxation=True, cache=cache)
        self.assertGreaterEqual(cache.stats()["hits_l1"], 1)
        self.assertEqual(cache.stats()["l1_entries"], 3)
        self.assertTrue(full2.converged)

        def eig_2p32(atom):
            for o in atom.orbitals:
                if o.n == 2 and o.l == 1 and o.kappa == -2:
                    return o.eigenvalue_ry
            raise AssertionError("2p3/2 missing")

        # Monotonic core-level deepening with increasing fractional core hole
        self.assertGreater(eig_2p32(gs), eig_2p32(half))
        self.assertGreater(eig_2p32(half), eig_2p32(full))

        with self.assertRaises(RuntimeError):
            solve_atom("Cu", core_hole="2p", core_hole_fraction=1.25)

        cu = taris.make_fcc_cluster("Cu", 3.615, 3.8, core_hole_label="2p")
        calc = Calculator(spectroscopy="PED", xc="hl", relativity="sr", cache=False)
        res_half = calc.calculate(cu, [200.0], level="2p", core_hole_fraction=0.5)
        res_full = calc.calculate(cu, [200.0], level="2p", core_hole_fraction=1.0)
        self.assertGreater(
            np.max(np.abs(res_half.tmatrix.get_t(0, 0) - res_full.tmatrix.get_t(0, 0))),
            1e-3,
        )

    def test_muffin_tin_modes_overlaps_and_prototypes(self) -> None:
        cu = taris.make_fcc_cluster("Cu", 3.615, 3.8, core_hole_label="2p")
        mt_ov0 = taris.build_muffintin(cu, mt_mode="overlap", radius_overlapping=0.0)
        mt_norm = taris.build_muffintin(cu, mt_mode="norman", radius_overlapping=0.0)
        mt_touch = taris.build_muffintin(cu, mt_mode="touching", radius_overlapping=0.12)
        mt_afolp = taris.build_muffintin(cu, mt_mode="afolp")
        # Touching ignores radius_overlapping; overlap(0.0) == touching; AFOLP expands smoothly beyond Norman touching
        self.assertAlmostEqual(mt_ov0.prototypes[0].r_mt_bohr, mt_touch.prototypes[0].r_mt_bohr, places=10)
        self.assertGreater(mt_afolp.prototypes[0].r_mt_bohr, mt_norm.prototypes[0].r_mt_bohr * 1.05)

        # Site-by-site without prototype deduplication
        mt_full = taris.build_muffintin(cu, use_prototypes=False)
        self.assertEqual(mt_full.n_prototypes, cu.n_atoms)

        # Heteronuclear MgO: equal-overlap mode scales 1:1.12; Norman mode partitions Mg-O bond unequally with r_Mg + r_O == d_NN
        a = 4.212
        pts = np.array([[0.0, 0.0, 0.0], [0.5 * a, 0.0, 0.0], [0.0, 0.5 * a, 0.0], [0.5 * a, 0.5 * a, 0.0]])
        mgo = Cluster(symbols=["Mg", "O", "O", "Mg"], positions_angstrom=pts, absorber_index=0)
        mt_el = taris.build_muffintin(mgo, mt_mode="overlap", element_overlaps={"Mg": 0.0, "O": 0.12})
        rmt_mg = mt_el.prototypes[int(mt_el.atom_to_proto[0])].r_mt_bohr
        rmt_o = mt_el.prototypes[int(mt_el.atom_to_proto[1])].r_mt_bohr
        self.assertAlmostEqual(rmt_o / rmt_mg, 1.12, places=6)

        mt_mgo_norm = taris.build_muffintin(mgo, mt_mode="norman", radius_overlapping=0.0)
        rn_mg = mt_mgo_norm.prototypes[int(mt_mgo_norm.atom_to_proto[0])].r_mt_bohr
        rn_o = mt_mgo_norm.prototypes[int(mt_mgo_norm.atom_to_proto[1])].r_mt_bohr
        d_mgo_bohr = (0.5 * a) / taris.BOHR_TO_ANGSTROM
        self.assertNotAlmostEqual(rn_mg, rn_o, places=3)
        self.assertAlmostEqual(rn_mg + rn_o, d_mgo_bohr, places=8)

    def test_v0_shift_real_phases_s02_cpu_and_gpu(self) -> None:
        cu = taris.make_fcc_cluster("Cu", 3.615, 3.8, core_hole_label="2p")
        energies = [100.0, 300.0]

        c_base = Calculator(spectroscopy="XAS", xc="hl", gamma_ev=1.5, relativity="so", cache=False)
        c_shift = Calculator(
            spectroscopy="XAS", xc="hl", gamma_ev=1.5, relativity="so",
            v0_shift_ev=5.0, real_phases_only=True, s02=0.81, cache=False,
        )
        r_base = c_base.calculate(cu, energies, level="2p")
        r_shift = c_shift.calculate(cu, energies, level="2p")

        # Rigid V0 shift matches exact eV -> Ry offset
        dv0 = r_shift.tmatrix.v0_ry - r_base.tmatrix.v0_ry
        self.assertTrue(np.allclose(np.real(dv0), 5.0 * EV_TO_RY, atol=1e-12))

        # real_phases_only zeroes Im(delta) -> optical unitarity Im(t) == |t|^2
        self.assertLess(float(r_shift.telemetry["max_unitarity_err"]), 1e-12)
        for ie in range(len(energies)):
            ent = r_shift.tmatrix.table[ie][0]
            self.assertTrue(np.allclose(np.imag(ent.delta), 0.0, atol=1e-12))

        # s02 = 0.81 scales E1/E2 radial dipole amplitudes by sqrt(0.81) = 0.9 vs s02=1.0
        c_nos02 = Calculator(
            spectroscopy="XAS", xc="hl", gamma_ev=1.5, relativity="so",
            v0_shift_ev=5.0, real_phases_only=True, s02=1.0, cache=False,
        )
        r_nos02 = c_nos02.calculate(cu, energies, level="2p")
        self.assertTrue(np.allclose(r_shift.radial.e1, 0.9 * r_nos02.radial.e1, atol=1e-12))
        self.assertAlmostEqual(r_shift.radial.s02, 0.81, places=12)

        if gpu_available():
            c_gpu64 = Calculator(
                spectroscopy="XAS", xc="hl", gamma_ev=1.5, relativity="so",
                v0_shift_ev=5.0, real_phases_only=True,
                backend="gpu", precision="fp64", cache=False,
            )
            r_gpu64 = c_gpu64.calculate(cu, energies, level="2p")
            self.assertEqual(r_gpu64.telemetry["cont_backend_used"], "gpu")
            self.assertLess(float(r_gpu64.telemetry["max_unitarity_err"]), 1e-12)
            self.assertTrue(np.allclose(r_gpu64.tmatrix.get_t(0, 0), r_nos02.tmatrix.get_t(0, 0), atol=1e-6))

            c_gpu = Calculator(
                spectroscopy="XAS", xc="hl", gamma_ev=1.5, relativity="so",
                v0_shift_ev=5.0, real_phases_only=True, l_promote_cutoff=10,
                backend="gpu", precision="mixed", cache=False,
            )
            r_gpu = c_gpu.calculate(cu, energies, level="2p")
            self.assertEqual(r_gpu.telemetry["cont_backend_used"], "gpu")
            self.assertGreater(int(r_gpu.telemetry["promoted_l_count"]), 0)
            self.assertLess(float(r_gpu.telemetry["max_unitarity_err"]), 1e-12)
            self.assertTrue(np.allclose(r_gpu.tmatrix.v0_ry, r_nos02.tmatrix.v0_ry, atol=1e-10))
            self.assertTrue(np.allclose(r_gpu.tmatrix.get_t(0, 0), r_nos02.tmatrix.get_t(0, 0), atol=1e-3))

    def test_config_presets_json_and_three_level_cache(self) -> None:
        cfg = TarisConfig.for_leed(imfp="tpp2m")
        with tempfile.TemporaryDirectory() as tmp:
            cfg_path = pathlib.Path(tmp) / "leed_cfg.json"
            cfg.to_json(cfg_path)
            cfg2 = TarisConfig.from_json(cfg_path)
            self.assertEqual(cfg.to_dict(), cfg2.to_dict())

            cache = TarisCache(CacheConfig(scf_cache=True, mt_cache_mb=64, disk_dir=tmp, disk_max_mb=128))
            calc = Calculator.from_config(cfg2, cache=cache)
            cu = taris.make_fcc_cluster("Cu", 3.615, 3.8, core_hole_label="2p")

            r1 = calc.calculate(cu, [100.0, 200.0])
            self.assertIsNone(r1.radial)
            self.assertEqual(r1.telemetry["cache_hit"], "none")

            # New energy grid on same cluster hits L2 Muffin-Tin RAM cache
            r2 = calc.calculate(cu, [150.0, 250.0])
            self.assertEqual(r2.telemetry["cache_hit"], "l2_mt")
            self.assertEqual(cache.stats()["hits_l2"], 1)

            # Repeat exact run hits L3 compressed .npz disk cache
            r1_disk = calc.calculate(cu, [100.0, 200.0])
            self.assertEqual(r1_disk.telemetry["cache_hit"], "l3_disk")
            self.assertEqual(cache.stats()["hits_l3"], 1)
            self.assertTrue(np.allclose(r1_disk.tmatrix.get_t(0, 0), r1.tmatrix.get_t(0, 0), atol=1e-13))
            cache.clear()
            self.assertEqual(cache.stats()["l3_entries"], 0)

    def test_ase_surface_hemisphere_defects_and_adsorbates(self) -> None:
        slab = surface.make_surface_slab("Cu", facet=(1, 1, 1), layers=5, a=3.615, vacuum=12.0)

        # Surface absorber on FCC(111): 9 nearest neighbors (6 in-plane + 3 in layer 2)
        surf_atoms = surface.carve_surface_cluster(slab, radius=5.5, shape="hemisphere", absorber="surface", core_hole="2p")
        pos_s = surf_atoms.get_positions()
        dists_s = np.linalg.norm(pos_s[1:], axis=1)
        self.assertEqual(int(np.sum(dists_s < 2.8)), 9)
        self.assertEqual(int(surf_atoms.info["taris_absorber_index"]), 0)

        # Subsurface absorber on FCC(111): 12 nearest neighbors (layer 1 forward-focusing cap preserved!)
        sub_atoms = surface.carve_surface_cluster(slab, radius=5.5, shape="hemisphere", absorber="subsurface", core_hole="2p")
        pos_sub = sub_atoms.get_positions()
        dists_sub = np.linalg.norm(pos_sub[1:], axis=1)
        self.assertEqual(int(np.sum(dists_sub < 2.8)), 12)
        self.assertTrue(np.any(pos_sub[:, 2] > 1.5))

        # Defects & layer relaxation
        vac = surface.add_vacancy(sub_atoms, target="nearest_neighbor")
        self.assertEqual(len(vac), len(sub_atoms) - 1)
        doped = surface.add_substitutional(sub_atoms, "Pd", target="nearest_neighbor")
        self.assertIn("Pd", doped.get_chemical_symbols())
        inter = surface.add_interstitial(sub_atoms, "C")
        self.assertEqual(len(inter), len(sub_atoms) + 1)
        relaxed = surface.relax_layer(slab, layer=1, dz_angstrom=-0.12)
        top_before = float(np.max(slab.get_positions()[:, 2]))
        top_after = float(np.max(relaxed.get_positions()[:, 2]))
        self.assertAlmostEqual(top_before - top_after, 0.12, places=10)

        # Adsorbate placement + height translation + direct ASE hand-off to Calculator
        ads_slab = surface.place_adsorbate(slab, "O", site="fcc", height_angstrom=1.85, absorber_on_adsorbate=True)
        ads_cluster_atoms = surface.carve_surface_cluster(
            ads_slab, radius=5.0, shape="hemisphere", absorber="adsorbate", absorber_symbol="O", core_hole="1s"
        )
        moved = surface.move_adsorbate(ads_cluster_atoms, dz=0.15)
        self.assertAlmostEqual(float(moved.get_positions()[0, 2] - ads_cluster_atoms.get_positions()[0, 2]), 0.15, places=10)

        calc = Calculator.from_config(TarisConfig.for_ped(level="1s"))
        res_ase = calc.calculate(ads_cluster_atoms, [300.0])
        self.assertEqual(res_ase.cluster.symbols[0], "O")
        self.assertIsNotNone(res_ase.radial)

        # Flat-top (001) hemisphere invariant for semiconductor surface PED (also verifies conventional cubic hkl)
        si_slab = surface.make_surface_slab("Si", facet=(0, 0, 1), layers=6, a=5.431, crystalstructure="diamond", vacuum=12.0)
        si_hemi = surface.carve_surface_cluster(
            si_slab, radius=5.8, shape="hemisphere", absorber="subsurface", core_hole="2p"
        )
        pos_si = si_hemi.get_positions()
        z_surf = float(si_hemi.info["taris_z_surf_angstrom"])
        self.assertEqual(tuple(si_hemi.info["taris_facet"]), (0, 0, 1))
        self.assertAlmostEqual(z_surf, 5.431 / 4.0, places=3)  # exact Si(001) interlayer spacing a/4
        self.assertTrue(np.all(pos_si[:, 2] <= z_surf + 1e-6))
        top_mask = np.abs(pos_si[:, 2] - z_surf) < 0.05
        self.assertGreaterEqual(int(np.sum(top_mask)), 4)
        hemi_center = np.array([0.0, 0.0, z_surf])
        self.assertTrue(np.all(np.linalg.norm(pos_si - hemi_center[None, :], axis=1) <= 5.8 + 1e-6))
        # Wide flat top layer must be at least as wide laterally as any deeper layer
        top_rho_max = float(np.max(np.linalg.norm(pos_si[top_mask, :2], axis=1)))
        deep_mask = pos_si[:, 2] < z_surf - 2.0
        self.assertTrue(np.any(deep_mask))
        deep_rho_max = float(np.max(np.linalg.norm(pos_si[deep_mask, :2], axis=1)))
        self.assertGreaterEqual(top_rho_max, deep_rho_max - 1e-6)

    def test_descriptors_rotation_invariance_hdf5_nomad_and_trajectory(self) -> None:
        slab = surface.make_surface_slab("Cu", facet=(1, 1, 1), layers=4, a=3.615)
        atoms1 = surface.carve_surface_cluster(slab, radius=4.5, shape="hemisphere", absorber="subsurface")
        cl1 = Cluster.from_ase(atoms1, core_hole_label="2p")

        # Arbitrary SO(3) rotation around an oblique axis must preserve Steinhardt q4/q6 and RDF descriptors
        theta = 0.73
        ax = np.array([1.0, 2.0, -0.5])
        ax /= np.linalg.norm(ax)
        K = np.array([[0, -ax[2], ax[1]], [ax[2], 0, -ax[0]], [-ax[1], ax[0], 0]])
        rot = np.eye(3) + np.sin(theta) * K + (1.0 - np.cos(theta)) * (K @ K)
        cl_rot = Cluster(
            symbols=cl1.symbols,
            positions_angstrom=cl1.positions_angstrom @ rot.T,
            absorber_index=cl1.absorber_index,
            core_hole_labels=cl1.core_hole_labels,
        )
        d1 = extract_descriptors(cl1)["by_name"]
        d2 = extract_descriptors(cl_rot)["by_name"]
        self.assertAlmostEqual(d1["steinhardt_q4"], d2["steinhardt_q4"], places=11)
        self.assertAlmostEqual(d1["steinhardt_q6"], d2["steinhardt_q6"], places=11)
        self.assertAlmostEqual(d1["z_rdf_bin_2"], d2["z_rdf_bin_2"], places=11)

        # Full HDF5 + NOMAD JSON + calculate_trajectory DatasetWriter pipeline
        calc = Calculator.from_config(TarisConfig.for_ped(level="2p", s02=0.9) if False else TarisConfig.for_xas(level="2p", s02=0.9))
        frames = [surface.relax_layer(atoms1, layer=1, dz_angstrom=dz) for dz in (0.0, -0.05, 0.05)]
        with tempfile.TemporaryDirectory() as tmp:
            ds_path = pathlib.Path(tmp) / "campaign.h5"
            res_list = calc.calculate_trajectory(frames, [150.0, 400.0], hdf5_dataset_path=ds_path)
            self.assertEqual(len(res_list), 3)

            single_h5 = pathlib.Path(tmp) / "single.h5"
            res_list[0].to_hdf5(single_h5)
            reloaded = io.hdf5.load_hdf5(single_h5)
            self.assertTrue(np.allclose(reloaded.tmatrix.get_t(0, 0), res_list[0].tmatrix.get_t(0, 0), atol=1e-13))
            self.assertTrue(np.allclose(reloaded.radial.e1, res_list[0].radial.e1, atol=1e-13))
            self.assertAlmostEqual(reloaded.radial.s02, 0.9, places=12)

            nomad_path = pathlib.Path(tmp) / "nomad_archive.json"
            nomad = res_list[0].export_nomad(nomad_path)
            self.assertEqual(nomad["schema"], "nomad.metainfo.archive/v1")
            self.assertIn("steinhardt_q6", nomad["ml_descriptors"])

            import h5py
            with h5py.File(ds_path, "r") as hf:
                self.assertEqual(int(hf.attrs["n_runs"]), 3)
                self.assertEqual(hf["ml/feature_matrix"].shape[0], 3)

    def test_empty_spheres_z0_cpu_and_gpu_parity(self) -> None:
        from ase.build import bulk

        self.assertEqual(taris.atomic_z_from_symbol("X"), 0)
        self.assertEqual(taris.atomic_z_from_symbol("Vc"), 0)
        self.assertEqual(taris.atomic_symbol_from_z(0), "X")
        es_at = solve_atom("X")
        self.assertTrue(es_at.converged)
        self.assertEqual(es_at.total_electrons, 0.0)
        with self.assertRaises(RuntimeError):
            solve_atom("X", core_hole="1s")

        si_bulk = bulk("Si", "diamond", a=5.431, cubic=True).repeat((3, 3, 3))
        cl_si = surface.carve_surface_cluster(si_bulk, radius=5.4, shape="sphere", absorber="bulk", core_hole="2p", as_cluster=True)
        cl_es = surface.add_empty_spheres(cl_si, r_min=0.95, es_overlap=0.05, at_overlap=0.0, max_empty_spheres=10)
        self.assertEqual(int(np.sum(cl_es.atomic_numbers == 0)), 10)

        # Pass-1 real-atom radii MUST remain identical after adding empty spheres
        mt_base = taris.build_muffintin(cl_si, xc="hl")
        mt_es = taris.build_muffintin(cl_es, xc="hl")
        rmt_si_base = mt_base.prototypes[int(mt_base.atom_to_proto[0])].r_mt_bohr
        rmt_si_es = mt_es.prototypes[int(mt_es.atom_to_proto[0])].r_mt_bohr
        self.assertAlmostEqual(rmt_si_base, rmt_si_es, places=11)

        # Check Z=0 scatterer emits non-trivial t_l, and verify descriptors ignore Z=0 in CN/Steinhardt
        d_base = extract_descriptors(cl_si)["by_name"]
        d_es = extract_descriptors(cl_es)["by_name"]
        self.assertEqual(int(d_base["cn_shell1"]), int(d_es["cn_shell1"]))
        self.assertAlmostEqual(d_base["steinhardt_q4"], d_es["steinhardt_q4"], places=11)
        self.assertEqual(int(d_es["n_empty_spheres"]), 10)

        for rel in ("nr", "sr", "so"):
            c_cpu = Calculator(xc="hl", relativity=rel, real_phases_only=True, backend="cpu", precision="fp64", cache=False)
            r_cpu = c_cpu.calculate(cl_es, [100.0], level="2p")
            self.assertLess(float(r_cpu.telemetry["max_unitarity_err"]), 1e-12)
            es_proto = next(ip for ip, p in enumerate(r_cpu.muffintin.prototypes) if p.z == 0)
            self.assertGreater(float(np.max(np.abs(r_cpu.tmatrix.get_t(0, es_proto)))), 1e-3)
            if gpu_available():
                c_gpu = Calculator(xc="hl", relativity=rel, real_phases_only=True, backend="gpu", precision="fp64", cache=False)
                r_gpu = c_gpu.calculate(cl_es, [100.0], level="2p")
                self.assertEqual(r_gpu.telemetry["cont_backend_used"], "gpu")
                t_c = r_cpu.tmatrix.get_t(0, es_proto)
                t_g = r_gpu.tmatrix.get_t(0, es_proto)
                n_cmp = min(t_c.size, t_g.size)
                self.assertTrue(np.allclose(t_c[:n_cmp], t_g[:n_cmp], atol=1e-6))

    def test_voronoi_and_bayesian_optimization_modes(self) -> None:
        from ase.build import bulk

        si_bulk = bulk("Si", "diamond", a=5.431, cubic=True).repeat((3, 3, 3))
        cl_si = surface.carve_surface_cluster(si_bulk, radius=5.6, shape="sphere", absorber="bulk", core_hole="2p", as_cluster=True)
        _, c_rad = surface.find_void_candidates(cl_si)
        self.assertGreater(c_rad.size, 4)
        self.assertAlmostEqual(float(c_rad[0]), 1.176, delta=0.05)

        # Mode A: first-principles 3D muffin-tin error drops and adds ES on open diamond Si
        opt_si = taris.optimize_empty_spheres(cl_si, level="2p", max_empty_spheres=14, n_init=6, n_iter=8)
        self.assertGreater(opt_si.best_metrics["n_es"], 0)
        self.assertLess(opt_si.best_loss, opt_si.baseline_loss)

        # Mode A control: close-packed FCC Cu stays at n_es == 0
        cl_cu = taris.make_fcc_cluster("Cu", 3.615, 3.8, core_hole_label="2p")
        opt_cu = taris.optimize_empty_spheres(cl_cu, level="2p", max_empty_spheres=12, n_init=6, n_iter=8)
        self.assertEqual(int(opt_cu.best_metrics["n_es"]), 0)

        # Mode B: downstream callback BO optimizing (r_min, es_overlap, at_overlap, v0_shift_ev)
        def _target_cb(aug_cl, params, res):
            return (
                ((params["at_overlap"] - 0.08) / 0.04) ** 2
                + ((params["v0_shift_ev"] - 1.5) / 2.0) ** 2
                + ((params["r_min"] - 0.9) / 0.3) ** 2
            )

        opt_cb = taris.optimize_empty_spheres(
            cl_si,
            level="2p",
            energies_ev=[100.0],
            n_init=6,
            n_iter=12,
            callback=_target_cb,
        )
        self.assertLess(opt_cb.best_loss, opt_cb.baseline_loss)
        self.assertLess(opt_cb.best_loss, 1.5)
        self.assertAlmostEqual(opt_cb.best_params["at_overlap"], 0.08, delta=0.06)

    def test_cluster_io_and_viz_enable_disable(self) -> None:
        from ase.build import bulk
        import os

        b = bulk("Si", "diamond", a=5.431, cubic=True)
        cl = taris.surface.carve_surface_cluster(
            b.repeat((3, 3, 3)),
            radius=4.5,
            shape="sphere",
            absorber="bulk",
            core_hole="2p",
            as_cluster=True,
        )
        cl_es = taris.surface.add_empty_spheres(cl, r_min=0.7, max_empty_spheres=6)

        # to_ase + summary
        atoms = cl_es.to_ase()
        self.assertEqual(len(atoms), cl_es.n_atoms)
        summ = cl_es.summary()
        self.assertIn("empty spheres", summ)
        self.assertIn("2p", summ)

        with tempfile.TemporaryDirectory() as td:
            dp = pathlib.Path(td)
            # Lossless JSON & ASE extxyz save / load round-trips
            for ext in ("json", "extxyz"):
                fpath = cl_es.save(dp / f"si_es.{ext}")
                self.assertTrue(fpath.exists() and fpath.stat().st_size > 50)
                cl_rt = taris.Cluster.from_file(fpath)
                self.assertEqual(cl_rt.symbols, cl_es.symbols)
                self.assertEqual(cl_rt.absorber_index, cl_es.absorber_index)
                np.testing.assert_allclose(cl_rt.positions_angstrom, cl_es.positions_angstrom, atol=1e-5)
                np.testing.assert_allclose(cl_rt.overlap_override, cl_es.overlap_override, atol=1e-5)

            # Global, context-manager, env, and per-call enable/disable switches
            try:
                taris.viz.disable()
                self.assertFalse(taris.viz.is_enabled())
                self.assertIsNone(cl_es.view(backend="matplotlib"))

                taris.viz.enable()
                self.assertTrue(taris.viz.is_enabled())
                with taris.viz.disabled():
                    self.assertFalse(taris.viz.is_enabled())
                    self.assertIsNone(cl_es.view(backend="matplotlib"))
                self.assertTrue(taris.viz.is_enabled())

                taris.viz.reset()
                old_env = os.environ.get("TARIS_NO_VIZ")
                os.environ["TARIS_NO_VIZ"] = "1"
                try:
                    self.assertFalse(taris.viz.is_enabled())
                    self.assertIsNone(cl_es.view(backend="matplotlib"))
                finally:
                    if old_env is None:
                        os.environ.pop("TARIS_NO_VIZ", None)
                    else:
                        os.environ["TARIS_NO_VIZ"] = old_env

                self.assertIsNone(cl_es.view(backend="matplotlib", enabled=False))

                # Static ray-traced multi-view plot, POV-Ray export, HTML viewer, and quick-plots
                rgb = taris.viz.render_cluster_image(
                    cl_es, view="3d", size=240, ssaa=1, style="ball_and_stick", show_polyhedron=True
                )
                self.assertEqual(rgb.shape, (240, 240, 3))
                self.assertTrue(np.ptp(rgb) > 100)

                p_pov = cl_es.export_povray(dp / "si_es.pov")
                self.assertTrue(p_pov.exists() and "sphere {" in p_pov.read_text(encoding="utf-8"))

                p_img = dp / "si_views.png"
                fig, axes = cl_es.plot(save_path=p_img, color_by="layer", show_mt_spheres=True, render_size=280)
                self.assertEqual(len(axes), 3)
                self.assertTrue(p_img.exists() and p_img.stat().st_size > 5000)

                p_html = cl_es.view(backend="html", save_html=dp / "si_3d.html", open_browser=False)
                self.assertIsNotNone(p_html)
                html_txt = pathlib.Path(p_html).read_text(encoding="utf-8")
                self.assertIn("Taris 3D Studio Viewer", html_txt)
                self.assertIn('"es": true', html_txt)

                res = taris.Calculator(
                    spectroscopy="PED", xc="hl", relativity="sr", visualize=False, cache=False
                ).calculate(cl_es, kinetic_energy=[60.0, 120.0], level="2p", show_cluster=False)
                p_pot = dp / "pot.png"
                p_tm = dp / "tm.png"
                res.plot_potentials(save_path=p_pot)
                res.plot_tmatrix(save_path=p_tm)
                self.assertTrue(p_pot.exists() and p_pot.stat().st_size > 5000)
                self.assertTrue(p_tm.exists() and p_tm.stat().st_size > 5000)

                opt = taris.optimize_empty_spheres(cl, level="2p", max_empty_spheres=8, n_init=4, n_iter=4)
                p_bo = dp / "bo.png"
                opt.plot(save_path=p_bo)
                self.assertTrue(p_bo.exists() and p_bo.stat().st_size > 5000)
            finally:
                taris.viz.reset()


if __name__ == "__main__":
    unittest.main()
