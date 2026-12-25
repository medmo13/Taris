"""Tests for the Taris <-> korringa (0.1.2) pairing upgrades."""

from __future__ import annotations

import ctypes
import ctypes.util
import json
import pathlib
import tempfile
import unittest

import numpy as np

import taris
from taris.io import korringa as io_korringa


def _find_cudart() -> ctypes.CDLL | None:
    for name in ("libcudart.so", "libcudart.so.12", "libcudart.so.11.0"):
        try:
            return ctypes.CDLL(name)
        except OSError:
            continue
    found = ctypes.util.find_library("cudart")
    if found:
        try:
            return ctypes.CDLL(found)
        except OSError:
            pass
    return None


class TestKorringaInterface(unittest.TestCase):
    def test_delta_minus_and_bulk_tmatrix_properties(self) -> None:
        cl = taris.make_fcc_cluster("W", 3.165, 13)
        energies = np.array([80.0, 200.0, 400.0], dtype=np.float64)
        res = taris.Calculator(
            spectroscopy="PED",
            xc="hl",
            relativity="so",
            lmax_mode="imposed",
            imposed_lmax=6,
        ).calculate(cl, energies, level="4f")
        tm = res.tmatrix

        self.assertTrue(tm.k_tilde_angstrom.flags.c_contiguous)
        self.assertEqual(tm.k_tilde_angstrom.dtype, np.complex128)
        self.assertTrue(tm.lmax_used.flags.c_contiguous)
        self.assertEqual(tm.lmax_used.dtype, np.int32)
        self.assertEqual(tm.lmax_used.shape, (tm.n_energies, tm.n_prototypes))
        expected_shape = (tm.n_energies, tm.n_prototypes, tm.max_l_global + 1)
        for arr in (tm.t_all, tm.t_minus_all, tm.delta_all, tm.delta_minus_all):
            self.assertTrue(arr.flags.c_contiguous)
            self.assertEqual(arr.dtype, np.complex128)
            self.assertEqual(arr.shape, expected_shape)

        # Match per-entry table and confirm non-trivial SO splitting in delta_minus
        for ie in range(tm.n_energies):
            for ip in range(tm.n_prototypes):
                ent = tm.table[ie][ip]
                lu = ent.lmax_used + 1
                self.assertEqual(int(tm.lmax_used[ie, ip]), ent.lmax_used)
                np.testing.assert_array_equal(tm.t_all[ie, ip, :lu], ent.t)
                np.testing.assert_array_equal(tm.t_minus_all[ie, ip, :lu], ent.t_minus)
                np.testing.assert_array_equal(tm.delta_all[ie, ip, :lu], ent.delta)
                np.testing.assert_array_equal(tm.delta_minus_all[ie, ip, :lu], ent.delta_minus)
        max_split = float(np.max(np.abs(tm.delta_all[:, :, 1:] - tm.delta_minus_all[:, :, 1:])))
        self.assertGreater(max_split, 0.05)

        # Optical theorem algebraic parity for j = l - 1/2 (l >= 1)
        dm = tm.delta_minus_all[:, :, 1:]
        tm_recon = np.exp(1j * dm) * np.sin(dm)
        np.testing.assert_allclose(tm.t_minus_all[:, :, 1:], tm_recon, atol=1e-13, rtol=1e-13)

        # export_edac(comp="complex") must write distinct delta+ and delta- blocks
        with tempfile.TemporaryDirectory() as tmp:
            edac_files = res.export_edac(tmp, comp="complex")
            parsed = taris.io.edac.read_phases(edac_files["proto_0"])
            self.assertEqual(parsed["mode"], "so")
            self.assertEqual(parsed["comp"], "complex")
            np.testing.assert_allclose(parsed["data"][:, 0, :], tm.delta_all[:, 0, :], atol=1e-10)
            np.testing.assert_allclose(parsed["data"][:, 1, :], tm.delta_minus_all[:, 0, :], atol=1e-10)
            self.assertGreater(float(np.max(np.abs(parsed["data"][:, 0, 1:] - parsed["data"][:, 1, 1:]))), 0.05)

    def test_v0_snell_nr_dispersion_and_cache_hdf5_roundtrip(self) -> None:
        cl = taris.make_fcc_cluster("Cu", 3.615, 13)
        energies = np.array([50.0, 150.0, 300.0], dtype=np.float64)
        with tempfile.TemporaryDirectory() as tmp:
            cache_cfg = taris.CacheConfig(scf_cache=True, mt_cache_mb=32, disk_dir=pathlib.Path(tmp) / "cache")
            calc = taris.Calculator(xc="hl", relativity="nr", cache=cache_cfg)
            res = calc.calculate(cl, energies, level="2p")
            tm = res.tmatrix

            # Exact NR identity: Re(k_eff^2) * RY_TO_EV == E_ext + V_{0,snell}(E), with physical positive inner potential on Cu
            lhs = np.real(tm.k_eff ** 2) * taris.RY_TO_EV
            rhs = tm.energies_ev + tm.v0_snell_ev
            np.testing.assert_allclose(lhs, rhs, atol=1e-11, rtol=1e-11)
            self.assertTrue(np.all(tm.v0_snell_ev > 5.0), f"Expected positive Cu Snell inner potential, got {tm.v0_snell_ev}")
            self.assertAlmostEqual(tm.v_mt0_ev, res.muffintin.v_cons_ry * taris.RY_TO_EV, places=12)

            # L3 disk cache round-trip preserves v0_snell_ev, v_mt0_ev, and bulk arrays
            res_l3 = calc.calculate(cl, energies, level="2p")
            self.assertEqual(res_l3.telemetry.get("cache_hit"), "l3_disk")
            np.testing.assert_allclose(res_l3.tmatrix.v0_snell_ev, tm.v0_snell_ev, atol=1e-13)
            self.assertAlmostEqual(res_l3.tmatrix.v_mt0_ev, tm.v_mt0_ev, places=12)
            np.testing.assert_allclose(res_l3.tmatrix.delta_minus_all, tm.delta_minus_all, atol=1e-13)

            # HDF5 round-trip preserves v0_snell_ev, v_mt0_ev, and bulk arrays
            h5_path = pathlib.Path(tmp) / "cu_nr.h5"
            res.to_hdf5(h5_path)
            res_h5 = taris.io.hdf5.load_hdf5(h5_path)
            np.testing.assert_allclose(res_h5.tmatrix.v0_snell_ev, tm.v0_snell_ev, atol=1e-13)
            self.assertAlmostEqual(res_h5.tmatrix.v_mt0_ev, tm.v_mt0_ev, places=12)
            np.testing.assert_allclose(res_h5.tmatrix.t_all, tm.t_all, atol=1e-13)

    def test_export_korringa_edac_kkr_and_leed(self) -> None:
        cl = taris.make_fcc_cluster("Cu", 3.615, 13)
        cl = taris.Cluster(
            symbols=cl.symbols,
            positions_angstrom=cl.positions_angstrom,
            absorber_index=cl.absorber_index,
            z_surf_angstrom=0.25,
            temperature_K=300.0,
            debye_temp_K=343.0,
            metadata={"source": "unit_test"},
        )
        energies = np.array([100.0, 250.0], dtype=np.float64)
        res = taris.Calculator(spectroscopy="PED", xc="hl", relativity="so").calculate(cl, energies, level="2p")
        res_leed = taris.Calculator(spectroscopy="LEED", xc="hl", relativity="sr").calculate(cl, energies)

        with tempfile.TemporaryDirectory() as tmp:
            p_edac = res.export_korringa(pathlib.Path(tmp) / "cu_edac.npz", t_convention="edac")
            p_kkr = res.export_korringa(pathlib.Path(tmp) / "cu_kkr", t_convention="kkr")
            p_leed = res_leed.export_korringa(pathlib.Path(tmp) / "cu_leed.npz")
            self.assertEqual(p_kkr.suffix, ".npz")

            b_edac = io_korringa.load_korringa(p_edac)
            b_kkr = io_korringa.load_korringa(p_kkr)
            b_leed = io_korringa.load_korringa(p_leed)

            self.assertEqual(b_edac["schema_version"], "taris.korringa_bundle/v1")
            self.assertEqual(b_edac["wave_convention"], "exp(+i*k*r)")
            self.assertEqual(b_edac["t_convention"], "edac")
            self.assertEqual(b_edac["t_units"], "dimensionless")
            self.assertEqual(b_kkr["t_convention"], "kkr")
            self.assertEqual(b_kkr["t_units"], "Angstrom")
            self.assertEqual(b_edac["e1_units"], "Bohr^(5/2)")
            self.assertEqual(b_edac["e2_units"], "Bohr^(7/2)")
            self.assertTrue(b_edac["e1_includes_phase_factor"])
            self.assertTrue(b_edac["has_radial"])
            self.assertEqual(b_edac["e1"].shape, (2, 2))
            self.assertEqual(b_edac["e2"].shape, (2, 3))

            np.testing.assert_allclose(b_edac["k_tilde_angstrom"], res.tmatrix.k_tilde_angstrom, atol=1e-14)
            np.testing.assert_allclose(b_edac["v0_snell_ev"], res.tmatrix.v0_snell_ev, atol=1e-14)
            np.testing.assert_allclose(
                b_kkr["t"],
                -b_edac["t"] / b_edac["k_tilde_angstrom"][:, None, None],
                atol=1e-13,
                rtol=1e-13,
            )
            np.testing.assert_allclose(
                b_kkr["t_minus"],
                -b_edac["t_minus"] / b_edac["k_tilde_angstrom"][:, None, None],
                atol=1e-13,
                rtol=1e-13,
            )
            self.assertAlmostEqual(b_edac["z_surf_angstrom"], 0.25)
            self.assertAlmostEqual(b_edac["temperature_K"], 300.0)
            self.assertAlmostEqual(b_edac["debye_temp_K"], 343.0)
            self.assertEqual(b_edac["metadata"], {"source": "unit_test"})

            # LEED has no core-hole radial matrix elements
            self.assertFalse(b_leed["has_radial"])
            self.assertIsNone(b_leed["level"])
            self.assertEqual(b_leed["e1"].shape, (2, 0))
            self.assertEqual(b_leed["e2"].shape, (2, 0))

            with self.assertRaises(ValueError):
                res.export_korringa(pathlib.Path(tmp) / "bad.npz", t_convention="invalid")

    def test_cluster_surface_thermal_metadata_roundtrips(self) -> None:
        # Validation guards
        pos = np.array([[0.0, 0.0, 0.0]])
        with self.assertRaises(ValueError):
            taris.Cluster(["Cu"], pos, temperature_K=-1.0)
        with self.assertRaises(ValueError):
            taris.Cluster(["Cu"], pos, debye_temp_K=0.0)

        slab = taris.surface.make_surface_slab("Cu", (1, 1, 1), layers=4, repeat=(2, 2, 1))
        cl_surf = taris.surface.carve_surface_cluster(
            slab, radius=4.0, absorber="surface", temperature_K=295.0, debye_temp_K=343.0, as_cluster=True
        )
        cl_sub = taris.surface.carve_surface_cluster(
            slab, radius=4.0, absorber="subsurface", as_cluster=True
        )
        self.assertAlmostEqual(cl_surf.z_surf_angstrom, 0.0, places=6)
        self.assertGreater(cl_sub.z_surf_angstrom, 1.5)
        self.assertAlmostEqual(cl_surf.temperature_K, 295.0)
        self.assertAlmostEqual(cl_surf.debye_temp_K, 343.0)
        self.assertIn("Surface/T:", cl_surf.summary())

        # from_structure clone preserves metadata
        cl_clone = taris.Cluster.from_structure(cl_surf, core_hole_label="3p")
        self.assertAlmostEqual(cl_clone.z_surf_angstrom, cl_surf.z_surf_angstrom)
        self.assertAlmostEqual(cl_clone.temperature_K, 295.0)
        self.assertAlmostEqual(cl_clone.debye_temp_K, 343.0)

        # ASE round-trip
        cl_ase = taris.Cluster.from_ase(cl_surf.to_ase())
        self.assertAlmostEqual(cl_ase.z_surf_angstrom, cl_surf.z_surf_angstrom)
        self.assertAlmostEqual(cl_ase.temperature_K, 295.0)
        self.assertAlmostEqual(cl_ase.debye_temp_K, 343.0)

        # add_empty_spheres preserves metadata
        cl_es = taris.surface.add_empty_spheres(cl_surf, max_empty_spheres=2)
        self.assertAlmostEqual(cl_es.z_surf_angstrom, cl_surf.z_surf_angstrom)
        self.assertAlmostEqual(cl_es.temperature_K, 295.0)
        self.assertAlmostEqual(cl_es.debye_temp_K, 343.0)

        with tempfile.TemporaryDirectory() as tmp:
            p_json = pathlib.Path(tmp) / "cl.json"
            p_xyz = pathlib.Path(tmp) / "cl.extxyz"
            cl_surf.save(p_json)
            cl_surf.save(p_xyz)
            raw_json = json.loads(p_json.read_text(encoding="utf-8"))
            self.assertEqual(raw_json["schema_version"], "taris.cluster/v0.1.7")
            self.assertAlmostEqual(taris.Cluster.from_file(p_json).debye_temp_K, 343.0)
            self.assertAlmostEqual(taris.Cluster.from_file(p_xyz).temperature_K, 295.0)

            res = taris.Calculator(xc="hl", relativity="sr").calculate(cl_surf, [120.0], level="3p")
            self.assertAlmostEqual(res.cluster.temperature_K, 295.0)
            h5_path = pathlib.Path(tmp) / "surf.h5"
            res.to_hdf5(h5_path)
            res_h5 = taris.io.hdf5.load_hdf5(h5_path)
            self.assertAlmostEqual(res_h5.cluster.z_surf_angstrom, cl_surf.z_surf_angstrom)
            self.assertAlmostEqual(res_h5.cluster.temperature_K, 295.0)
            self.assertAlmostEqual(res_h5.cluster.debye_temp_K, 343.0)

            nomad = taris.io.nomad.result_to_nomad_archive(res)
            self.assertAlmostEqual(nomad["data"]["structure"]["z_surf_angstrom"], cl_surf.z_surf_angstrom)
            self.assertAlmostEqual(nomad["data"]["structure"]["temperature_K"], 295.0)
            self.assertAlmostEqual(nomad["data"]["structure"]["debye_temp_K"], 343.0)

    def test_schema_versions_synced(self) -> None:
        import h5py

        self.assertEqual(taris.TarisConfig().schema_version, "taris.config/v0.1.7")
        cl = taris.make_fcc_cluster("Cu", 3.615, 13)
        res = taris.Calculator().calculate(cl, [100.0], level="2p")
        with tempfile.TemporaryDirectory() as tmp:
            h5_path = pathlib.Path(tmp) / "nexus.h5"
            ds_path = pathlib.Path(tmp) / "dataset.h5"
            res.to_hdf5(h5_path)
            with h5py.File(h5_path, "r") as f:
                self.assertEqual(f.attrs["schema"], "taris.nexus/v0.1.7")
            w = taris.io.hdf5.DatasetWriter(ds_path)
            w.append(res)
            w.close()
            with h5py.File(ds_path, "r") as f:
                self.assertEqual(f.attrs["schema"], "taris.dataset/v0.1.7")

    def test_tmatrix_device_ptrs(self) -> None:
        cl = taris.make_fcc_cluster("Cu", 3.615, 13)
        res = taris.Calculator(xc="hl", relativity="so").calculate(cl, [80.0, 200.0], level="2p")
        tm = res.tmatrix

        if not taris.gpu_available():
            with self.assertRaises(RuntimeError):
                tm.device_ptrs()
            return

        ptrs1 = tm.device_ptrs()
        ptrs2 = tm.device_ptrs()
        self.assertEqual(ptrs1, ptrs2)
        self.assertEqual(ptrs1["n_energies"], tm.n_energies)
        self.assertEqual(ptrs1["n_prototypes"], tm.n_prototypes)
        self.assertEqual(ptrs1["n_atoms"], cl.n_atoms)
        self.assertEqual(ptrs1["stride"], tm.max_l_global + 1)
        self.assertEqual(ptrs1["complex_dtype"], "complex128")
        for key in (
            "d_k_eff",
            "d_t_plus",
            "d_t_minus",
            "d_delta_plus",
            "d_delta_minus",
            "d_lmax_used",
            "d_atom_to_proto",
        ):
            self.assertGreater(ptrs1[key], 0)

        cudart = _find_cudart()
        self.assertIsNotNone(cudart, "Expected libcudart when taris.gpu_available() is True")
        assert cudart is not None
        cudart.cudaMemcpy.argtypes = [ctypes.c_void_p, ctypes.c_void_p, ctypes.c_size_t, ctypes.c_int]
        cudart.cudaMemcpy.restype = ctypes.c_int
        cuda_memcpy_d2h = 2

        def _fetch(ptr: int, shape, dtype) -> np.ndarray:
            out = np.empty(shape, dtype=dtype)
            rc = cudart.cudaMemcpy(out.ctypes.data_as(ctypes.c_void_p), ctypes.c_void_p(ptr), out.nbytes, cuda_memcpy_d2h)
            self.assertEqual(rc, 0)
            return out

        np.testing.assert_array_equal(_fetch(ptrs1["d_k_eff"], tm.k_eff.shape, np.complex128), tm.k_eff)
        np.testing.assert_array_equal(_fetch(ptrs1["d_t_plus"], tm.t_all.shape, np.complex128), tm.t_all)
        np.testing.assert_array_equal(_fetch(ptrs1["d_t_minus"], tm.t_minus_all.shape, np.complex128), tm.t_minus_all)
        np.testing.assert_array_equal(_fetch(ptrs1["d_delta_plus"], tm.delta_all.shape, np.complex128), tm.delta_all)
        np.testing.assert_array_equal(
            _fetch(ptrs1["d_delta_minus"], tm.delta_minus_all.shape, np.complex128),
            tm.delta_minus_all,
        )
        np.testing.assert_array_equal(_fetch(ptrs1["d_lmax_used"], tm.lmax_used.shape, np.int32), tm.lmax_used)
        np.testing.assert_array_equal(
            _fetch(ptrs1["d_atom_to_proto"], (cl.n_atoms,), np.int32),
            np.asarray(res.muffintin.atom_to_proto, dtype=np.int32),
        )

        # Freed/disk-loaded TMatrixResult raises cleanly
        tm_freed = taris.TMatrixResult(
            energies_ev=tm.energies_ev,
            energies_ry=tm.energies_ry,
            rel_mode=tm.rel_mode,
            lmax_mode=tm.lmax_mode,
            max_l_global=tm.max_l_global,
            n_energies=tm.n_energies,
            n_prototypes=tm.n_prototypes,
            k_eff=tm.k_eff,
            v0_ry=tm.v0_ry,
            table=tm.table,
            _handle=0,
        )
        with self.assertRaises(RuntimeError):
            tm_freed.device_ptrs()


if __name__ == "__main__":
    unittest.main()
