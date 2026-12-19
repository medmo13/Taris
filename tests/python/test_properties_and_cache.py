"""Property, metamorphic, L1/L2/L3 cache-key mutation, and cross-adapter round-trip tests."""

from __future__ import annotations

import json
import math
import pathlib
import tempfile
import unittest
import zipfile

import numpy as np

import taris
from taris.cache import CacheConfig, TarisCache
from taris.config import TarisConfig
from taris.descriptors import extract_descriptors
from taris.imfp import resolve_imfp_angstrom, tpp2m_imfp_angstrom
from taris.io import edac as io_edac
from taris.io import hdf5 as io_hdf5
from taris.io import mscd as io_mscd
from taris.io import msspec as io_msspec
from taris.io import nomad as io_nomad


def _has_module(name: str) -> bool:
    try:
        __import__(name)
        return True
    except ImportError:
        return False


def _random_so3(seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
    if np.linalg.det(q) < 0.0:
        q[:, 0] = -q[:, 0]
    return q


def _assert_tmatrix_radial_exact(
    tc: unittest.TestCase,
    got: taris.TarisResult,
    ref: taris.TarisResult,
    *,
    atol: float = 1e-13,
    abs_proto_only: bool = False,
) -> None:
    np.testing.assert_allclose(got.tmatrix.k_eff, ref.tmatrix.k_eff, rtol=1e-13, atol=atol)
    np.testing.assert_allclose(got.tmatrix.v0_ry, ref.tmatrix.v0_ry, rtol=1e-13, atol=atol)
    pairs = (
        [(int(got.muffintin.atom_to_proto[got.cluster.absorber_index]),
          int(ref.muffintin.atom_to_proto[ref.cluster.absorber_index]))]
        if abs_proto_only
        else [(ip, ip) for ip in range(ref.tmatrix.n_prototypes)]
    )
    for ie in range(ref.tmatrix.n_energies):
        for ip_g, ip_r in pairs:
            eg = got.tmatrix.table[ie][ip_g]
            er = ref.tmatrix.table[ie][ip_r]
            tc.assertEqual(eg.lmax_used, er.lmax_used)
            for fld in ("t", "t_minus", "delta", "delta_minus"):
                np.testing.assert_allclose(
                    getattr(eg, fld), getattr(er, fld), rtol=1e-12, atol=atol, err_msg=f"ie={ie} {fld}"
                )
    if ref.radial is None:
        tc.assertIsNone(got.radial)
    else:
        tc.assertIsNotNone(got.radial)
        for fld in ("e1", "e2", "e1_so", "e2_so"):
            np.testing.assert_allclose(
                getattr(got.radial, fld),
                getattr(ref.radial, fld),
                rtol=1e-12,
                atol=atol,
                err_msg=f"radial.{fld}",
            )


def _walk_schema_refs(obj, out: list[str]) -> None:
    if isinstance(obj, dict):
        for v in obj.values():
            _walk_schema_refs(v, out)
    elif isinstance(obj, list):
        for item in obj:
            _walk_schema_refs(item, out)
    elif isinstance(obj, str) and obj.startswith("#") and "/" in obj:
        out.append(obj)


class TestCacheKeyMutationMatrix(unittest.TestCase):
    def test_single_parameter_mutations_never_return_stale_cache_hits(self) -> None:
        base_cl = taris.Cluster(
            ["Cu", "O", "Cu", "X"],
            [[0.0, 0.0, 0.0], [1.95, 0.0, 0.0], [0.0, 2.55, 0.0], [1.3, 1.3, 1.2]],
            absorber_index=0,
            ionicity=np.array([0.0, 0.0, 0.0, 0.0]),
            charge_relaxation=np.array([1, 1, 1, 1], dtype=np.int32),
            core_hole_fraction=np.array([1.0, 1.0, 1.0, 0.0]),
            overlap_override=None,
        )
        energies = [90.0, 160.0]
        base_kw = dict(
            spectroscopy="PED",
            xc="hl",
            relativity="so",
            lmax_mode="true_ke",
            imposed_lmax=6,
            max_tl=12,
            gamma_ev=0.0,
            v0_shift_ev=0.0,
            real_phases_only=False,
            s02=1.0,
            imfp=None,
            imfp_params=None,
            mt_mode="norman",
            alpha_xalpha=2.0 / 3.0,
            use_prototypes=True,
            element_overlaps={},
            r_mt_overrides={},
            core_hole_fraction=1.0,
            charge_relaxation=True,
        )

        # (name, calc_overrides, cluster_overrides, level, expect_mt_miss, expect_physics_change)
        cases = [
            ("v0_shift_ev", {"v0_shift_ev": 6.5}, {}, "2p", False, "tmatrix"),
            ("real_phases_only", {"real_phases_only": True}, {}, "2p", False, "tmatrix"),
            ("s02", {"s02": 0.78}, {}, "2p", False, "radial"),
            ("imfp_float", {"imfp": 6.5}, {}, "2p", False, "k_eff"),
            ("imfp_array", {"imfp": np.array([4.5, 9.5])}, {}, "2p", False, "k_eff"),
            ("imfp_tpp2m", {"imfp": "tpp2m", "imfp_params": {"material": "Cu"}}, {}, "2p", False, "k_eff"),
            ("imfp_params", {"imfp": "tpp2m", "imfp_params": {"material": "Au"}}, {}, "2p", False, "k_eff"),
            ("gamma_ev", {"gamma_ev": 1.8}, {}, "2p", False, "k_eff"),
            ("overlap_override", {}, {"overlap_override": np.array([0.12, 0.05, 0.08, 0.0])}, "2p", True, "tmatrix"),
            ("r_mt_overrides", {"r_mt_overrides": {"Cu": 1.32}}, {}, "2p", True, "tmatrix"),
            ("element_overlaps", {"element_overlaps": {"Cu": 0.14}}, {}, "2p", True, "tmatrix"),
            ("core_hole_fraction", {"core_hole_fraction": 0.5}, {}, "2p", True, "tmatrix"),
            ("charge_relaxation", {"charge_relaxation": False}, {}, "2p", True, "tmatrix"),
            ("ionicity", {}, {"ionicity": np.array([0.5, -0.5, 0.0, 0.0])}, "2p", True, "tmatrix"),
            ("mt_mode", {"mt_mode": "afolp"}, {}, "2p", True, "tmatrix"),
            ("alpha_xalpha_hl_key", {"alpha_xalpha": 0.85}, {}, "2p", True, "key_only"),
            ("use_prototypes", {"use_prototypes": False}, {}, "2p", True, "key_only"),
            ("relativity", {"relativity": "sr"}, {}, "2p", False, "tmatrix"),
            ("lmax_mode_imposed", {"lmax_mode": "imposed", "imposed_lmax": 4}, {}, "2p", False, "lmax"),
            ("imposed_lmax_value", {"lmax_mode": "imposed", "imposed_lmax": 3}, {}, "2p", False, "lmax"),
            ("spectroscopy_xas", {"spectroscopy": "XAS"}, {}, "2p", False, "radial"),
            ("spectroscopy_leed", {"spectroscopy": "LEED"}, {}, "2p", True, "leed"),
            ("level_1s", {}, {}, "1s", True, "radial"),
        ]

        with tempfile.TemporaryDirectory(prefix="taris_cache_mat_") as td:
            cache = TarisCache(CacheConfig(scf_cache=True, mt_cache_mb=64, disk_dir=td, disk_max_mb=64))
            base_res = taris.Calculator(**base_kw, cache=cache).calculate(base_cl, energies, level="2p")
            self.assertEqual(base_res.telemetry["cache_hit"], "none")
            base_hit = taris.Calculator(**base_kw, cache=cache).calculate(base_cl, energies, level="2p")
            self.assertEqual(base_hit.telemetry["cache_hit"], "l3_disk")
            _assert_tmatrix_radial_exact(self, base_hit, base_res)

            for name, c_ovr, cl_ovr, lvl, expect_mt_miss, delta_kind in cases:
                with self.subTest(param=name):
                    kw = dict(base_kw)
                    kw.update(c_ovr)
                    cl_args = dict(
                        symbols=base_cl.symbols,
                        positions_angstrom=base_cl.positions_angstrom,
                        absorber_index=base_cl.absorber_index,
                        ionicity=base_cl.ionicity,
                        charge_relaxation=base_cl.charge_relaxation,
                        core_hole_fraction=base_cl.core_hole_fraction,
                        overlap_override=base_cl.overlap_override,
                    )
                    cl_args.update(cl_ovr)
                    cl_m = taris.Cluster(**cl_args)
                    calc = taris.Calculator(**kw, cache=cache)

                    before = cache.stats()
                    fresh = calc.calculate(cl_m, energies, level=lvl)
                    after = cache.stats()

                    self.assertNotEqual(fresh.telemetry["cache_hit"], "l3_disk", f"{name} got stale L3 hit")
                    if expect_mt_miss:
                        self.assertEqual(fresh.telemetry["cache_hit"], "none", f"{name} got stale L2 MT hit")
                        self.assertEqual(after["hits_l2"], before["hits_l2"], f"{name} incremented L2 hits")
                    else:
                        self.assertEqual(fresh.telemetry["cache_hit"], "l2_mt", f"{name} missed expected L2 MT hit")

                    if delta_kind == "k_eff":
                        self.assertGreater(float(np.max(np.abs(fresh.tmatrix.k_eff - base_res.tmatrix.k_eff))), 1e-6)
                    elif delta_kind == "tmatrix":
                        changed = False
                        for ie in range(len(energies)):
                            ef = fresh.tmatrix.table[ie][0]
                            eb = base_res.tmatrix.table[ie][0]
                            if ef.lmax_used != eb.lmax_used:
                                changed = True
                                break
                            diff_t = (
                                float(np.max(np.abs(ef.t - eb.t)))
                                + float(np.max(np.abs(ef.t_minus - eb.t_minus)))
                                + float(np.max(np.abs(ef.delta - eb.delta)))
                            )
                            if diff_t > 1e-6:
                                changed = True
                                break
                        self.assertTrue(changed, f"{name} produced no measurable t-matrix change")
                    elif delta_kind == "radial":
                        assert fresh.radial is not None and base_res.radial is not None
                        if name == "level_1s":
                            self.assertNotEqual(fresh.radial.level_label, base_res.radial.level_label)
                            self.assertNotEqual(fresh.radial.l0, base_res.radial.l0)
                        elif name == "spectroscopy_xas":
                            self.assertEqual(fresh.spectroscopy, "XAS")
                            self.assertEqual(fresh.radial.spectroscopy.name, "XAS")
                        else:
                            self.assertGreater(float(np.max(np.abs(fresh.radial.e1 - base_res.radial.e1))), 1e-6)
                    elif delta_kind == "lmax":
                        self.assertEqual(fresh.tmatrix.max_l_global, kw["imposed_lmax"])
                    elif delta_kind == "leed":
                        self.assertIsNone(fresh.radial)

                    # Re-run MUST hit L3 with exact field-for-field parity
                    cached = calc.calculate(cl_m, energies, level=lvl)
                    self.assertEqual(cached.telemetry["cache_hit"], "l3_disk", f"{name} did not populate L3")
                    _assert_tmatrix_radial_exact(self, cached, fresh)

            # alpha_xalpha under xc="xalpha" must change the actual scattering t-matrix and miss cache
            r_xa1 = taris.Calculator(xc="xalpha", alpha_xalpha=0.67, cache=cache).calculate(base_cl, energies, level="2p")
            r_xa2 = taris.Calculator(xc="xalpha", alpha_xalpha=0.90, cache=cache).calculate(base_cl, energies, level="2p")
            self.assertEqual(r_xa2.telemetry["cache_hit"], "none")
            self.assertGreater(
                float(np.max(np.abs(r_xa1.tmatrix.table[0][0].t - r_xa2.tmatrix.table[0][0].t))), 1e-4
            )

            # Callable IMFP must never hit or overwrite L3, and closure mutations must take effect
            holder = [5.0]
            fn = lambda e: np.full_like(e, holder[0], dtype=np.float64)
            c_fn = taris.Calculator(imfp=fn, cache=cache)
            r_fn1 = c_fn.calculate(base_cl, energies, level="2p")
            l3_before = cache.stats()["l3_entries"]
            holder[0] = 18.0
            r_fn2 = c_fn.calculate(base_cl, energies, level="2p")
            self.assertNotEqual(r_fn1.telemetry["cache_hit"], "l3_disk")
            self.assertNotEqual(r_fn2.telemetry["cache_hit"], "l3_disk")
            self.assertEqual(cache.stats()["l3_entries"], l3_before)
            self.assertAlmostEqual(float(r_fn1.tmatrix.imfp_angstrom[0]), 5.0, delta=1e-2)
            self.assertAlmostEqual(float(r_fn2.tmatrix.imfp_angstrom[0]), 18.0, delta=1e-2)

            # L1 SCF cache-key mutations must miss on every parameter change and hit on repeats
            l1_base = dict(
                element="Cu",
                core_hole="2p",
                core_hole_fraction=1.0,
                charge_relaxation=True,
                ionicity=0.0,
                relativistic=True,
                alpha_xalpha=2.0 / 3.0,
            )
            a_base = taris.solve_atom(**l1_base, cache=cache)
            hits_0 = cache.stats()["hits_l1"]
            a_hit = taris.solve_atom(**l1_base, cache=cache)
            self.assertEqual(cache.stats()["hits_l1"], hits_0 + 1)
            self.assertIs(a_hit, a_base)
            for l1_name, l1_ovr in (
                ("element", {"element": "O"}),
                ("core_hole", {"core_hole": "1s"}),
                ("core_hole_fraction", {"core_hole_fraction": 0.5}),
                ("charge_relaxation", {"charge_relaxation": False}),
                ("ionicity", {"ionicity": 0.5}),
                ("relativistic", {"relativistic": False}),
                ("alpha_xalpha", {"alpha_xalpha": 0.85}),
            ):
                with self.subTest(l1_param=l1_name):
                    kw_l1 = dict(l1_base)
                    kw_l1.update(l1_ovr)
                    m0 = cache.stats()["misses_l1"]
                    h0 = cache.stats()["hits_l1"]
                    a_new = taris.solve_atom(**kw_l1, cache=cache)
                    self.assertEqual(cache.stats()["misses_l1"], m0 + 1)
                    self.assertEqual(cache.stats()["hits_l1"], h0)
                    self.assertIsNot(a_new, a_base)

    def test_corrupt_npz_cache_entries_recover_transparently(self) -> None:
        cl = taris.Cluster(["Cu", "Cu"], [[0.0, 0.0, 0.0], [2.55, 0.0, 0.0]])
        energies = [100.0, 200.0]
        corruptors = {
            "truncated_bytes": lambda p: p.write_bytes(b"not-a-valid-npz"),
            "missing_keys": lambda p: np.savez_compressed(p, bogus=np.array([1.0, 2.0])),
            "bad_meta_json": lambda p: np.savez_compressed(
                p,
                mt_scalars=np.array([2, 1, -0.5, 0.01, 2.0, 0.5, 0], dtype=np.float64),
                atom_to_proto=np.array([0, 0], dtype=np.int64),
                proto_z=np.array([29], dtype=np.int32),
                proto_rmt_bohr=np.array([2.4], dtype=np.float64),
                proto_rws_bohr=np.array([2.6], dtype=np.float64),
                p_0_r=np.array([0.1]),
                p_0_rho=np.array([0.1]),
                p_0_vc=np.array([-1.0]),
                meta_json=np.array(["{broken-json"]),
            ),
        }
        with tempfile.TemporaryDirectory(prefix="taris_corrupt_") as td:
            cache = TarisCache(CacheConfig(disk_dir=td))
            calc = taris.Calculator(relativity="so", cache=cache)
            ref = calc.calculate(cl, energies, level="2p3/2")
            npz_files = list(pathlib.Path(td).glob("taris_*.npz"))
            self.assertEqual(len(npz_files), 1)
            target = npz_files[0]

            for label, corrupt in corruptors.items():
                with self.subTest(corruption=label):
                    corrupt(target)
                    recovered = calc.calculate(cl, energies, level="2p3/2")
                    self.assertNotEqual(recovered.telemetry["cache_hit"], "l3_disk")
                    _assert_tmatrix_radial_exact(self, recovered, ref)
                    rehit = calc.calculate(cl, energies, level="2p3/2")
                    self.assertEqual(rehit.telemetry["cache_hit"], "l3_disk")
                    _assert_tmatrix_radial_exact(self, rehit, ref)


class TestMetamorphicAndPhysicsInvariants(unittest.TestCase):
    def test_so3_rotation_translation_and_permutation_invariance(self) -> None:
        base_pos = np.array([
            [0.0, 0.0, 0.0],
            [2.52, 0.15, -0.10],
            [-1.30, 2.25, 0.35],
            [0.45, -1.90, 1.55],
            [1.15, 1.15, 1.10],
        ], dtype=np.float64)
        symbols = ["Au", "Cu", "O", "Cu", "X"]
        ion = np.array([0.0, 0.1, -0.1, 0.1, 0.0], dtype=np.float64)
        crelax = np.array([1, 1, 1, 1, 1], dtype=np.int32)
        holes = ["2p", None, None, None, None]
        frac = np.array([0.5, 1.0, 1.0, 1.0, 0.0], dtype=np.float64)
        ov = np.array([0.06, 0.04, 0.02, 0.04, 0.08], dtype=np.float64)

        cl_ref = taris.Cluster(
            symbols=symbols,
            positions_angstrom=base_pos,
            absorber_index=0,
            ionicity=ion,
            charge_relaxation=crelax,
            core_hole_labels=holes,
            core_hole_fraction=frac,
            overlap_override=ov,
        )
        rot = _random_so3(20261219)
        shift = np.array([13.7, -8.4, 21.2], dtype=np.float64)
        perm = np.array([3, 4, 0, 1, 2], dtype=np.int64)
        abs_new = int(np.where(perm == 0)[0][0])

        cl_tf = taris.Cluster(
            symbols=[symbols[i] for i in perm],
            positions_angstrom=(base_pos @ rot.T + shift)[perm],
            absorber_index=abs_new,
            ionicity=ion[perm],
            charge_relaxation=crelax[perm],
            core_hole_labels=[holes[i] for i in perm],
            core_hole_fraction=frac[perm],
            overlap_override=ov[perm],
        )

        calc = taris.Calculator(xc="hl", relativity="so", max_tl=12, cache=False)
        energies = [120.0, 260.0]
        r_ref = calc.calculate(cl_ref, energies, level="2p")
        r_tf = calc.calculate(cl_tf, energies, level="2p")

        self.assertAlmostEqual(r_tf.muffintin.v_cons_ry, r_ref.muffintin.v_cons_ry, delta=1e-11)
        self.assertAlmostEqual(r_tf.muffintin.rho_int, r_ref.muffintin.rho_int, delta=1e-12)
        self.assertAlmostEqual(r_tf.muffintin.rs_int, r_ref.muffintin.rs_int, delta=1e-12)
        self.assertAlmostEqual(r_tf.muffintin.ef_tr_ry, r_ref.muffintin.ef_tr_ry, delta=1e-11)
        _assert_tmatrix_radial_exact(self, r_tf, r_ref, atol=1e-10, abs_proto_only=True)

        d_ref = extract_descriptors(r_ref)["by_name"]
        d_tf = extract_descriptors(r_tf)["by_name"]
        for k, v_ref in d_ref.items():
            if k == "surface_exposure":
                continue  # explicitly z-normal frame dependent
            self.assertAlmostEqual(d_tf[k], v_ref, delta=1e-9, msg=f"descriptor {k} not SO(3)/perm invariant")

    def test_tmatrix_phase_identity_and_real_unitarity_across_modes(self) -> None:
        cl = taris.Cluster(["Au", "Cu"], [[0.0, 0.0, 0.0], [2.62, 0.0, 0.0]])
        energies = [80.0, 220.0]
        real_xcs = {"hl_real", "dh_real", "xalpha"}
        for xc in ("hl_real", "dh_real", "xalpha", "hl", "dh_complex"):
            for rel in ("nr", "sr", "so"):
                with self.subTest(xc=xc, relativity=rel):
                    res = taris.Calculator(xc=xc, relativity=rel, max_tl=10, cache=False).calculate(cl, energies, level="2p")
                    for ie in range(len(energies)):
                        for ip in range(res.muffintin.n_prototypes):
                            ent = res.tmatrix.table[ie][ip]
                            t_rec = np.exp(1j * ent.delta) * np.sin(ent.delta)
                            tm_rec = np.exp(1j * ent.delta_minus) * np.sin(ent.delta_minus)
                            np.testing.assert_allclose(ent.t, t_rec, rtol=1e-12, atol=1e-13)
                            np.testing.assert_allclose(ent.t_minus, tm_rec, rtol=1e-12, atol=1e-13)
                            if xc in real_xcs:
                                self.assertLess(float(np.max(np.abs(ent.delta.imag))), 1e-11)
                                self.assertLess(float(np.max(np.abs(np.abs(1.0 + 2j * ent.t) - 1.0))), 1e-11)
                            if rel != "so":
                                np.testing.assert_allclose(ent.t_minus, ent.t, rtol=1e-13, atol=1e-14)
                                np.testing.assert_allclose(ent.delta_minus, ent.delta, rtol=1e-13, atol=1e-14)

        r_rpo = taris.Calculator(xc="hl", relativity="so", real_phases_only=True, max_tl=10, cache=False).calculate(
            cl, energies, level="2p"
        )
        ent0 = r_rpo.tmatrix.table[0][0]
        self.assertLess(float(np.max(np.abs(ent0.delta.imag))), 1e-13)
        self.assertLess(float(np.max(np.abs(np.abs(1.0 + 2j * ent0.t) - 1.0))), 1e-12)

    @unittest.skipUnless(_has_module("h5py"), "h5py not installed")
    def test_cross_adapter_e1_channel_ordering_for_1s_2p_3d_4f(self) -> None:
        cl = taris.Cluster(["Au", "Cu"], [[0.0, 0.0, 0.0], [2.62, 0.0, 0.0]])
        energies = [120.0, 240.0]
        levels = [("1s", 0), ("2p", 1), ("3d", 2), ("4f", 3)]
        with tempfile.TemporaryDirectory(prefix="taris_e1_order_") as td:
            td_p = pathlib.Path(td)
            for lvl, l0_exp in levels:
                with self.subTest(level=lvl):
                    res = taris.Calculator(spectroscopy="XAS", relativity="sr", xc="hl", max_tl=12, cache=False).calculate(
                        cl, energies, level=lvl
                    )
                    assert res.radial is not None
                    self.assertEqual(res.radial.l0, l0_exp)
                    e1_minus = np.abs(res.radial.e1[:, 0])
                    e1_plus = np.abs(res.radial.e1[:, 1])
                    if l0_exp == 0:
                        np.testing.assert_allclose(e1_minus, 0.0, atol=1e-15)
                    else:
                        self.assertGreater(float(np.min(e1_minus)), 1e-7)
                        self.assertGreater(float(np.max(np.abs(e1_plus - e1_minus))), 1e-6)
                    self.assertGreater(float(np.min(e1_plus)), 1e-7)

                    sub = td_p / lvl
                    sub.mkdir()
                    # EDAC: col 0 = l0+1, col 1 = l0-1
                    ed_files = res.export_edac(sub / "edac")
                    rm_lines = ed_files["rmat"].read_text(encoding="utf-8").splitlines()
                    ed_rows = np.array([[float(x) for x in ln.split()] for ln in rm_lines[1:]])
                    ed_plus = np.abs(ed_rows[:, 1] + 1j * ed_rows[:, 2])
                    ed_minus = np.abs(ed_rows[:, 3] + 1j * ed_rows[:, 4])
                    np.testing.assert_allclose(ed_plus, e1_plus, rtol=1e-8, atol=1e-12)
                    np.testing.assert_allclose(ed_minus, e1_minus, rtol=1e-8, atol=1e-12)

                    # MsSpec: R(l0-1) first pair, R(l0+1) second pair, scaled by sqrt(k/pi)/t_l
                    ms_files = res.export_msspec(sub / "msspec")
                    rad_lines = [
                        ln for ln in ms_files["tmatrix.rad"].read_text(encoding="utf-8").splitlines()
                        if ln.strip().endswith("regular")
                    ]
                    self.assertEqual(len(rad_lines), len(energies))
                    abs_p = res.radial.proto_idx
                    for ie, ln in enumerate(rad_lines):
                        toks = [float(x) for x in ln.split()[:-1]]
                        ms_minus = abs(toks[0] + 1j * toks[1])
                        ms_plus = abs(toks[2] + 1j * toks[3])
                        skp = math.sqrt(abs(res.tmatrix.k_eff[ie]) / math.pi)
                        exp_minus = (
                            float(e1_minus[ie] * skp / abs(res.tmatrix.table[ie][abs_p].t[l0_exp - 1]))
                            if l0_exp >= 1 else 0.0
                        )
                        exp_plus = float(e1_plus[ie] * skp / abs(res.tmatrix.table[ie][abs_p].t[l0_exp + 1]))
                        np.testing.assert_allclose(ms_minus, exp_minus, rtol=1e-4, atol=1e-12)
                        np.testing.assert_allclose(ms_plus, exp_plus, rtol=1e-4, atol=1e-12)

                    # MSCD: R(l0+1) first, optional R(l0-1) second
                    mc_files = res.export_mscd(sub / "mscd")
                    mc = io_mscd.read_radma_file(mc_files["radma"])
                    np.testing.assert_allclose(mc["r_lp1"], e1_plus, rtol=1e-4, atol=1e-12)
                    if l0_exp == 0:
                        self.assertNotIn("r_lm1", mc)
                    else:
                        np.testing.assert_allclose(mc["r_lm1"], e1_minus, rtol=1e-4, atol=1e-12)

                    # HDF5 round-trip preserves exact complex E1 column order
                    h5_path = sub / "res.h5"
                    io_hdf5.save_hdf5(res, h5_path)
                    loaded = io_hdf5.load_hdf5(h5_path)
                    assert loaded.radial is not None
                    np.testing.assert_allclose(np.abs(loaded.radial.e1[:, 0]), e1_minus, rtol=1e-14, atol=1e-15)
                    np.testing.assert_allclose(np.abs(loaded.radial.e1[:, 1]), e1_plus, rtol=1e-14, atol=1e-15)

                    # NOMAD archive e1_abs_lminus / e1_abs_lplus
                    arc_rad = io_nomad.result_to_nomad_archive(res)["data"]["radial_integrals"]
                    np.testing.assert_allclose(arc_rad["e1_abs_lminus"], e1_minus, rtol=1e-14, atol=1e-15)
                    np.testing.assert_allclose(arc_rad["e1_abs_lplus"], e1_plus, rtol=1e-14, atol=1e-15)

                    # Descriptors e1_minus_mean / e1_plus_mean
                    desc = extract_descriptors(res)["by_name"]
                    np.testing.assert_allclose(desc["e1_minus_mean"], float(np.mean(e1_minus)), rtol=1e-14, atol=1e-15)
                    np.testing.assert_allclose(desc["e1_plus_mean"], float(np.mean(e1_plus)), rtol=1e-14, atol=1e-15)


class TestSerializerRoundTripMatrix(unittest.TestCase):
    @unittest.skipUnless(_has_module("h5py") and _has_module("yaml"), "h5py and PyYAML required")
    def test_hdf5_dataset_writer_and_nomad_full_roundtrip(self) -> None:
        import yaml

        # Put absorber at non-zero index with Z=0 ES, fractional core hole, ionicity, overlap & r_mt overrides
        cl = taris.Cluster(
            ["X", "Au", "Cu", "Cu"],
            [[0.9, 0.9, 0.8], [0.0, 0.0, 0.0], [2.58, 0.0, 0.0], [0.0, 2.58, 1.2]],
            absorber_index=1,
            ionicity=np.array([0.0, 0.1, -0.05, -0.05]),
            charge_relaxation=np.array([1, 0, 1, 1], dtype=np.int32),
            core_hole_labels=[None, "2p3/2", None, None],
            core_hole_fraction=np.array([0.0, 0.5, 1.0, 1.0]),
            r_mt_angstrom=np.array([0.75, 1.35, 1.28, 1.28]),
            overlap_override=np.array([0.1, 0.05, 0.04, 0.04]),
        )
        cfg = TarisConfig.for_ped(level="2p3/2", fraction=0.5, relaxed=False, xc="dh_complex", relativistic="so")
        cfg.continuum.s02 = 0.85
        res1 = taris.Calculator(config=cfg, cache=False).calculate(cl, [110.0, 230.0])

        cl_cu = taris.Cluster(["Cu", "Cu"], [[0.0, 0.0, 0.0], [2.55, 0.0, 0.0]])
        res2 = taris.Calculator(spectroscopy="XAS", relativity="sr", xc="hl", cache=False).calculate(
            cl_cu, [110.0, 230.0], level="1s"
        )

        # Validate NOMAD schema YAML and every #ref pointer plus emitted archive keys
        schema = yaml.safe_load(io_nomad.render_nomad_schema_yaml())
        sections = schema["definitions"]["sections"]
        calc_sec = sections["TarisCalculation"]
        sub_map = {k: v["section"] for k, v in calc_sec["sub_sections"].items()}
        refs: list[str] = []
        _walk_schema_refs(schema, refs)
        self.assertGreaterEqual(len(refs), 10)
        for ref in refs:
            sub_name, qty_name = ref[1:].split("/", 1)
            self.assertIn(sub_name, sub_map)
            self.assertIn(qty_name, sections[sub_map[sub_name]]["quantities"])

        with tempfile.TemporaryDirectory(prefix="taris_ser_rt_") as td:
            td_p = pathlib.Path(td)

            # Single HDF5 round-trip
            h5_path = td_p / "rich.h5"
            io_hdf5.save_hdf5(res1, h5_path, include_descriptors=True, include_potentials=True, notes="rt-check")
            loaded = io_hdf5.load_hdf5(h5_path)
            _assert_tmatrix_radial_exact(self, loaded, res1, atol=1e-14)
            self.assertEqual(loaded.cluster.absorber_index, 1)
            self.assertEqual(loaded.cluster.core_hole_labels, [None, "2p3/2", None, None])
            np.testing.assert_allclose(loaded.cluster.core_hole_fraction, cl.core_hole_fraction, atol=1e-14)
            np.testing.assert_allclose(loaded.cluster.ionicity, cl.ionicity, atol=1e-14)
            np.testing.assert_array_equal(loaded.cluster.charge_relaxation, cl.charge_relaxation)
            np.testing.assert_allclose(loaded.cluster.r_mt_angstrom, cl.r_mt_angstrom, atol=1e-14)
            np.testing.assert_allclose(loaded.cluster.overlap_override, cl.overlap_override, atol=1e-14)
            assert loaded.radial is not None and res1.radial is not None
            self.assertAlmostEqual(loaded.radial.s02, 0.85, delta=1e-14)
            self.assertEqual(loaded.config.to_dict(), res1.config.to_dict())

            # DatasetWriter round-trip
            ds_path = td_p / "dataset.h5"
            with io_hdf5.DatasetWriter(ds_path) as dw:
                id0 = dw.append(res1, include_potentials=True)
                id1 = dw.append(res2, include_potentials=False)
            self.assertEqual((id0, id1), ("run_00000", "run_00001"))
            r0 = io_hdf5.load_hdf5(ds_path, entry_name="runs/run_00000")
            r1 = io_hdf5.load_hdf5(ds_path, entry_name="runs/run_00001")
            _assert_tmatrix_radial_exact(self, r0, res1, atol=1e-14)
            _assert_tmatrix_radial_exact(self, r1, res2, atol=1e-14)
            import h5py
            with h5py.File(ds_path, "r") as hf:
                self.assertEqual(int(hf.attrs["n_runs"]), 2)
                self.assertEqual(hf["ml/feature_matrix"].shape[0], 2)
                self.assertEqual(hf["ml/feature_matrix"].shape[1], len(hf["ml/feature_names"]))

            # NOMAD parser + bundle round-trip
            bundle_zip = td_p / "rt_bundle.zip"
            manifest = io_nomad.build_nomad_upload_bundle([("au_so_es", res1, "SO + ES")], bundle_zip)
            self.assertEqual(manifest["n_entries"], 1)
            with zipfile.ZipFile(bundle_zip, "r") as zf:
                arc = json.loads(zf.read("au_so_es.archive.json"))["data"]
                h5_bytes = zf.read("au_so_es.h5")
                extxyz_text = zf.read("au_so_es.extxyz").decode("utf-8")

            h5_from_zip = td_p / "from_zip.h5"
            h5_from_zip.write_bytes(h5_bytes)
            parser = io_nomad.TarisNomadParser()
            self.assertTrue(parser.is_mainfile(h5_from_zip))
            parsed = parser.parse(h5_from_zip)["data"]

            # Every emitted subsection quantity must be declared in TarisCalculation YAML schema
            for key, val in arc.items():
                if key == "m_def":
                    continue
                if key in sub_map:
                    declared = set(sections[sub_map[key]]["quantities"].keys())
                    self.assertEqual(set(val.keys()) - declared, set(), f"undeclared NOMAD quantities in {key}")
                else:
                    self.assertIn(key, calc_sec["quantities"])

            # Verify critical physical fields survived HDF5 -> NOMAD parse intact
            self.assertAlmostEqual(parsed["inputs"]["core_hole_fraction"], 0.5, delta=1e-14)
            self.assertFalse(parsed["inputs"]["core_hole_relaxed"])
            self.assertEqual(parsed["structure"]["absorber_index"], 1)
            self.assertEqual(parsed["structure"]["n_empty_spheres"], 1)
            self.assertIn("absorber_index=1", extxyz_text)
            self.assertIn("X ", extxyz_text)
            dm_ref = res1.tmatrix.table[0][int(res1.muffintin.atom_to_proto[1])].delta_minus
            dm_parsed = (
                np.asarray(parsed["t_matrix"]["delta_minus_real"][0][int(res1.muffintin.atom_to_proto[1])])
                + 1j * np.asarray(parsed["t_matrix"]["delta_minus_imag"][0][int(res1.muffintin.atom_to_proto[1])])
            )
            np.testing.assert_allclose(dm_parsed[: len(dm_ref)], dm_ref, rtol=1e-13, atol=1e-14)
            desc_json = json.loads(parsed["ml_descriptors"]["descriptors_json"])
            self.assertAlmostEqual(parsed["ml_descriptors"]["z_exposure"], desc_json["surface_exposure"], delta=1e-14)
            assert res1.radial is not None
            np.testing.assert_allclose(parsed["radial_integrals"]["e1_abs_lminus"], np.abs(res1.radial.e1[:, 0]), atol=1e-14)
            np.testing.assert_allclose(parsed["radial_integrals"]["e1_abs_lplus"], np.abs(res1.radial.e1[:, 1]), atol=1e-14)

    def test_taris_config_presets_and_imfp_with_empty_spheres(self) -> None:
        presets = [
            TarisConfig.for_ped(level="2p3/2", fraction=0.5, relaxed=False, xc="dh_complex", relativistic="so"),
            TarisConfig.for_xas(level="1s", s02=0.82, xc="hl", relativistic="sr"),
            TarisConfig.for_leed(xc="hl_real", relativistic="nr", imfp="tpp2m"),
            TarisConfig.for_aed(xc="xalpha", relativistic="sr", imfp=7.5),
        ]
        with tempfile.TemporaryDirectory(prefix="taris_cfg_") as td:
            for idx, cfg in enumerate(presets):
                cfg.potential.element_overlaps = {"Cu": 0.1}
                cfg.potential.r_mt_overrides = {"O": 0.95}
                cfg.cache.disk_dir = td
                p = pathlib.Path(td) / f"cfg_{idx}.json"
                cfg.to_json(p)
                with self.subTest(preset=cfg.spectroscopy):
                    self.assertEqual(TarisConfig.from_json(p).to_dict(), cfg.to_dict())
                    self.assertEqual(TarisConfig.from_json(cfg.to_json()).to_dict(), cfg.to_dict())

        energies = np.array([80.0, 200.0, 500.0])
        for syms, mat in ((["Cu", "X", "Cu"], "Cu"), (["Mg", "O", "X"], "MgO")):
            with self.subTest(symbols=syms):
                got = resolve_imfp_angstrom("tpp2m", energies, syms)
                ref = resolve_imfp_angstrom("tpp2m", energies, [s for s in syms if s != "X"])
                np.testing.assert_allclose(got, ref, rtol=1e-15, atol=1e-15)
                if mat == "Cu":
                    oracle = tpp2m_imfp_angstrom(energies, rho_g_cm3=8.96, n_valence=11.0, molar_mass=63.546)
                    np.testing.assert_allclose(got, oracle, rtol=1e-15, atol=1e-15)

        cl_es = taris.Cluster(["Cu", "Cu", "X"], [[0.0, 0.0, 0.0], [2.55, 0.0, 0.0], [1.2, 1.2, 1.0]])
        res_es = taris.Calculator(imfp="tpp2m", cache=False).calculate(cl_es, energies, level="2p")
        exp_imfp = tpp2m_imfp_angstrom(energies, rho_g_cm3=8.96, n_valence=11.0, molar_mass=63.546)
        np.testing.assert_allclose(res_es.tmatrix.imfp_angstrom, exp_imfp, rtol=1e-3)

        with self.assertRaises(ValueError):
            resolve_imfp_angstrom("tpp2m", energies, ["Au", "Cu", "X"])


if __name__ == "__main__":
    unittest.main()
