"""Sprint 2 Python API & integration tests for Taris v0.2.0 Many-Pole GW (MPSE)."""

from __future__ import annotations

import math
import pathlib

import numpy as np
import pytest

import taris
from taris.constants import EV_TO_RY, RY_TO_EV


def _rs_to_wp_ev(rs_bohr: float) -> float:
    return math.sqrt(12.0 / (rs_bohr ** 3)) * RY_TO_EV


def _make_diamond_si_cluster() -> taris.Cluster:
    a = 5.431
    basis = np.array([
        [0.0, 0.0, 0.0],
        [0.0, 0.5, 0.5],
        [0.5, 0.0, 0.5],
        [0.5, 0.5, 0.0],
        [0.25, 0.25, 0.25],
        [0.25, 0.75, 0.75],
        [0.75, 0.25, 0.75],
        [0.75, 0.75, 0.25],
    ], dtype=np.float64)
    pts = []
    for ix in (-1, 0, 1):
        for iy in (-1, 0, 1):
            for iz in (-1, 0, 1):
                for b in basis:
                    r = (np.array([ix, iy, iz], dtype=np.float64) + b) * a
                    if np.linalg.norm(r) <= 5.8:
                        pts.append(r)
    pts.sort(key=lambda p: float(np.dot(p, p)))
    pos = np.asarray(pts, dtype=np.float64)
    return taris.Cluster(
        symbols=["Si"] * len(pos),
        positions_angstrom=pos,
        absorber_index=0,
        core_hole_labels=["2p"] + [None] * (len(pos) - 1),
    )


def test_poleset_roundtrip_and_guards() -> None:
    wp = _rs_to_wp_ev(2.669)
    ws = [0.7 * wp, 1.4 * wp, 3.0 * wp]
    gs = [0.1 * wp, 0.25 * wp, 0.6 * wp]
    wts = [0.4, 0.35, 0.25]

    with taris.PoleSet.from_poles(ws, gs, wts, wp, gap_ev=0.5) as ps:
        assert ps.n_poles == 3
        assert np.allclose(ps.omega_ev, ws, rtol=1e-13, atol=1e-13)
        assert np.allclose(ps.gamma_ev, gs, rtol=1e-13, atol=1e-13)
        assert np.allclose(ps.weight, wts, rtol=1e-13, atol=1e-13)
        assert math.isclose(ps.omega_p_ref_ev, wp, rel_tol=1e-13)
        assert math.isclose(ps.gap_ev, 0.5, rel_tol=1e-13, abs_tol=1e-13)
        diag = ps.diagnostics
        assert diag.n_poles == 3
        assert math.isclose(diag.f_sum_ratio, 1.0, rel_tol=1e-12)
        d = ps.to_dict()
        with taris.PoleSet.from_dict(d) as ps2:
            assert ps2.fingerprint() == ps.fingerprint()

    with pytest.raises(RuntimeError):
        _ = ps.n_poles

    with pytest.raises(ValueError):
        taris.PoleSet.from_poles([], [], [], wp)
    with pytest.raises(ValueError):
        taris.PoleSet.from_poles([10.0, 20.0], [1.0], [1.0, 0.0], wp)
    with pytest.raises(ValueError):
        taris.PoleSet.from_poles([-5.0], [0.1], [1.0], wp)
    with pytest.raises(ValueError):
        taris.PoleSet.from_poles([10.0], [-0.1], [1.0], wp)
    with pytest.raises(ValueError):
        taris.PoleSet.from_poles([10.0], [0.1], [1.0], -1.0)


def test_poleset_from_elf_kas_and_nnls() -> None:
    w_ev = np.geomspace(1.0, 220.0, 400)
    w0, g0 = 18.0, 6.5
    elf = (g0 * w_ev * w_ev) / ((w_ev * w_ev - w0 * w0) ** 2 + (g0 * w_ev) ** 2)
    for method in ("kas_equal_area", "nnls_lorentz"):
        with taris.PoleSet.from_elf(
            w_ev,
            elf,
            n_poles=10,
            method=method,
            broaden_poles=True,
            min_gamma_ev=0.25,
            enforce_fsum=True,
        ) as ps:
            assert ps.n_poles >= 1
            assert math.isclose(float(np.sum(ps.weight)), 1.0, rel_tol=1e-12)
            assert np.all(ps.omega_ev > 0.0)
            assert np.all(ps.gamma_ev >= 0.0)
            assert np.isfinite(ps.diagnostics.bethe_mean_exc_ev)


def test_auto_poles_diamond_si_voronoi() -> None:
    cl = _make_diamond_si_cluster()
    mt = taris.build_muffintin(cl, xc="mpse")
    with taris.PoleSet.auto_from_muffintin(mt) as ps:
        diag = ps.diagnostics
        # Exact diamond-Si reference plasmon frequency: 2.2821 Ry (~31.05 eV)
        wp_ry = diag.omega_p_ref_ev * EV_TO_RY
        assert abs(wp_ry - 2.2821) / 2.2821 < 1e-3
        assert diag.kk_ps_sum <= 1.0 + 1e-12


def test_eval_self_energy_physics_and_per_pole_sum() -> None:
    rs = 2.669
    wp = _rs_to_wp_ev(rs)
    with taris.PoleSet.from_poles([0.8 * wp, 2.0 * wp], [0.3 * wp, 0.5 * wp], [0.6, 0.4], wp, gap_ev=0.0) as pm:
        e_ev = np.array([0.0, 20.0, 100.0, 500.0, 5000.0])
        se = pm.eval_self_energy(e_ev, rs, per_pole=True)
        # Metal Luttinger zero at E_F
        assert se.im_sigma_mag_ev[0] == 0.0
        assert se.pole_re_ev is not None and se.pole_im_mag_ev is not None
        assert se.pole_re_ev.shape == (e_ev.size, 2)
        assert np.allclose(np.sum(se.pole_im_mag_ev, axis=1), se.im_sigma_mag_ev, rtol=1e-10, atol=1e-12)

    # Insulator bitwise zero Im below E_F + E_g (MgO: 7.8 eV)
    with taris.PoleSet.from_poles([0.8 * wp, 2.0 * wp], [0.3 * wp, 0.5 * wp], [0.6, 0.4], wp, gap_ev=7.8) as pg:
        se_gap = pg.eval_self_energy([0.0, 2.0, 5.0, 7.7], rs)
        assert np.all(se_gap.im_sigma_mag_ev == 0.0)

    # 5 keV relativistic IMFP ratio SR / NR (~0.9855 Shinotsuka scaling)
    with taris.PoleSet.from_poles([wp], [0.0], [1.0], wp) as p1:
        se_nr = p1.eval_self_energy([5000.0], rs, relativity="nr")
        se_sr = p1.eval_self_energy([5000.0], rs, relativity="sr")
        ratio = float(se_sr.imfp_angstrom[0] / se_nr.imfp_angstrom[0])
        assert ratio < 1.0
        assert abs(ratio - 0.9855) < 0.015


def test_eval_offshell_kk_at_ef() -> None:
    rs = 2.0
    alpha = (4.0 / (9.0 * math.pi)) ** (1.0 / 3.0)
    kf = 1.0 / (alpha * rs)
    ef_ry = kf * kf
    ef_ev = ef_ry * RY_TO_EV
    wp_ry = ef_ry
    wp_ev = ef_ev
    k_bohr = 2.0 * kf
    wt = 0.5
    xk = 2.0

    def wq(q: float) -> float:
        return math.sqrt(wt * wt + (1.0 / 3.0) * q * q + 0.25 * q ** 4)

    xg, wg = np.polynomial.legendre.leggauss(32)
    e_pts: list[np.ndarray] = []
    w_pts: list[np.ndarray] = []

    def add_seg(a: float, b: float) -> None:
        m = 0.5 * (a + b)
        for side, span in ((0, m - a), (1, b - m)):
            t = 0.5 * (xg + 1.0)
            wt_t = 0.5 * wg
            u = t ** 4
            du = 4.0 * (t ** 3) * wt_t
            eh = (a + span * u) if side == 0 else (b - span * u)
            e_pts.append(2.0 * ef_ev * eh)
            w_pts.append((span * du) / (0.5 - eh))

    add_seg(0.5 - wq(3.0), 0.5 - wq(1.0))
    add_seg(0.5 + wq(1.0), 0.5 * xk * xk + wt)
    add_seg(0.5 * xk * xk + wt, 0.5 + wq(3.0))
    add_seg(0.5 + wq(3.0), 50.0)
    y = 0.5 * (xg + 1.0)
    wy = 0.5 * wg
    eh_tail = 50.0 / (y * y)
    e_pts.append(2.0 * ef_ev * eh_tail)
    w_pts.append((100.0 / (y ** 3) * wy) / (0.5 - eh_tail))

    e_all = np.concatenate(e_pts)
    w_all = np.concatenate(w_pts)
    with taris.PoleSet.from_poles([wp_ev], [0.0], [1.0], wp_ev) as p1:
        direct = p1.eval_offshell([ef_ev], rs, k_bohr)
        assert direct.im_sigma_mag_ev[0] == 0.0
        spec = p1.eval_offshell(e_all, rs, k_bohr)
        kk_re = float(np.sum(spec.im_sigma_mag_ev * w_all) / math.pi)
        assert abs(kk_re - float(direct.re_sigma_ev[0])) < 1e-9


def test_calculator_mpse_penn_cache_korringa_and_gpu(tmp_path: pathlib.Path) -> None:
    cl = taris.make_fcc_cluster(
        "Cu",
        lattice_constant_angstrom=3.615,
        radius_angstrom=3.8,
        core_hole_label="2p",
    )
    energies = np.array([50.0, 100.0, 200.0])

    # Auto-poles across all 3 new XC modes
    for xc in ("mpse", "mpse_real", "penn"):
        calc = taris.Calculator(xc=xc, spectroscopy="PED", relativity="sr", cache=False)
        res = calc.calculate(cl, energies, level="2p")
        assert np.all(np.isfinite(res.tmatrix.t_all))
        se = res.query_self_energy()
        assert se.energies_ev.shape == energies.shape
        assert np.all(np.isfinite(se.re_sigma_ev))
        if xc == "mpse_real":
            assert np.all(se.im_sigma_mag_ev == 0.0)
        else:
            assert np.all(se.im_sigma_mag_ev > 0.0)

    # Explicit PoleSet + cache key isolation
    wp = _rs_to_wp_ev(2.669)
    cache = taris.TarisCache(taris.CacheConfig(disk_dir=str(tmp_path / "cache")))
    with (
        taris.PoleSet.from_poles([wp], [0.0], [1.0], wp) as p_sharp,
        taris.PoleSet.from_poles([0.7 * wp, 1.8 * wp], [0.3 * wp, 0.6 * wp], [0.55, 0.45], wp) as p_broad,
    ):
        r1 = taris.Calculator(xc="mpse", poles=p_sharp, cache=cache).calculate(cl, energies, level="2p")
        r2 = taris.Calculator(xc="mpse", poles=p_broad, cache=cache).calculate(cl, energies, level="2p")
        assert not np.allclose(r1.tmatrix.t_all, r2.tmatrix.t_all)

        # korringa .npz export compatibility
        bundle = tmp_path / "cu_mpse.npz"
        r2.export_korringa(bundle)
        assert bundle.is_file()
        data = np.load(bundle, allow_pickle=False)
        assert str(data["schema_version"].item()) == "taris.korringa_bundle/v1"
        assert np.all(np.isfinite(data["k_tilde_angstrom"]))

        # GPU vs CPU FP64 parity (graceful skip on CPU-only machines)
        if taris.gpu_available():
            # 1) Exact MPSE continuum kernel parity on shared MuffinTinResult
            t_cpu = taris.compute_tmatrix(
                r1.muffintin, energies, backend="cpu", precision="fp64", poles=p_broad
            )
            t_gpu = taris.compute_tmatrix(
                r1.muffintin, energies, backend="gpu", precision="fp64", poles=p_broad
            )
            max_dt_cont = float(np.max(np.abs(t_cpu.t_all - t_gpu.t_all)))
            assert max_dt_cont < 1e-12

            # 2) Full end-to-end Calculator (GPU MT + GPU MPSE continuum vs CPU)
            r_cpu = taris.Calculator(xc="mpse", poles=p_broad, backend="cpu", precision="fp64", cache=False).calculate(
                cl, energies, level="2p"
            )
            r_gpu = taris.Calculator(xc="mpse", poles=p_broad, backend="gpu", precision="fp64", cache=False).calculate(
                cl, energies, level="2p"
            )
            max_dt_e2e = float(np.max(np.abs(r_cpu.tmatrix.t_all - r_gpu.tmatrix.t_all)))
            assert max_dt_e2e < 1e-8
        else:
            pytest.skip("CUDA GPU not available on this host.")


def test_norman_charge_radii_gpu_parity_and_permutation_invariance() -> None:
    a = 4.212
    pts = np.array([
        [0.0, 0.0, 0.0],
        [0.5 * a, 0.0, 0.0],
        [0.0, 0.5 * a, 0.0],
        [0.0, 0.0, 0.5 * a],
        [0.5 * a, 0.5 * a, 0.0],
        [0.5 * a, 0.0, 0.5 * a],
        [0.0, 0.5 * a, 0.5 * a],
        [0.5 * a, 0.5 * a, 0.5 * a],
    ], dtype=np.float64)
    syms = ["O", "Mg", "Mg", "Mg", "O", "O", "O", "Mg"]
    cl = taris.Cluster(
        symbols=syms,
        positions_angstrom=pts,
        absorber_index=0,
        core_hole_labels=["1s"] + [None] * (len(syms) - 1),
    )

    mt_norm = taris.build_muffintin(cl, xc="hl", mt_mode="norman", backend="cpu", precision="fp64")
    mt_tch = taris.build_muffintin(cl, xc="hl", mt_mode="touching", backend="cpu", precision="fp64")
    mt_q = taris.build_muffintin(cl, xc="hl", mt_mode="norman_charge", backend="cpu", precision="fp64")
    r_o_norm = mt_norm.prototypes[int(mt_norm.atom_to_proto[0])].r_mt_bohr
    r_mg_norm = mt_norm.prototypes[int(mt_norm.atom_to_proto[1])].r_mt_bohr
    r_o_tch = mt_tch.prototypes[int(mt_tch.atom_to_proto[0])].r_mt_bohr
    r_mg_tch = mt_tch.prototypes[int(mt_tch.atom_to_proto[1])].r_mt_bohr
    r_o_q = mt_q.prototypes[int(mt_q.atom_to_proto[0])].r_mt_bohr
    r_mg_q = mt_q.prototypes[int(mt_q.atom_to_proto[1])].r_mt_bohr
    assert math.isclose(r_o_tch, r_mg_tch, rel_tol=1e-12)
    assert r_mg_norm > r_o_norm + 0.1
    assert r_mg_q > r_o_q + 0.1

    # Permutation invariance (< 1e-12 Ry)
    perm = np.array([5, 2, 7, 0, 4, 1, 6, 3], dtype=int)
    inv_perm = np.empty_like(perm)
    inv_perm[perm] = np.arange(len(perm))
    cl_p = taris.Cluster(
        symbols=[syms[i] for i in perm],
        positions_angstrom=pts[perm],
        absorber_index=int(inv_perm[0]),
        core_hole_labels=[cl.core_hole_labels[i] for i in perm],
    )
    mt_qp = taris.build_muffintin(cl_p, xc="hl", mt_mode="norman_charge", backend="cpu", precision="fp64")
    assert abs(mt_qp.v_cons_ry - mt_q.v_cons_ry) < 1e-12
    assert abs(mt_qp.rs_int - mt_q.rs_int) < 1e-12

    # CPU vs GPU FP64 parity (< 1e-12 Ry for v_cons; 5e-12 Bohr for rs_int due to CPU Taylor vs GPU GL4)
    if taris.gpu_available():
        mt_qg = taris.build_muffintin(cl, xc="hl", mt_mode="norman_charge", backend="gpu", precision="fp64")
        assert abs(mt_qg.v_cons_ry - mt_q.v_cons_ry) < 1e-12
        assert abs(mt_qg.rs_int - mt_q.rs_int) < 5e-12
