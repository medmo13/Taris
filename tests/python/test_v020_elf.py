"""Unit tests for optical ELF loaders, parsers, and built-in solid presets (Sprint 3)."""

from __future__ import annotations

import math
import pathlib

import numpy as np
import pytest

import taris


def test_all_five_optical_elf_presets() -> None:
    for mat in ("Al", "Cu", "Au", "Si", "MgO", "Diamond"):
        data = taris.get_optical_elf(mat)
        assert data.name == mat
        assert data.omega_ev.size >= 200
        assert np.all(np.isfinite(data.omega_ev)) and np.all(np.isfinite(data.elf))
        assert np.all(data.elf >= 0.0)
        assert float(np.max(data.elf)) > 0.0
        assert data.omega_p_ref_ev > 0.0
        assert data.rs_ref_bohr > 0.0
        if mat == "MgO":
            assert math.isclose(data.gap_ev, 7.8, rel_tol=1e-12)
            assert np.all(data.elf[data.omega_ev < 7.8] == 0.0)
        if mat == "Diamond":
            assert math.isclose(data.gap_ev, 5.47, rel_tol=1e-12)
            assert np.all(data.elf[data.omega_ev < 5.47] == 0.0)

        with taris.get_optical_poles(mat, n_poles=16) as ps:
            assert ps.n_poles >= 1
            assert np.all(ps.gamma_ev == 0.0)  # sharp Kas M_-1 default
            assert math.isclose(float(np.sum(ps.weight)), 1.0, rel_tol=1e-12)
            assert math.isclose(ps.gap_ev, data.gap_ev, rel_tol=1e-12, abs_tol=1e-12)
            if mat == "MgO":
                se = ps.eval_self_energy([0.0, 3.0, 7.7], data.rs_ref_bohr)
                assert np.all(se.im_sigma_mag_ev == 0.0)


def test_preset_imfp_smooth_and_accurate() -> None:
    e_ev = np.geomspace(50.0, 2000.0, 60)
    for mat, max_mrd in (("Al", 16.0), ("Cu", 18.0), ("Au", 18.0), ("Si", 12.0), ("MgO", 12.0)):
        data = taris.get_optical_elf(mat)
        rho, nv, mw, eg = taris.TPP2M_MATERIALS[mat]
        imfp_tpp = taris.tpp2m_imfp_angstrom(e_ev, rho_g_cm3=rho, n_valence=nv, molar_mass=mw, band_gap_ev=eg)
        with data.fit_poles(n_poles=32, method="kas_equal_area", broaden_poles=False) as ps:
            se = ps.eval_self_energy(e_ev, data.rs_ref_bohr, relativity="sr")
        mrd = 100.0 * float(np.mean(np.abs(se.imfp_angstrom - imfp_tpp) / imfp_tpp))
        assert mrd < max_mrd, f"{mat} sharp MPSE MRD={mrd:.2f}% >= {max_mrd}%"
        # Broadened poles must stay smooth (no high-frequency quadrature ripples)
        with data.fit_poles(n_poles=16, method="kas_equal_area", broaden_poles=True) as ps_b:
            se_b = ps_b.eval_self_energy(e_ev, data.rs_ref_bohr, relativity="sr")
        rel_jump = float(np.max(np.abs(np.diff(se_b.imfp_angstrom) / se_b.imfp_angstrom[:-1])))
        assert rel_jump < 0.25, f"{mat} broadened IMFP rippled (max step={rel_jump:.3f})"


def test_load_elf_file_loss_and_eps12(tmp_path: pathlib.Path) -> None:
    w = np.geomspace(1.0, 200.0, 120)
    elf = (5.0 * w * w) / ((w * w - 20.0 ** 2) ** 2 + (5.0 * w) ** 2)
    f_loss = tmp_path / "loss.dat"
    lines = ["# header comment\n", "# omega  elf\n"] + [f"{wi:.6e} {ei:.6e}\n" for wi, ei in zip(w, elf)]
    f_loss.write_text("".join(lines), encoding="utf-8")

    loaded = taris.load_elf_file(f_loss, omega_p_ref_ev=19.1, gap_ev=0.0)
    assert loaded.omega_ev.size == w.size
    assert np.allclose(loaded.elf, elf, rtol=1e-5, atol=1e-8)

    with taris.load_poles_from_elf_file(f_loss, omega_p_ref_ev=19.1, n_poles=10) as ps:
        assert math.isclose(float(np.sum(ps.weight)), 1.0, rel_tol=1e-12)

    # Test eps12 conversion: Im[-1/eps] = eps2 / (eps1^2 + eps2^2)
    e1 = 1.0 - (20.0 ** 2) / (w * w + 4.0)
    e2 = (20.0 ** 2 * 2.0) / (w * (w * w + 4.0))
    f_eps = tmp_path / "EPSILON_11.OUT"
    f_eps.write_text(
        "# omega e1 e2\n" + "".join(f"{wi:.6e} {a:.6e} {b:.6e}\n" for wi, a, b in zip(w, e1, e2)),
        encoding="utf-8",
    )
    loaded_eps = taris.load_elf_file(f_eps)
    ref_elf = e2 / (e1 * e1 + e2 * e2)
    assert np.allclose(loaded_eps.elf, ref_elf, rtol=1e-5, atol=1e-8)


def test_load_real_feff10_cu_loss_dat() -> None:
    loss_path = pathlib.Path(
        "/home/mohammed/Desktop/REAL-WORK/my_OWN_MsSpec/online_codes/feff10/feff10_github/examples/MPSE/Cu/loss.dat"
    )
    if not loss_path.is_file():
        pytest.skip("Local FEFF10 Cu loss.dat not present.")
    data = taris.load_elf_file(loss_path, omega_p_ref_ev=19.1462223)
    assert data.omega_ev.size > 5000
    assert np.all(np.isfinite(data.elf))
    with data.fit_poles(n_poles=16) as ps:
        assert ps.n_poles >= 1
        assert math.isclose(float(np.sum(ps.weight)), 1.0, rel_tol=1e-12)


def test_elf_error_guards(tmp_path: pathlib.Path) -> None:
    with pytest.raises(ValueError):
        taris.get_optical_elf("Unobtainium")
    with pytest.raises(FileNotFoundError):
        taris.load_elf_file(tmp_path / "missing.dat")


def test_viz_plot_elf_and_self_energy(tmp_path: pathlib.Path) -> None:
    elf = taris.get_optical_elf("MgO")
    with elf.fit_poles(n_poles=16) as ps:
        se = ps.eval_self_energy(np.geomspace(15.0, 400.0, 24), elf.rs_ref_bohr)
        p_elf = tmp_path / "elf.png"
        p_se = tmp_path / "se.png"
        with taris.viz.disabled():
            taris.plot_elf(elf, ps, save_path=p_elf, show=False)
            taris.plot_self_energy(se, save_path=p_se, show=False)
        assert p_elf.is_file() and p_elf.stat().st_size > 1000
        assert p_se.is_file() and p_se.stat().st_size > 1000


def test_tui_mpse_elf_and_norman_charge_script() -> None:
    from taris.tui.app import TUIState, generate_reproducible_script

    st = TUIState(
        xc="mpse",
        elf_preset="MgO",
        n_poles=24,
        mt_mode="norman_charge",
        energy_spec="50,150,300",
    )
    script = generate_reproducible_script(st)
    assert "get_optical_poles('MgO', n_poles=24)" in script
    assert "xc='mpse'" in script
    assert "poles=poles" in script
    assert "mt_mode='norman_charge'" in script
