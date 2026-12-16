"""High-level clean-sheet Calculator API and universal spectroscopy exporters."""

from __future__ import annotations

import pathlib
from dataclasses import dataclass, field
from typing import Any, Callable, Mapping, Sequence

import numpy as np

from .constants import BOHR_TO_ANGSTROM, EV_TO_RY
from .continuum import TMatrixResult, compute_tmatrix, parse_lmax_mode, parse_relativity
from .imfp import resolve_imfp_angstrom
from .io import edac as io_edac
from .io import mscd as io_mscd
from .io import msspec as io_msspec
from .muffintin import Cluster, MuffinTinResult, build_muffintin, parse_backend, parse_precision, parse_xc_mode
from .radial import RadialIntegralsResult, compute_radial_integrals, parse_spectroscopy


@dataclass
class TarisResult:
    """Complete single-site potential, continuum t-matrix, and radial integral output."""

    cluster: Cluster
    muffintin: MuffinTinResult
    tmatrix: TMatrixResult
    radial: RadialIntegralsResult | None
    relativity: str
    spectroscopy: str
    xc: str
    level: str | None
    telemetry: dict[str, object] = field(default_factory=dict)

    def export_msspec(
        self,
        folder: str | pathlib.Path,
        proto_rep_atoms: Sequence[int] | None = None,
        write_cluster: bool = True,
    ) -> dict[str, pathlib.Path]:
        """Export fort.35 (tmatrix.tl), fort.55 (tmatrix.rad), and cluster.clu to `folder`."""
        out_dir = pathlib.Path(folder)
        out_dir.mkdir(parents=True, exist_ok=True)
        mt = self.muffintin
        tm = self.tmatrix

        # Conjugate (k, t_l) into MsSpec/PHAGEN e^{-ikr} outgoing-wave convention
        k_angs_ph = np.conj(tm.k_eff) / BOHR_TO_ANGSTROM
        if proto_rep_atoms is None:
            proto_map = list(range(mt.n_prototypes))
        else:
            proto_map = [int(mt.atom_to_proto[int(a)]) for a in proto_rep_atoms]
        n_e = tm.n_energies
        tl_ph = [[np.conj(tm.table[ie][ip].t) for ie in range(n_e)] for ip in proto_map]
        tl_spin = None
        if self.relativity.lower() == "so":
            tl_spin = [[np.conj(tm.table[ie][ip].t_minus) for ie in range(n_e)] for ip in proto_map]

        tl_path = out_dir / "tmatrix.tl"
        f35_path = out_dir / "fort.35"
        ipot = 1 if self.relativity.lower() == "nr" else (2 if self.relativity.lower() == "sr" else 3)
        for p in (tl_path, f35_path):
            io_msspec.write_tmatrix_tl(
                p,
                k_angs_ph,
                tl_ph,
                energies_ev=tm.energies_ev,
                itl=1,
                ipot=ipot,
                lmax_mode=int(tm.lmax_mode),
                tl_spin=tl_spin,
            )

        clu_path = out_dir / "cluster.clu"
        if write_cluster:
            io_msspec.write_cluster_clu(
                clu_path,
                self.cluster.positions_angstrom,
                mt.atom_to_proto + 1,
                symbols=self.cluster.symbols,
                ipha=1,
            )

        rad_path = out_dir / "tmatrix.rad"
        f55_path = out_dir / "fort.55"
        if self.radial is not None:
            l0 = self.radial.l0
            t_e1 = np.zeros((n_e, 2), dtype=np.complex128)
            t_e2 = np.zeros((n_e, 3), dtype=np.complex128)
            t_e1_so = np.zeros((n_e, 2), dtype=np.complex128)
            t_e2_so = np.zeros((n_e, 3), dtype=np.complex128)
            abs_p = self.radial.proto_idx
            for ie in range(n_e):
                ent = tm.table[ie][abs_p]
                lu = ent.lmax_used
                if l0 - 1 >= 0 and l0 - 1 <= lu:
                    t_e1[ie, 0] = ent.t[l0 - 1]
                    t_e1_so[ie, 0] = ent.t_minus[l0 - 1]
                if l0 + 1 <= lu:
                    t_e1[ie, 1] = ent.t[l0 + 1]
                    t_e1_so[ie, 1] = ent.t_minus[l0 + 1]
                if l0 - 2 >= 0 and l0 - 2 <= lu:
                    t_e2[ie, 0] = ent.t[l0 - 2]
                    t_e2_so[ie, 0] = ent.t_minus[l0 - 2]
                if l0 <= lu:
                    t_e2[ie, 1] = ent.t[l0]
                    t_e2_so[ie, 1] = ent.t_minus[l0]
                if l0 + 2 <= lu:
                    t_e2[ie, 2] = ent.t[l0 + 2]
                    t_e2_so[ie, 2] = ent.t_minus[l0 + 2]

            for p in (rad_path, f55_path):
                io_msspec.write_tmatrix_rad(
                    p,
                    tm.k_eff,
                    self.radial.e1,
                    self.radial.e2,
                    t_e1,
                    t_e2,
                    relativity=self.relativity,
                    spectroscopy=self.spectroscopy,
                    e1_so=self.radial.e1_so,
                    e2_so=self.radial.e2_so,
                    t_e1_so=t_e1_so,
                    t_e2_so=t_e2_so,
                )

        return {"tmatrix.tl": tl_path, "fort.35": f35_path, "tmatrix.rad": rad_path, "fort.55": f55_path, "cluster.clu": clu_path}

    def export_edac(self, folder: str | pathlib.Path, comp: str = "tmatrix") -> dict[str, pathlib.Path]:
        """Export EDAC external phases/tmatrix files (`phases_proto_*.dat`) in canonical e^{+ikr} convention."""
        out_dir = pathlib.Path(folder)
        out_dir.mkdir(parents=True, exist_ok=True)
        tm = self.tmatrix
        n_e = tm.n_energies
        k_angs = np.real(tm.k_eff) / BOHR_TO_ANGSTROM
        lmax = tm.max_l_global
        nl = lmax + 1
        rel_l = self.relativity.lower()
        mode = "so" if rel_l == "so" else "regular"
        n_c = 2 if mode == "so" else 1

        exported: dict[str, pathlib.Path] = {}
        for ip, proto in enumerate(self.muffintin.prototypes):
            arr = np.zeros((n_e, n_c, nl), dtype=np.complex128)
            for ie in range(n_e):
                ent = tm.table[ie][ip]
                lu = ent.lmax_used + 1
                if comp == "tmatrix":
                    arr[ie, 0, :lu] = ent.t
                    if n_c == 2:
                        arr[ie, 1, :lu] = ent.t_minus
                else:
                    arr[ie, 0, :lu] = ent.delta
                    if n_c == 2:
                        arr[ie, 1, :lu] = ent.delta_minus if hasattr(ent, "delta_minus") else ent.delta
            fname = out_dir / f"phases_proto_{ip}_{proto.symbol.strip()}.dat"
            io_edac.write_phases(fname, k_angs, arr, mode=mode, comp=comp, units="k(A)")
            exported[f"proto_{ip}"] = fname
        if self.radial is not None and self.spectroscopy.upper() != "LEED":
            rfile = out_dir / f"rmat_{self.level or 'core'}.dat"
            io_edac.write_rmat(rfile, k_angs, self.radial.e1, l0=self.radial.l0, units="k(A)")
            exported["rmat"] = rfile
        return exported

    def export_mscd(self, folder: str | pathlib.Path) -> dict[str, pathlib.Path]:
        """Export MSCD `ps_*.txt` (datakind 711) and `rm_*.txt` (datakind 721) files."""
        out_dir = pathlib.Path(folder)
        out_dir.mkdir(parents=True, exist_ok=True)
        tm = self.tmatrix
        n_e = tm.n_energies
        k_angs = np.real(tm.k_eff) / BOHR_TO_ANGSTROM
        lmax = tm.max_l_global
        nl = lmax + 1
        exported: dict[str, pathlib.Path] = {}

        for ip, proto in enumerate(self.muffintin.prototypes):
            phases = np.zeros((n_e, nl), dtype=np.float64)
            for ie in range(n_e):
                ent = tm.table[ie][ip]
                phases[ie, : ent.lmax_used + 1] = np.real(ent.delta)
            # Ensure phase shifts vary continuously vs energy without pi branch jumps for MSCD splines
            if n_e >= 2:
                for l in range(nl):
                    phases[:, l] = np.unwrap(2.0 * phases[:, l]) * 0.5
            pfile = out_dir / f"ps_proto_{ip}_{proto.symbol.strip()}.txt"
            io_mscd.write_phase_file(pfile, k_angs, phases, title=f"{proto.symbol.strip()} phase shifts (Taris)")
            exported[f"ps_{ip}"] = pfile

        if self.radial is not None and self.spectroscopy.upper() != "LEED":
            rp1 = np.abs(self.radial.e1[:, 1])
            pp1 = np.unwrap(np.angle(-self.radial.e1[:, 1]))
            rm1 = np.abs(self.radial.e1[:, 0]) if self.radial.l0 >= 1 else None
            pm1 = np.unwrap(np.angle(-self.radial.e1[:, 0])) if self.radial.l0 >= 1 else None
            rfile = out_dir / f"rm_{self.level or 'core'}.txt"
            io_mscd.write_radma_file(
                rfile,
                k_angs,
                rp1,
                pp1,
                r_lm1=rm1,
                phase_lm1=pm1,
                title=f"{self.cluster.symbols[self.cluster.absorber_index]} {self.level} radial matrix (Taris)",
            )
            exported["radma"] = rfile
        return exported


class Calculator:
    """High-level Taris calculator for clean-sheet scattering and radial integrals (CPU / CUDA sm_86)."""

    def __init__(
        self,
        spectroscopy: str = "PED",
        xc: str = "hl",
        relativity: str = "sr",
        lmax_mode: str = "true_ke",
        imposed_lmax: int = 15,
        max_tl: int = 40,
        tl_threshold: float = 1e-4,
        gamma_ev: float = 0.0,
        radius_overlapping: float = 0.0,
        hydrogen_radius_angstrom: float = 0.9,
        alpha_xalpha: float = 2.0 / 3.0,
        backend: str = "cpu",
        precision: str = "fp64",
        imfp: str | float | Sequence[float] | Callable[[np.ndarray], np.ndarray] | None = None,
        imfp_params: Mapping[str, Any] | None = None,
    ) -> None:
        parse_spectroscopy(spectroscopy)
        parse_xc_mode(xc)
        parse_relativity(relativity)
        parse_lmax_mode(lmax_mode)
        parse_backend(backend)
        parse_precision(precision)
        self.spectroscopy = spectroscopy
        self.xc = xc
        self.relativity = relativity
        self.lmax_mode = lmax_mode
        self.imposed_lmax = imposed_lmax
        self.max_tl = max_tl
        self.tl_threshold = tl_threshold
        self.gamma_ev = gamma_ev
        self.radius_overlapping = radius_overlapping
        self.hydrogen_radius_angstrom = hydrogen_radius_angstrom
        self.alpha_xalpha = alpha_xalpha
        self.backend = backend
        self.precision = precision
        self.imfp = imfp
        self.imfp_params = imfp_params

    def calculate(
        self,
        cluster: Cluster,
        kinetic_energy: float | Sequence[float],
        level: str | None = "2p",
    ) -> TarisResult:
        if np.ndim(kinetic_energy) == 0:
            energies_ev = np.array([float(kinetic_energy)], dtype=np.float64)
        else:
            energies_ev = np.asarray(kinetic_energy, dtype=np.float64)
        if (
            energies_ev.ndim != 1
            or energies_ev.size == 0
            or not np.all(np.isfinite(energies_ev))
            or np.any(energies_ev <= 0.0)
        ):
            raise ValueError("kinetic_energy must contain finite positive values in eV.")

        spec_up = self.spectroscopy.strip().upper()
        hole_label = None if spec_up == "LEED" else level

        # Ensure absorber site has requested core hole in cluster specification
        cl = cluster
        if hole_label is not None and (
            cl.core_hole_labels is None or cl.core_hole_labels[cl.absorber_index] != hole_label
        ):
            holes = list(cl.core_hole_labels) if cl.core_hole_labels is not None else [None] * cl.n_atoms
            holes[cl.absorber_index] = hole_label
            cl = Cluster(
                symbols=cl.symbols,
                positions_angstrom=cl.positions_angstrom,
                absorber_index=cl.absorber_index,
                ionicity=cl.ionicity,
                charge_relaxation=cl.charge_relaxation,
                core_hole_labels=holes,
                r_mt_angstrom=cl.r_mt_angstrom,
            )

        from .constants import ANGSTROM_TO_BOHR
        mt = build_muffintin(
            cl,
            xc=self.xc,
            radius_overlapping=self.radius_overlapping,
            hydrogen_radius_bohr=self.hydrogen_radius_angstrom * ANGSTROM_TO_BOHR,
            alpha_xalpha=self.alpha_xalpha,
            backend=self.backend,
            precision=self.precision,
        )
        imfp_override = resolve_imfp_angstrom(
            self.imfp, energies_ev, cl.symbols, imfp_params=self.imfp_params
        )
        tm = compute_tmatrix(
            mt,
            energies_ev=energies_ev,
            relativity=self.relativity,
            lmax_mode=self.lmax_mode,
            imposed_lmax=self.imposed_lmax,
            max_tl=self.max_tl,
            tl_threshold=self.tl_threshold,
            gamma_ev=self.gamma_ev,
            backend=self.backend,
            precision=self.precision,
            imfp_override_angstrom=imfp_override,
        )

        abs_proto = int(mt.atom_to_proto[cl.absorber_index])
        rad = None
        if spec_up != "LEED":
            rad = compute_radial_integrals(
                mt,
                tm,
                level=hole_label or "1s",
                spectroscopy=self.spectroscopy,
                absorber_proto_idx=abs_proto,
            )

        tel = {
            "mt_backend_used": mt.telemetry.get("backend_used", "cpu"),
            "cont_backend_used": tm.telemetry.get("backend_used", "cpu"),
            "precision_used": tm.telemetry.get("precision_used", self.precision),
            "promoted_l_count": tm.telemetry.get("promoted_l_count", 0),
            "mt_gpu_ms": mt.telemetry.get("mt_gpu_ms", 0.0),
            "cont_gpu_ms": tm.telemetry.get("cont_gpu_ms", 0.0),
            "peak_vram_mb": max(
                float(mt.telemetry.get("peak_vram_mb", 0.0)),
                float(tm.telemetry.get("peak_vram_mb", 0.0)),
            ),
            "max_unitarity_err": float(tm.telemetry.get("max_unitarity_err", 0.0)),
        }

        return TarisResult(
            cluster=cl,
            muffintin=mt,
            tmatrix=tm,
            radial=rad,
            relativity=self.relativity,
            spectroscopy=self.spectroscopy,
            xc=self.xc,
            level=hole_label,
            telemetry=tel,
        )
