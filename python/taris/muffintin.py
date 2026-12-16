"""Cluster construction, exchange-correlation self-energy, and Mattheiss muffin-tin models."""

from __future__ import annotations

import ctypes
from dataclasses import dataclass, field
from enum import IntEnum
from typing import Iterable, Sequence

import numpy as np

from ._lib import C_TarisTelemetry, get_lib
from .atomic import atomic_symbol_from_z, atomic_z_from_symbol
from .constants import ANGSTROM_TO_BOHR


class BackendMode(IntEnum):
    CPU = 0
    GPU = 1
    AUTO = 2


class PrecisionMode(IntEnum):
    FP64 = 0
    FP32 = 1
    MIXED = 2
    TENSOR_FP16 = 3


def parse_backend(backend: str | int | BackendMode) -> BackendMode:
    if isinstance(backend, BackendMode):
        return backend
    if isinstance(backend, int):
        return BackendMode(backend)
    key = backend.strip().lower().replace("-", "_")
    mapping = {"cpu": BackendMode.CPU, "gpu": BackendMode.GPU, "auto": BackendMode.AUTO}
    if key in mapping:
        return mapping[key]
    raise ValueError(f"Unknown backend: {backend!r}")


def parse_precision(precision: str | int | PrecisionMode) -> PrecisionMode:
    if isinstance(precision, PrecisionMode):
        return precision
    if isinstance(precision, int):
        return PrecisionMode(precision)
    key = precision.strip().lower().replace("-", "_")
    mapping = {
        "fp64": PrecisionMode.FP64,
        "double": PrecisionMode.FP64,
        "fp32": PrecisionMode.FP32,
        "single": PrecisionMode.FP32,
        "float": PrecisionMode.FP32,
        "mixed": PrecisionMode.MIXED,
        "tf32": PrecisionMode.MIXED,
        "tensor_fp16": PrecisionMode.TENSOR_FP16,
        "fp16": PrecisionMode.TENSOR_FP16,
        "tensor": PrecisionMode.TENSOR_FP16,
    }
    if key in mapping:
        return mapping[key]
    raise ValueError(f"Unknown precision: {precision!r}")


class XcType(IntEnum):
    XALPHA_REAL = 0
    DIRAC_HARA_REAL = 1
    HEDIN_LUNDQVIST_REAL = 2
    DIRAC_HARA_COMPLEX = 3
    HEDIN_LUNDQVIST_COMPLEX = 4


_XC_ALIASES: dict[str, XcType] = {
    "xalpha": XcType.XALPHA_REAL,
    "xalpha_real": XcType.XALPHA_REAL,
    "slater": XcType.XALPHA_REAL,
    "dh_real": XcType.DIRAC_HARA_REAL,
    "dirac_hara_real": XcType.DIRAC_HARA_REAL,
    "dirac_hara": XcType.DIRAC_HARA_REAL,
    "hl_real": XcType.HEDIN_LUNDQVIST_REAL,
    "hedin_lundqvist_real": XcType.HEDIN_LUNDQVIST_REAL,
    "real_hl": XcType.HEDIN_LUNDQVIST_REAL,
    "dh_complex": XcType.DIRAC_HARA_COMPLEX,
    "dirac_hara_complex": XcType.DIRAC_HARA_COMPLEX,
    "hl": XcType.HEDIN_LUNDQVIST_COMPLEX,
    "hl_complex": XcType.HEDIN_LUNDQVIST_COMPLEX,
    "hedin_lundqvist": XcType.HEDIN_LUNDQVIST_COMPLEX,
    "hedin_lundqvist_complex": XcType.HEDIN_LUNDQVIST_COMPLEX,
    "complex_hl": XcType.HEDIN_LUNDQVIST_COMPLEX,
}


def parse_xc_mode(xc: str | int | XcType) -> XcType:
    if isinstance(xc, XcType):
        return xc
    if isinstance(xc, int):
        return XcType(xc)
    key = xc.strip().lower().replace("-", "_").replace(" ", "_")
    if key in _XC_ALIASES:
        return _XC_ALIASES[key]
    raise ValueError(f"Unknown exchange-correlation mode: {xc!r}")


@dataclass
class Cluster:
    """Atomic cluster geometry and site-level electronic configuration."""

    symbols: list[str]
    positions_angstrom: np.ndarray
    absorber_index: int = 0
    ionicity: np.ndarray | None = None
    charge_relaxation: np.ndarray | None = None
    core_hole_labels: list[str | None] | None = None
    r_mt_angstrom: np.ndarray | None = None

    def __post_init__(self) -> None:
        self.symbols = [str(s) for s in self.symbols]
        self.positions_angstrom = np.ascontiguousarray(self.positions_angstrom, dtype=np.float64)
        n = len(self.symbols)
        if n == 0:
            raise ValueError("Cluster must contain at least one atom.")
        if self.positions_angstrom.shape != (n, 3):
            raise ValueError(
                f"Expected positions shape ({n}, 3), got {self.positions_angstrom.shape}"
            )
        if not np.all(np.isfinite(self.positions_angstrom)):
            raise ValueError("Cluster atomic positions must be finite.")
        if n >= 2 and np.unique(np.round(self.positions_angstrom, 5), axis=0).shape[0] < n:
            raise ValueError("Duplicate or overlapping atomic positions detected.")
        if not (0 <= self.absorber_index < n):
            raise ValueError(f"absorber_index={self.absorber_index} out of bounds for n={n}")

    @property
    def n_atoms(self) -> int:
        return len(self.symbols)

    @property
    def atomic_numbers(self) -> np.ndarray:
        return np.array([atomic_z_from_symbol(s) for s in self.symbols], dtype=np.int32)

    @property
    def positions_bohr(self) -> np.ndarray:
        return self.positions_angstrom * ANGSTROM_TO_BOHR

    @classmethod
    def from_ase(
        cls,
        atoms,
        absorber_index: int = 0,
        core_hole_label: str | None = None,
        charge_relaxation: bool = True,
    ) -> "Cluster":
        """Build a Cluster from an ASE Atoms object (duck-typed, no hard ASE dependency)."""
        symbols = list(atoms.get_chemical_symbols())
        pos = np.asarray(atoms.get_positions(), dtype=np.float64)
        n = len(symbols)
        holes: list[str | None] | None = None
        if core_hole_label is not None:
            holes = [None] * n
            holes[absorber_index] = core_hole_label
        crelax = np.ones(n, dtype=np.int32) if charge_relaxation else np.zeros(n, dtype=np.int32)
        return cls(
            symbols=symbols,
            positions_angstrom=pos,
            absorber_index=absorber_index,
            charge_relaxation=crelax,
            core_hole_labels=holes,
        )


def make_fcc_cluster(
    symbol: str,
    lattice_constant_angstrom: float,
    radius_angstrom: float,
    core_hole_label: str | None = "2p",
    charge_relaxation: bool = True,
) -> Cluster:
    """Generate a spherical FCC cluster centered on the absorber at (0, 0, 0)."""
    a = float(lattice_constant_angstrom)
    max_h = int(np.ceil(radius_angstrom / (0.5 * a))) + 1
    pts: list[tuple[float, float, float]] = []
    basis = ((0.0, 0.0, 0.0), (0.0, 0.5, 0.5), (0.5, 0.0, 0.5), (0.5, 0.5, 0.0))
    r2_max = (radius_angstrom + 1e-9) ** 2
    for i in range(-max_h, max_h + 1):
        for j in range(-max_h, max_h + 1):
            for k in range(-max_h, max_h + 1):
                for bx, by, bz in basis:
                    x = (i + bx) * a
                    y = (j + by) * a
                    z = (k + bz) * a
                    r2 = x * x + y * y + z * z
                    if r2 <= r2_max:
                        pts.append((r2, x, y, z))
    pts.sort(key=lambda t: t[0])
    coords = np.array([(x, y, z) for _, x, y, z in pts], dtype=np.float64)
    n = len(coords)
    holes: list[str | None] | None = None
    if core_hole_label is not None:
        holes = [None] * n
        holes[0] = core_hole_label
    crelax = np.ones(n, dtype=np.int32) if charge_relaxation else np.zeros(n, dtype=np.int32)
    return Cluster(
        symbols=[symbol] * n,
        positions_angstrom=coords,
        absorber_index=0,
        charge_relaxation=crelax,
        core_hole_labels=holes,
    )


def eval_exchange_correlation(
    xc: str | int | XcType,
    rs_bohr: float,
    e_above_ef_ry: float,
    alpha_xalpha: float = 2.0 / 3.0,
) -> tuple[float, float]:
    """Evaluate exchange-correlation self-energy (V_re_Ry, |V_im|_Ry) at given (rs, E - Ef)."""
    lib = get_lib()
    mode = int(parse_xc_mode(xc))
    re = ctypes.c_double(0.0)
    im = ctypes.c_double(0.0)
    lib.taris_eval_xc(
        mode,
        float(rs_bohr),
        float(e_above_ef_ry),
        float(alpha_xalpha),
        ctypes.byref(re),
        ctypes.byref(im),
    )
    return float(re.value), float(im.value)


def lowdin_average(
    r_src: np.ndarray,
    f_src: np.ndarray,
    distance_bohr: float,
    r_dst: np.ndarray | None = None,
    is_rho_rad: bool = False,
) -> np.ndarray:
    """Compute exact Lowdin alpha_0 spherical average on a logarithmic radial grid."""
    lib = get_lib()
    r_s = np.ascontiguousarray(r_src, dtype=np.float64)
    f_s = np.ascontiguousarray(f_src, dtype=np.float64)
    r_d = r_s if r_dst is None else np.ascontiguousarray(r_dst, dtype=np.float64)
    out = np.zeros_like(r_d)
    lib.taris_lowdin_average(
        r_s.size,
        r_s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        f_s.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        float(distance_bohr),
        r_d.size,
        r_d.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        1 if is_rho_rad else 0,
        out.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
    )
    return out


@dataclass
class PrototypePotential:
    """Symmetry-unique site muffin-tin data on its stretched logarithmic grid."""

    proto_index: int
    z: int
    symbol: str
    r_mt_bohr: float
    r_ws_bohr: float
    r_bohr: np.ndarray
    rho_rad: np.ndarray
    v_coul_ry: np.ndarray
    _parent: "MuffinTinResult" = field(repr=False)

    def eval_potential(self, e_kin_ry: float, gamma_ry: float = 0.0) -> tuple[np.ndarray, np.ndarray, float, float]:
        """Evaluate total muffin-tin potential (V_re, |V_im|, V0_re, |V0_im|) at E_kin [Ry]."""
        return self._parent.eval_prototype_potential(self.proto_index, e_kin_ry, gamma_ry)


@dataclass
class MuffinTinResult:
    """Complete cluster muffin-tin potential model (FP64)."""

    n_atoms: int
    n_prototypes: int
    atom_to_proto: np.ndarray
    v_cons_ry: float
    rho_int: float
    rs_int: float
    ef_tr_ry: float
    xc_mode: XcType
    prototypes: list[PrototypePotential]
    _handle: int = field(repr=False)
    telemetry: dict[str, int | float | str] = field(default_factory=dict)

    def eval_prototype_potential(
        self, proto_idx: int, e_kin_ry: float, gamma_ry: float = 0.0
    ) -> tuple[np.ndarray, np.ndarray, float, float]:
        if not self._handle:
            raise RuntimeError("MuffinTinResult C handle has already been freed.")
        if not (0 <= proto_idx < self.n_prototypes):
            raise IndexError(f"proto_idx={proto_idx} out of range [0, {self.n_prototypes})")
        lib = get_lib()
        nr = self.prototypes[proto_idx].r_bohr.size
        v_re = np.empty(nr, dtype=np.float64)
        v_im = np.empty(nr, dtype=np.float64)
        v0_re = ctypes.c_double(0.0)
        v0_im = ctypes.c_double(0.0)
        rc = lib.taris_mt_eval_proto_potential(
            ctypes.c_void_p(self._handle),
            proto_idx,
            float(e_kin_ry),
            float(gamma_ry),
            v_re.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            v_im.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
            ctypes.byref(v0_re),
            ctypes.byref(v0_im),
        )
        if rc != 0:
            raise RuntimeError(f"taris_mt_eval_proto_potential failed with code {rc}")
        return v_re, v_im, float(v0_re.value), float(v0_im.value)

    def __del__(self) -> None:
        handle = getattr(self, "_handle", None)
        if handle:
            try:
                get_lib().taris_free_muffintin(ctypes.c_void_p(handle))
            except Exception:
                pass
            self._handle = 0


def build_muffintin(
    cluster: Cluster,
    xc: str | int | XcType = "hl",
    radius_overlapping: float = 0.0,
    hydrogen_radius_bohr: float = 0.9 * ANGSTROM_TO_BOHR,
    alpha_xalpha: float = 2.0 / 3.0,
    backend: str | int | BackendMode = "cpu",
    precision: str | int | PrecisionMode = "fp64",
) -> MuffinTinResult:
    """Build Mattheiss overlapped muffin-tin potential for a Cluster (CPU OpenMP or CUDA sm_86 GPU)."""
    lib = get_lib()
    n = cluster.n_atoms
    z_arr = np.ascontiguousarray(cluster.atomic_numbers, dtype=np.int32)
    pos_b = np.ascontiguousarray(cluster.positions_bohr, dtype=np.float64)
    x_b = np.ascontiguousarray(pos_b[:, 0])
    y_b = np.ascontiguousarray(pos_b[:, 1])
    z_b = np.ascontiguousarray(pos_b[:, 2])

    is_abs = np.zeros(n, dtype=np.int32)
    is_abs[cluster.absorber_index] = 1

    ion_arr = (
        np.zeros(n, dtype=np.float64)
        if cluster.ionicity is None
        else np.ascontiguousarray(cluster.ionicity, dtype=np.float64)
    )
    crelax_arr = (
        np.ones(n, dtype=np.int32)
        if cluster.charge_relaxation is None
        else np.ascontiguousarray(cluster.charge_relaxation, dtype=np.int32)
    )

    holes_ptr = None
    c_holes = None
    if cluster.core_hole_labels is not None:
        c_holes = (ctypes.c_char_p * n)()
        for i, h in enumerate(cluster.core_hole_labels):
            c_holes[i] = None if h is None else h.encode("ascii")
        holes_ptr = c_holes

    r_mt_arr = None
    r_mt_ptr = ctypes.POINTER(ctypes.c_double)()
    if cluster.r_mt_angstrom is not None:
        r_mt_arr = np.ascontiguousarray(np.asarray(cluster.r_mt_angstrom, dtype=np.float64) * ANGSTROM_TO_BOHR)
        r_mt_ptr = r_mt_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double))

    xc_enum = parse_xc_mode(xc)
    be_enum = parse_backend(backend)
    prec_enum = parse_precision(precision)
    tel = C_TarisTelemetry()
    err = ctypes.c_int(0)
    handle = lib.taris_build_muffintin_ex(
        n,
        z_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        x_b.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        y_b.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        z_b.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        is_abs.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        ion_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_double)),
        crelax_arr.ctypes.data_as(ctypes.POINTER(ctypes.c_int)),
        holes_ptr if holes_ptr is not None else ctypes.POINTER(ctypes.c_char_p)(),
        r_mt_ptr,
        int(xc_enum),
        float(radius_overlapping),
        float(hydrogen_radius_bohr),
        float(alpha_xalpha),
        int(be_enum),
        int(prec_enum),
        ctypes.byref(tel),
        ctypes.byref(err),
    )
    if err.value != 0 or not handle:
        raise RuntimeError(f"taris_build_muffintin_ex failed with code {err.value}")

    n_proto = int(lib.taris_mt_n_prototypes(ctypes.c_void_p(handle)))
    a2p = np.array(
        [int(lib.taris_mt_atom_to_proto(ctypes.c_void_p(handle), i)) for i in range(n)],
        dtype=np.int64,
    )

    res = MuffinTinResult(
        n_atoms=int(lib.taris_mt_n_atoms(ctypes.c_void_p(handle))),
        n_prototypes=n_proto,
        atom_to_proto=a2p,
        v_cons_ry=float(lib.taris_mt_v_cons_ry(ctypes.c_void_p(handle))),
        rho_int=float(lib.taris_mt_rho_int(ctypes.c_void_p(handle))),
        rs_int=float(lib.taris_mt_rs_int(ctypes.c_void_p(handle))),
        ef_tr_ry=float(lib.taris_mt_ef_tr_ry(ctypes.c_void_p(handle))),
        xc_mode=xc_enum,
        prototypes=[],
        _handle=int(handle),
        telemetry=tel.to_dict(),
    )

    for p in range(n_proto):
        nr = int(lib.taris_mt_proto_nr(ctypes.c_void_p(handle), p))
        z_val = int(lib.taris_mt_proto_z(ctypes.c_void_p(handle), p))
        r_ptr = lib.taris_mt_proto_r_ptr(ctypes.c_void_p(handle), p)
        rho_ptr = lib.taris_mt_proto_rho_rad_ptr(ctypes.c_void_p(handle), p)
        v_ptr = lib.taris_mt_proto_v_coul_ry_ptr(ctypes.c_void_p(handle), p)
        res.prototypes.append(
            PrototypePotential(
                proto_index=p,
                z=z_val,
                symbol=atomic_symbol_from_z(z_val),
                r_mt_bohr=float(lib.taris_mt_proto_r_mt(ctypes.c_void_p(handle), p)),
                r_ws_bohr=float(lib.taris_mt_proto_r_ws(ctypes.c_void_p(handle), p)),
                r_bohr=np.ctypeslib.as_array(r_ptr, shape=(nr,)).copy(),
                rho_rad=np.ctypeslib.as_array(rho_ptr, shape=(nr,)).copy(),
                v_coul_ry=np.ctypeslib.as_array(v_ptr, shape=(nr,)).copy(),
                _parent=res,
            )
        )

    return res
