"""Zero-friction ctypes loader for libtaris.so."""

from __future__ import annotations

import ctypes
import os
import pathlib


def _locate_shared_library() -> pathlib.Path:
    env_path = os.environ.get("TARIS_LIB_PATH")
    if env_path:
        p = pathlib.Path(env_path)
        if p.is_file():
            return p
    here = pathlib.Path(__file__).resolve()
    repo_root = here.parents[2]
    candidates = [
        repo_root / "build" / "libtaris.so",
        repo_root / "libtaris.so",
        here.parent / "libtaris.so",
    ]
    for cand in candidates:
        if cand.is_file():
            return cand
    raise RuntimeError(
        "Could not locate libtaris.so. Build with `cmake -B build && cmake --build build` "
        "or set TARIS_LIB_PATH."
    )


def _load_lib() -> ctypes.CDLL:
    lib_path = _locate_shared_library()
    lib = ctypes.CDLL(str(lib_path))

    c_dbl_p = ctypes.POINTER(ctypes.c_double)

    lib.taris_version_string.argtypes = []
    lib.taris_version_string.restype = ctypes.c_char_p

    lib.taris_spherical_bessel_jy.argtypes = [
        ctypes.c_double,
        ctypes.c_int,
        c_dbl_p,
        c_dbl_p,
        c_dbl_p,
        c_dbl_p,
    ]
    lib.taris_spherical_bessel_jy.restype = ctypes.c_int

    lib.taris_square_well_phase_shifts.argtypes = [
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_int,
        c_dbl_p,
    ]
    lib.taris_square_well_phase_shifts.restype = ctypes.c_int

    lib.taris_phase_to_tmatrix.argtypes = [
        ctypes.c_size_t,
        c_dbl_p,
        c_dbl_p,
        c_dbl_p,
        c_dbl_p,
    ]
    lib.taris_phase_to_tmatrix.restype = None

    lib.taris_unitarity_residual.argtypes = [
        ctypes.c_size_t,
        c_dbl_p,
        c_dbl_p,
    ]
    lib.taris_unitarity_residual.restype = ctypes.c_double

    lib.taris_radial_phase_shifts_nr.argtypes = [
        ctypes.c_double,
        ctypes.c_size_t,
        c_dbl_p,
        c_dbl_p,
        ctypes.c_int,
        c_dbl_p,
    ]
    lib.taris_radial_phase_shifts_nr.restype = ctypes.c_int

    return lib


_LIB = _load_lib()


def get_lib() -> ctypes.CDLL:
    return _LIB


def version() -> str:
    return _LIB.taris_version_string().decode("ascii")
