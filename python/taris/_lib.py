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
    c_int_p = ctypes.POINTER(ctypes.c_int)
    c_void_p = ctypes.c_void_p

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

    # Atomic SCF bindings (v0.2.0)
    lib.taris_atomic_z_from_symbol.argtypes = [ctypes.c_char_p]
    lib.taris_atomic_z_from_symbol.restype = ctypes.c_int

    lib.taris_atomic_symbol_from_z.argtypes = [ctypes.c_int]
    lib.taris_atomic_symbol_from_z.restype = ctypes.c_char_p

    lib.taris_solve_atom.argtypes = [
        ctypes.c_int,
        ctypes.c_char_p,
        ctypes.c_int,
        ctypes.c_double,
        ctypes.c_int,
        ctypes.c_double,
        c_int_p,
    ]
    lib.taris_solve_atom.restype = c_void_p

    lib.taris_free_atom.argtypes = [c_void_p]
    lib.taris_free_atom.restype = None

    lib.taris_atom_z.argtypes = [c_void_p]
    lib.taris_atom_z.restype = ctypes.c_int

    lib.taris_atom_converged.argtypes = [c_void_p]
    lib.taris_atom_converged.restype = ctypes.c_int

    lib.taris_atom_iterations.argtypes = [c_void_p]
    lib.taris_atom_iterations.restype = ctypes.c_int

    lib.taris_atom_residual.argtypes = [c_void_p]
    lib.taris_atom_residual.restype = ctypes.c_double

    lib.taris_atom_total_electrons.argtypes = [c_void_p]
    lib.taris_atom_total_electrons.restype = ctypes.c_double

    lib.taris_atom_nr.argtypes = [c_void_p]
    lib.taris_atom_nr.restype = ctypes.c_size_t

    lib.taris_atom_r_ptr.argtypes = [c_void_p]
    lib.taris_atom_r_ptr.restype = c_dbl_p

    lib.taris_atom_rho_rad_ptr.argtypes = [c_void_p]
    lib.taris_atom_rho_rad_ptr.restype = c_dbl_p

    lib.taris_atom_v_coul_ry_ptr.argtypes = [c_void_p]
    lib.taris_atom_v_coul_ry_ptr.restype = c_dbl_p

    lib.taris_atom_v_total_ry_ptr.argtypes = [c_void_p]
    lib.taris_atom_v_total_ry_ptr.restype = c_dbl_p

    lib.taris_atom_n_orbitals.argtypes = [c_void_p]
    lib.taris_atom_n_orbitals.restype = ctypes.c_size_t

    lib.taris_atom_orbital_meta.argtypes = [
        c_void_p,
        ctypes.c_size_t,
        c_int_p,
        c_int_p,
        c_int_p,
        c_dbl_p,
        c_dbl_p,
    ]
    lib.taris_atom_orbital_meta.restype = ctypes.c_int

    lib.taris_atom_orbital_p_ptr.argtypes = [c_void_p, ctypes.c_size_t]
    lib.taris_atom_orbital_p_ptr.restype = c_dbl_p

    lib.taris_atom_orbital_q_ptr.argtypes = [c_void_p, ctypes.c_size_t]
    lib.taris_atom_orbital_q_ptr.restype = c_dbl_p

    return lib


_LIB = _load_lib()


def get_lib() -> ctypes.CDLL:
    return _LIB


def version() -> str:
    return _LIB.taris_version_string().decode("ascii")
