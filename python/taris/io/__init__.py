"""Cross-code scattering and spectroscopy I/O adapters (MsSpec, EDAC, MSCD, NOMAD/NeXus HDF5)."""

from . import edac, hdf5, mscd, msspec

__all__ = ["msspec", "edac", "mscd", "hdf5"]
