"""Setuptools + CMake builder that compiles and bundles libtaris into the Python package."""

from __future__ import annotations

import os
import pathlib
import shutil
import subprocess
import tempfile

from setuptools import setup
from setuptools.command.build_py import build_py as _build_py


class CMakeBuildPy(_build_py):
    """Compile libtaris via CMake during `pip install .` / wheel builds and bundle it in `taris/`."""

    def run(self) -> None:
        super().run()
        repo_root = pathlib.Path(__file__).resolve().parent
        pkg_out = pathlib.Path(self.build_lib) / "taris"
        pkg_out.mkdir(parents=True, exist_ok=True)

        env_lib = os.environ.get("TARIS_PREBUILT_LIB")
        if env_lib and pathlib.Path(env_lib).is_file():
            shutil.copy2(env_lib, pkg_out / pathlib.Path(env_lib).name)
            return

        with tempfile.TemporaryDirectory(prefix="taris_cmake_wheel_") as tmp_dir:
            bdir = pathlib.Path(tmp_dir)
            enable_cuda = os.environ.get("TARIS_ENABLE_CUDA", "ON")
            cfg_cmd = [
                "cmake",
                "-S",
                str(repo_root),
                "-B",
                str(bdir),
                "-DCMAKE_BUILD_TYPE=Release",
                "-DTARIS_BUILD_TESTS=OFF",
                f"-DTARIS_ENABLE_CUDA={enable_cuda}",
            ]
            subprocess.check_call(cfg_cmd)
            jobs = str(max(1, os.cpu_count() or 2))
            subprocess.check_call(["cmake", "--build", str(bdir), "--target", "taris", "-j", jobs])

            copied = False
            for pattern in ("libtaris.so", "libtaris.dylib", "taris.dll", "Release/taris.dll"):
                cand = bdir / pattern
                if cand.is_file():
                    # Resolve symlinks so a self-contained real shared object is packaged
                    shutil.copy2(cand.resolve(), pkg_out / cand.name)
                    copied = True
                    break
            if not copied:
                raise RuntimeError(f"CMake build succeeded in {bdir}, but libtaris shared library was not found.")


setup(cmdclass={"build_py": CMakeBuildPy})
