# Installation

## Requirements

| Dependency | Minimum Version | Notes |
|---|---|---|
| C++ Compiler | C++20 (`g++ >= 11` or `clang++ >= 14`) | OpenMP recommended for multi-core CPU |
| Build System | `cmake >= 3.20`, `ninja` (or `make`) | — |
| Python | `python >= 3.10`, `numpy >= 1.24` | Standard library `ctypes` binding |
| CUDA Toolkit | `11.8+` (optional) | Auto-detected; disable with `-DTARIS_ENABLE_CUDA=OFF` |

## Building from Source

=== "Auto (CPU + CUDA if available)"

    ```bash
    git clone https://github.com/medmo13/Taris.git
    cd Taris
    cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
    cmake --build build
    ```

=== "CPU Only (OpenMP)"

    ```bash
    git clone https://github.com/medmo13/Taris.git
    cd Taris
    cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DTARIS_ENABLE_CUDA=OFF
    cmake --build build
    ```

## Verifying the Build

```bash
ctest --test-dir build --output-on-failure
PYTHONPATH=python python3 -m unittest discover -s tests/python -v
```

!!! tip "Python Path & Editable Usage"
    Set `PYTHONPATH=/path/to/Taris/python` or install in editable mode with `pip install --no-build-isolation -e .`. The Python wrapper locates `build/libtaris.so` automatically from the repository root (or via the `TARIS_LIB_PATH` environment variable).
