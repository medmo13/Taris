# Contributing to Taris

Thank you for your interest in contributing to **Taris**.

## Development Setup

```bash
git clone https://github.com/medmo13/Taris.git
cd Taris
cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
```

For CPU-only development without CUDA:

```bash
cmake -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DTARIS_ENABLE_CUDA=OFF
cmake --build build
```

## Verification Before Submitting a Pull Request

1. **C++ Unit Suite:**
   ```bash
   ctest --test-dir build --output-on-failure
   ```
2. **Python Verification & Hardening Suite:**
   ```bash
   PYTHONPATH=python python3 -m unittest discover -s tests/python -v
   ```
3. **Address & Undefined-Behavior Sanitizers (when modifying C++ code):**
   ```bash
   cmake -S . -B build_asan -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo -DTARIS_ENABLE_CUDA=OFF \
     -DCMAKE_CXX_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer" \
     -DCMAKE_EXE_LINKER_FLAGS="-fsanitize=address,undefined" \
     -DCMAKE_SHARED_LINKER_FLAGS="-fsanitize=address,undefined"
   cmake --build build_asan
   ctest --test-dir build_asan --output-on-failure
   ```
4. **Documentation:** If you add or modify public options in `Calculator`, `Cluster`, or `taris.h`, update the corresponding Markdown guides under `docs/` and add regression coverage under `tests/`.

## License

By contributing to `Taris`, you agree that your contributions are licensed under the **GNU General Public License v3.0 or later** ([LICENSE](LICENSE)).
