# Verification & Testing

`Taris` includes both native C++ unit tests (`CTest`) and a comprehensive Python verification suite covering analytical physics, full periodic-table convergence, geometric invariances, adversarial input checks, and optional external solver parity.

## Running the Test Suites

=== "Standard Release"

    ```bash
    ctest --test-dir build --output-on-failure
    PYTHONPATH=python python3 -m unittest discover -s tests/python -v
    ```

=== "Address & Undefined-Behavior Sanitizers"

    ```bash
    cmake -S . -B build_asan -G Ninja -DCMAKE_BUILD_TYPE=RelWithDebInfo \
      -DTARIS_ENABLE_CUDA=OFF \
      -DCMAKE_CXX_FLAGS="-fsanitize=address,undefined -fno-omit-frame-pointer" \
      -DCMAKE_EXE_LINKER_FLAGS="-fsanitize=address,undefined" \
      -DCMAKE_SHARED_LINKER_FLAGS="-fsanitize=address,undefined"
    cmake --build build_asan
    ctest --test-dir build_asan --output-on-failure
    ```

## Verification Coverage

| Suite / Area | What Is Verified |
|---|---|
| **C++ `CTest` (`5` targets)** | Complex spherical Bessel Wronskians, atomic Dirac–Slater SCF, Löwdin overlaps, NR/SR/SO continuum unitarity, $E1$/$E2$ selection rules; clean under `ASan + UBSan`. |
| **Analytical & MMS Oracles** | Complex absorbing square well, Dirac $-100\;\mathrm{Ry}$ well ($\ell=0\dots 8$), hydrogenic Dirac–Sommerfeld eigenvalues & Coulomb/Stobbe dipole amplitudes, reflectionless Pöschl–Teller phase shifts, Slater Löwdin integral, and Method of Manufactured Solutions ($\mathcal{O}(h^{4.02})$ RK4 convergence). |
| **Periodic Table (`Z = 1..103`)** | Relativistic Dirac–Fock–Slater SCF convergence, radial charge neutrality ($\Delta Q \le 8.8\times 10^{-7}$), and bound spinor normalization ($\le 8.0\times 10^{-8}$) across all 103 neutral elements. |
| **Invariances & Determinism** | Rigid $\mathrm{SO}(3)$ rotations, translations, and atom-index permutations ($< 10^{-12}$); batch vs. single-energy parity ($< 10^{-13}$); OpenMP thread-count determinism (`OMP_NUM_THREADS=1` vs. `4`, $< 10^{-13}$). |
| **Boundary & Adversarial Guards** | Isolated $N=1$ cluster, low KE ($5\;\mathrm{eV}$) & HAXPES ($3000\;\mathrm{eV}$), `ValueError` checks on empty/colliding/`NaN` clusters and invalid options/energies/IMFP inputs, and 25-call RSS/VRAM leak checks. |
| **IMFP & GPU Parity** | `imfp="tpp2m"` (`<= 3.55e-15` Å residual) and custom $\lambda(E)$ parity across `NR`/`SR`/`SO` and CPU/GPU; GPU `fp64`/`fp32`/`mixed`/`tensor_fp16` parity with automatic skip on CPU-only systems. |
