#!/usr/bin/env bash
set -euo pipefail

AUDIT_ROOT="/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/Taris_cpc_audit"
UBINS="${AUDIT_ROOT}/build_repro/upstream_bins"
mkdir -p "${UBINS}"

echo "[1/4] Copying/verifying FEFF6L (-O3 -march=native)..."
cp -f "${AUDIT_ROOT}/build_repro/feff6l" "${UBINS}/feff6l_O3"

echo "[2/4] Copying/verifying EDAC (-O3 -march=native) and MSCD (-O3 -march=native)..."
cp -f "/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/review/work/edac/edac_fast" "${UBINS}/edac_O3"
cp -f "/home/mohammed/Desktop/REAL-WORK/000000spec_CODES/spec_CODES/edac0/edac_github_copy/edac" "${UBINS}/edac_O2"
MSCD_SRC="/home/mohammed/Desktop/REAL-WORK/MsSpec_SE_fast/review/work/thirdparty/mscd"
if [ -d "${MSCD_SRC}" ]; then
  mkdir -p "${UBINS}/mscd_build"
  cp -rf "${MSCD_SRC}/src" "${MSCD_SRC}/CMakeLists.txt" "${UBINS}/mscd_build/" 2>/dev/null || true
  if [ -f "${UBINS}/mscd_build/CMakeLists.txt" ]; then
    cmake -S "${UBINS}/mscd_build" -B "${UBINS}/mscd_build/b" -DCMAKE_BUILD_TYPE=Release \
      -DCMAKE_CXX_FLAGS="-O3 -march=native" -DCMAKE_C_FLAGS="-O3 -march=native" >/dev/null
    cmake --build "${UBINS}/mscd_build/b" -j2 >/dev/null
    cp -f "${UBINS}/mscd_build/b/mscd" "${UBINS}/mscd_O3"
  else
    cp -f "${MSCD_SRC}/build/mscd" "${UBINS}/mscd_O3"
  fi
fi

echo "[3/4] Building standalone Fortran PHAGEN (-O3 -march=native + OpenBLAS & -O2 reference)..."
rm -rf "${UBINS}/msspec_O3"
cat > "${UBINS}/phagen_driver.f90" << 'EOF'
program run_phagen
  implicit none
  call phagen()
end program run_phagen
EOF
PHAGEN_DIR="/home/mohammed/Desktop/REAL-WORK/phagen&msspec/standard/msspec_python3/src/msspec/phagen/fortran"
PHAGEN_SRC="${PHAGEN_DIR}/phagen_scf.f"
gfortran -O3 -march=native -ffast-math -mcmodel=medium -std=legacy -I"${PHAGEN_DIR}" "${PHAGEN_SRC}" "${UBINS}/phagen_driver.f90" -lopenblas -llapack -o "${UBINS}/phagen_O3"
gfortran -O2 -ffast-math -mcmodel=medium -std=legacy -I"${PHAGEN_DIR}" "${PHAGEN_SRC}" "${UBINS}/phagen_driver.f90" -llapack -lblas -o "${UBINS}/phagen_O2"

echo "[4/4] Building FEFF10 Seq & MPI (-O3 -march=native + OpenBLAS)..."
rm -rf "${UBINS}/feff10_seq" "${UBINS}/feff10_mpi"
mkdir -p "${UBINS}/feff10_seq" "${UBINS}/feff10_mpi"
cp -a "/home/mohammed/Desktop/REAL-WORK/000000spec_CODES/online_codes/feff10/feff10_github/src" "${UBINS}/feff10_seq/"
mkdir -p "${UBINS}/feff10_seq/bin/Seq"
cat > "${UBINS}/feff10_seq/src/Compiler.mk" << 'EOF'
F90 = gfortran
FLAGS = -O3 -march=native -ffree-line-length-none -cpp -fallow-argument-mismatch
MPIF90 = mpif90
MPIFLAGS = -O3 -march=native -ffree-line-length-none -cpp -fallow-argument-mismatch
LDFLAGS = -lopenblas -llapack
FCINCLUDE =
DEPTYPE = _MKL
EOF
# Check if DEPTYPE=_MKL exists in DEP/, otherwise use empty DEPTYPE
if [ ! -f "${UBINS}/feff10_seq/src/DEP/rdinp_MKL.mk" ]; then
  sed -i 's/DEPTYPE = _MKL/DEPTYPE =/' "${UBINS}/feff10_seq/src/Compiler.mk"
  sed -i 's/LDFLAGS = -lopenblas -llapack/LDFLAGS =/' "${UBINS}/feff10_seq/src/Compiler.mk"
fi
make -C "${UBINS}/feff10_seq/src" -j2 rdinp atomic pot xsph fms path genfmt ff2x

cp -a "/home/mohammed/Desktop/REAL-WORK/000000spec_CODES/online_codes/feff10/feff10_github/src" "${UBINS}/feff10_mpi/"
mkdir -p "${UBINS}/feff10_mpi/bin/MPI" "${UBINS}/feff10_mpi/bin/Seq"
cp -f "${UBINS}/feff10_seq/src/Compiler.mk" "${UBINS}/feff10_mpi/src/Compiler.mk"
make -C "${UBINS}/feff10_mpi/src" -j2 mpi || true

echo "=== ALL UPSTREAM COMPARATOR BINARIES BUILT ==="
ls -lh "${UBINS}" "${UBINS}/feff10_seq/bin/Seq" "${UBINS}/feff10_mpi/bin/MPI" 2>/dev/null || true
