#!/usr/bin/env bash
# Build the unmodified Argon MESS source with local OpenBLAS, QD, GSL and
# SLATEC. Only the scratch directory receives build files. The extra flags
# provide missing standard includes and let the legacy C++ compile with GCC.
set -euo pipefail
: "${G:?Set G to a new calculation directory}"
: "${MESS_SOURCE:?Path to the 2020 MESS source tree}"
: "${MESS_DEPS:?Path to the environment supplying lib/{libslatec.so,libqd.a,libgsl.a,libgslcblas.a}}"
m="$MESS_SOURCE"
p="$MESS_DEPS"
b="$G/zz-mess-build"
export PATH=/usr/bin:/bin CC=/usr/bin/gcc CXX=/usr/bin/g++
unset CFLAGS CXXFLAGS CPPFLAGS LDFLAGS LD_LIBRARY_PATH COMPILER_PATH LIBRARY_PATH
mkdir -p "$b/libs"
cp -p "$p/lib/libslatec.so" "$b/libs/libslatec.so"
/usr/bin/cmake --fresh -S "$m" -B "$b" -DCMAKE_POLICY_VERSION_MINIMUM=3.5 \
  -DCMAKE_CXX_FLAGS="-O2 -fopenmp -fno-access-control -include cstdint -include limits -I$p/include" \
  -DCMAKE_EXE_LINKER_FLAGS="-fopenmp -Wl,--no-as-needed -lgfortran" \
  -DSLATEC="$b/libs/libslatec.so" -DQD="$p/lib/libqd.a" -DGSL_INCLUDE_DIR="$p/include" \
  -DGSL_LIBRARY="$p/lib/libgsl.a" -DGSL_CBLAS_LIBRARY="$p/lib/libgslcblas.a" -DBLA_VENDOR=OpenBLAS
/usr/bin/cmake --build "$b" --target mess -j 3
