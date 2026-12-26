#!/usr/bin/env bash
#
# Rebuild MarXus from the current source and reinstall it system-wide.
#
# The package is rebuilt before installation so this never reinstalls a stale
# binary left in target/deb. The build is limited to four cores and 8 GiB RAM.
# Run packaging/build-deb.sh directly if only the .deb is wanted, without sudo.
#
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
VERSION="$(grep -m1 '^version' "$ROOT/Cargo.toml" | cut -d'"' -f2)"
DEB="$ROOT/target/deb/marxus_${VERSION}_amd64.deb"

for command in systemd-run taskset sudo; do
    command -v "$command" >/dev/null 2>&1 || {
        echo "required command not found: $command" >&2
        exit 1
    }
done

echo "==> building MarXus ${VERSION} from the current source (four cores, 8 GiB)"
systemd-run --user --scope --unit="marxus-reinstall-$$" \
    -p MemoryMax=8G -p MemorySwapMax=0 -p CPUQuota=400% \
    taskset -c 0-3 \
    env CARGO_BUILD_JOBS=4 CARGO_INCREMENTAL=0 \
        OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=4 \
    "$ROOT/packaging/build-deb.sh"

[[ -f "$DEB" ]] || { echo "the build did not produce $DEB" >&2; exit 1; }

echo "==> installing $DEB"
sudo apt install --reinstall -y "$DEB"

echo "==> done: run 'marxus' or open MarXus from the applications menu"
