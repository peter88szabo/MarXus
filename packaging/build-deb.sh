#!/usr/bin/env bash
#
# Build marxus_<version>_amd64.deb for Ubuntu 24.04 without installing it.
#
#   ./packaging/build-deb.sh            build the executable, then the package
#   ./packaging/build-deb.sh --no-build package existing release executable
#
# The build uses four Cargo jobs. reinstall.sh additionally applies a hard
# four-CPU/8-GiB systemd scope before calling this script.
#
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$HERE")"
VERSION="$(grep -m1 '^version' "$ROOT/Cargo.toml" | cut -d'"' -f2)"
ARCH="amd64"
PKG="marxus"
OUT="$ROOT/target/deb/${PKG}_${VERSION}_${ARCH}.deb"

if [[ $# -gt 1 || ( $# -eq 1 && "$1" != "--no-build" ) ]]; then
    echo "usage: $0 [--no-build]" >&2
    exit 2
fi

if [[ "${1:-}" != "--no-build" ]]; then
    echo "==> building fresh MarXus release executable (four Cargo jobs)"
    export CARGO_BUILD_JOBS=4
    export CARGO_INCREMENTAL=0
    export OPENBLAS_NUM_THREADS=1
    export OMP_NUM_THREADS=1
    export RAYON_NUM_THREADS=4
    TOOLCHAIN="$(sed -n 's/^channel = "\(.*\)"/\1/p' "$ROOT/rust-toolchain.toml")"
    if command -v rustup >/dev/null 2>&1; then
        (cd "$ROOT" && rustup run "$TOOLCHAIN" cargo build --release --locked \
            --target-dir "$ROOT/target" --bin "$PKG" -j 4)
    else
        (cd "$ROOT" && cargo build --release --locked \
            --target-dir "$ROOT/target" --bin "$PKG" -j 4)
    fi
fi

BIN="$ROOT/target/release/$PKG"
[[ -x "$BIN" ]] || { echo "no release binary at $BIN" >&2; exit 1; }
for command in dpkg-deb install mktemp; do
    command -v "$command" >/dev/null 2>&1 || {
        echo "required command not found: $command" >&2
        exit 1
    }
done

echo "==> laying out the package"
# Leave only the completed installer. Staging in the same filesystem
# keeps publication atomic. The desktop entry and CLI use the same file.
install -d "$ROOT/target/deb"
TEMP_BUILD="$(mktemp -d "$ROOT/target/deb/.marxus-build.XXXXXXXX")"
trap 'rm -rf -- "$TEMP_BUILD"' EXIT
STAGE="$TEMP_BUILD/package"
install -d "$STAGE/DEBIAN"
install -d "$STAGE/usr/bin"
install -d "$STAGE/usr/share/applications"
install -d "$STAGE/usr/share/icons/hicolor/scalable/apps"
install -d "$STAGE/usr/share/metainfo"
install -d "$STAGE/usr/share/doc/$PKG"
for size in 32 64 128 1024; do
    install -d "$STAGE/usr/share/icons/hicolor/${size}x${size}/apps"
done

install -m 0755 "$BIN" "$STAGE/usr/bin/$PKG"
if command -v strip >/dev/null 2>&1; then
    strip --strip-unneeded "$STAGE/usr/bin/$PKG" 2>/dev/null || \
        echo "    (could not strip $PKG, shipping it unstripped)"
fi

install -m 0644 "$HERE/marxus.desktop" \
    "$STAGE/usr/share/applications/marxus.desktop"
install -m 0644 "$ROOT/assets/marxus-modern-icon.svg" \
    "$STAGE/usr/share/icons/hicolor/scalable/apps/marxus.svg"
for size in 32 64 128 1024; do
    if [[ "$size" == "1024" ]]; then
        ICON="$ROOT/assets/marxus-modern-icon.png"
    else
        ICON="$ROOT/assets/marxus-modern-icon-${size}.png"
    fi
    install -m 0644 "$ICON" \
        "$STAGE/usr/share/icons/hicolor/${size}x${size}/apps/marxus.png"
done
install -m 0644 "$HERE/be.kuleuven.marxus.metainfo.xml" \
    "$STAGE/usr/share/metainfo/be.kuleuven.marxus.metainfo.xml"
install -m 0644 "$ROOT/LICENSE" "$STAGE/usr/share/doc/$PKG/copyright"
install -m 0644 "$ROOT/README.md" "$STAGE/usr/share/doc/$PKG/README.md"
# The Workbench embeds two Lato subsets. Include the font license with
# the package and ship the offline guide next to the executable docs.
install -m 0644 "$ROOT/assets/fonts/OFL.txt" "$STAGE/usr/share/doc/$PKG/OFL.txt"
install -m 0644 "$ROOT/docs/features/marxus_workbench.md" "$STAGE/usr/share/doc/$PKG/workbench.md"

# Include the editable teaching decks, guide and exact input/table pairs
# for independent CLI replay. The binary also works without this folder.
EXAMPLES="$STAGE/usr/share/doc/$PKG/examples"
install -d "$EXAMPLES/workbench/results" "$EXAMPLES/workbench/surfaces" "$EXAMPLES/workbench/references"
install -m 0644 "$ROOT/examples/workbench_c2h3.inp" \
    "$ROOT/examples/workbench_branches.inp" "$EXAMPLES/"
install -m 0644 "$ROOT/examples/workbench/README.md" \
    "$ROOT/examples/workbench/verify.py" "$ROOT/examples/workbench/"*.inp \
    "$EXAMPLES/workbench/"
install -m 0644 "$ROOT/examples/workbench/results/"*.csv \
    "$ROOT/examples/workbench/results/plot_products.py" \
    "$ROOT/examples/workbench/results/render_pes.py" "$ROOT/examples/workbench/results/"PES-*.png \
    "$ROOT/examples/workbench/results/P5-P7.png" "$ROOT/examples/workbench/results/P5-P7-pressure.png" \
    "$ROOT/examples/workbench/results/B4P5-scan.png" "$EXAMPLES/workbench/results/"
install -m 0644 "$ROOT/examples/workbench/references/"*.mess \
    "$ROOT/examples/workbench/references/"*.csv "$EXAMPLES/workbench/references/"
install -m 0644 "$ROOT/examples/workbench/surfaces/"*.json \
    "$ROOT/examples/workbench/surfaces/extract.py" "$EXAMPLES/workbench/surfaces/"

INSTALLED_KB="$(du -sk "$STAGE" | cut -f1)"
cat > "$STAGE/DEBIAN/control" <<EOF
Package: $PKG
Version: $VERSION
Section: science
Priority: optional
Architecture: $ARCH
Maintainer: Peter Szabo <peter88szabo@gmail.com>
Installed-Size: $INSTALLED_KB
Depends: libc6 (>= 2.39), libgcc-s1, libgfortran5 (>= 8), libopenblas0
Recommends: libegl1, libgl1, libwayland-client0, libx11-6, libxkbcommon0,
 libxcursor1, libxrandr2, libxi6, libxinerama1,
 xdg-desktop-portal, xdg-desktop-portal-gtk
Homepage: https://github.com/peter88szabo/MarXus
Description: Chemical master-equation solver for reaction kinetics
 MarXus computes energy-resolved microcanonical rate coefficients and solves
 energy-grained master equations for pressure- and temperature-dependent
 gas-phase kinetics, including multiwell chemical activation.
 .
 It includes RRKM and Eckart tunneling, phase-space theory, thermochemistry,
 four master-equation solution methods, a MESS-compatible deck parser, and a
 native graphical Workbench. Run 'marxus' for the Workbench or
 'marxus --input deck.inp' for a command-line calculation.
 .
 To remove it again: sudo apt remove marxus
EOF

cat > "$STAGE/DEBIAN/postinst" <<'EOF'
#!/bin/sh
set -e
if [ "$1" = "configure" ]; then
    if command -v gtk-update-icon-cache >/dev/null 2>&1; then
        gtk-update-icon-cache -q -f /usr/share/icons/hicolor 2>/dev/null || true
    fi
    if command -v update-desktop-database >/dev/null 2>&1; then
        update-desktop-database -q /usr/share/applications 2>/dev/null || true
    fi
fi
exit 0
EOF

cat > "$STAGE/DEBIAN/postrm" <<'EOF'
#!/bin/sh
set -e
if [ "$1" = "remove" ] || [ "$1" = "purge" ]; then
    if command -v gtk-update-icon-cache >/dev/null 2>&1; then
        gtk-update-icon-cache -q -f /usr/share/icons/hicolor 2>/dev/null || true
    fi
    if command -v update-desktop-database >/dev/null 2>&1; then
        update-desktop-database -q /usr/share/applications 2>/dev/null || true
    fi
fi
exit 0
EOF
chmod 0755 "$STAGE/DEBIAN/postinst" "$STAGE/DEBIAN/postrm"

echo "==> building the .deb"
dpkg-deb --build --root-owner-group "$STAGE" "$TEMP_BUILD/ready.deb" >/dev/null
mv -f -- "$TEMP_BUILD/ready.deb" "$OUT"

echo
echo "    $OUT"
echo "    $(du -h "$OUT" | cut -f1)"
echo
echo "    install:  sudo apt install --reinstall $OUT"
echo "    remove:   sudo apt remove marxus"
