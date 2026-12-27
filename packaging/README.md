# MarXus Linux packaging

The Ubuntu package installs one executable, `/usr/bin/marxus`. It opens the
Workbench by default and runs calculations with `--input`. The **MarXus**
applications-menu entry launches the same executable.

## Rebuild and reinstall on this computer

From the repository root:

```bash
./reinstall.sh
```

This script applies a four-CPU/8-GiB build scope, creates a new `.deb`, and then
runs `sudo apt install --reinstall`. It therefore asks for sudo only for the
actual system-wide installation. Afterwards, run `marxus` in a terminal or open
**MarXus** from the applications menu; the menu entry uses the modern icon.

## Build without installing

```bash
./packaging/build-deb.sh
```

The result is `target/deb/marxus_0.1.0_amd64.deb`. Install it explicitly with:

```bash
sudo apt install --reinstall ./target/deb/marxus_0.1.0_amd64.deb
```

Use the following command to package an existing `target/release/marxus` build.

```bash
./packaging/build-deb.sh --no-build
```

The build targets **Ubuntu 24.04 AMD64** and uses the pinned Rust 1.98.0
toolchain, OpenBLAS, `dpkg-deb`, and standard binutils. Runtime package
dependencies are declared in the `.deb`; APT resolves them during installation.

Remove the package and all of its installed files with:

```bash
sudo apt remove marxus
```

## Installed files

| Purpose | Path |
|---|---|
| Workbench and CLI | `/usr/bin/marxus` |
| Applications-menu entry | `/usr/share/applications/marxus.desktop` |
| Scalable modern icon | `/usr/share/icons/hicolor/scalable/apps/marxus.svg` |
| Raster modern icons | `/usr/share/icons/hicolor/<size>x<size>/apps/marxus.png` |
| AppStream metadata | `/usr/share/metainfo/be.kuleuven.marxus.metainfo.xml` |
| License and README | `/usr/share/doc/marxus/` |

The raster icon size is 32, 64, 128, or 1024 pixels. Package post-install/remove
scripts refresh the hicolor icon cache and desktop database when those tools
are available.

The artwork itself is kept in `assets/`; only the supplied `marxus-modern-*`
SVG and PNG variants are used. `packaging/marxus.desktop` selects the installed
icon with `Icon=marxus`.
