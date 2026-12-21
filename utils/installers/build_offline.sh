#!/bin/bash

# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

# Bundle a built installer with the packed open-tyndp environment and pixi-unpack
# into the offline variant. Run build_installer.sh with the same VERSION first.

set -euo pipefail

PLATFORM=${1:?"Usage: build_offline.sh windows|linux"}
PIXI_PACK_VERSION=${PIXI_PACK_VERSION:-0.7.12}
MAX_ASSET_SIZE=$((2 * 1024 * 1024 * 1024))

cd "$(dirname "$0")"

VERSION=${VERSION:?"Set VERSION to the version of the built installer"}
VERSION=${VERSION#v}

case "$PLATFORM" in
    windows)
        SUBDIR=win-64
        INSTALLER="open-tyndp-${VERSION}-Windows-x86_64.exe"
        UNPACK_ASSET=pixi-unpack-x86_64-pc-windows-msvc.exe
        UNPACK=pixi-unpack.exe
        NAME="open-tyndp-${VERSION}-Windows-x86_64-offline"
        ;;
    linux)
        SUBDIR=linux-64
        INSTALLER="open-tyndp-${VERSION}-Linux-x86_64.run"
        UNPACK_ASSET=pixi-unpack-x86_64-unknown-linux-musl
        UNPACK=pixi-unpack
        NAME="open-tyndp-${VERSION}-Linux-x86_64-offline"
        ;;
    *) echo "Unknown platform: $PLATFORM" >&2; exit 1 ;;
esac

rm -rf "$NAME"
mkdir "$NAME"
cp "$INSTALLER" "$NAME/"

echo "Step 1/3: Downloading pixi-unpack $PIXI_PACK_VERSION..."
curl -fL "https://github.com/Quantco/pixi-pack/releases/download/v$PIXI_PACK_VERSION/$UNPACK_ASSET" -o "$NAME/$UNPACK"
chmod +x "$NAME/$UNPACK"

echo "Step 2/3: Packing the open-tyndp environment for $SUBDIR..."
pixi lock --check --manifest-path ../../pixi.toml
pixi exec --spec "pixi-pack==$PIXI_PACK_VERSION" pixi-pack ../../pixi.toml \
    --environment open-tyndp --platform "$SUBDIR" --output-file "$NAME/open-tyndp-env.tar"

echo "Step 3/3: Creating the offline archive..."
if [ "$PLATFORM" = windows ]; then
    ARCHIVE="$NAME.zip"
    rm -f "$ARCHIVE"
    zip -0 -r "$ARCHIVE" "$NAME"
else
    ARCHIVE="$NAME.tar"
    tar cf "$ARCHIVE" "$NAME"
fi
rm -rf "$NAME"

SIZE=$(stat -c %s "$ARCHIVE")
echo "Created utils/installers/$ARCHIVE ($((SIZE / 1024 / 1024)) MB)"
if [ "$SIZE" -ge "$MAX_ASSET_SIZE" ]; then
    echo "$ARCHIVE exceeds the 2 GiB limit of GitHub release assets." >&2
    exit 1
fi
