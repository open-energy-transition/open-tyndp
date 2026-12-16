#!/bin/bash

# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

set -euo pipefail

PLATFORM=${1:?"Usage: build_installer.sh windows|linux"}

# Get script directory and change to it
cd "$(dirname "$0")"

echo "Building Open-TYNDP $PLATFORM installer ..."
echo ""

# Get version from git tag if not provided
if [ -z "${VERSION:-}" ]; then
    VERSION=$(git describe --tags --always --dirty 2>/dev/null || echo "0.0.0-dev")
fi
VERSION=${VERSION#v}  # Remove 'v' prefix if present
RESULTS_URL="https://storage.googleapis.com/open-tyndp-data-store/outcomes/$VERSION/results-v$VERSION.zip"
echo "Building installer version: $VERSION"
echo ""

case "$PLATFORM" in
    windows) PIXI_BIN=windows/pixi.exe; PIXI_ASSET=pixi-x86_64-pc-windows-msvc.exe ;;
    linux) PIXI_BIN=linux/pixi; PIXI_ASSET=pixi-x86_64-unknown-linux-musl ;;
    *) echo "Unknown platform: $PLATFORM" >&2; exit 1 ;;
esac

# Create shallow clone for bundling
echo "Step 1/3: Creating shallow git clone for bundling..."
REPO_ROOT=$(git rev-parse --show-toplevel)

# Remove left-over repo-bundle
rm -fr repo-bundle

# Create shallow clone from current HEAD
git clone --depth 1 "file://$REPO_ROOT/.git" "repo-bundle"
(
    cd "repo-bundle"
    # Set remote to GitHub URL and expand the fetch refspec again
    # (so that after git fetch, git checkout/switch works normally)
    git remote set-url origin "${PRODUCT_REPO_URL:-https://github.com/open-energy-transition/open-tyndp.git}"
    git config remote.origin.fetch "+refs/heads/*:refs/remotes/origin/*"

    # Windows gets confused about file mode (executable bit or no), so let's disable that
    if [ "$PLATFORM" = windows ]; then
        git config core.fileMode false
    fi
)

REPO_SIZE=$(du -sk repo-bundle | cut -f1)
echo "Created repo-bundle directory ($(du -sh repo-bundle | cut -f1))"
echo ""

# Download pixi executable if not present
if [ ! -f "$PIXI_BIN" ]; then
    echo "Step 2/3: Downloading pixi executable for $PLATFORM..."
    curl -fL "https://github.com/prefix-dev/pixi/releases/latest/download/$PIXI_ASSET" -o "$PIXI_BIN"
    chmod +x "$PIXI_BIN"
else
    echo "Step 2/3: Using existing $PIXI_BIN"
fi
PIXI_SIZE=$(du -sk "$PIXI_BIN" | cut -f1)
echo ""

# Calculate total estimated size (pixi + repo + uninstaller overhead ~100KB)
ESTIMATED_SIZE=$((PIXI_SIZE + REPO_SIZE + 100))
echo "Estimated installation size: $((ESTIMATED_SIZE / 1024)) MB"
echo ""

echo "Step 3/3: Building installer..."
if [ "$PLATFORM" = windows ]; then
    INSTALLER="open-tyndp-${VERSION}-Windows-x86_64.exe"
    pixi exec --spec nsis makensis -DPRODUCT_VERSION="$VERSION" -DESTIMATED_SIZE="$ESTIMATED_SIZE" \
        -DRESULTS_URL="$RESULTS_URL" windows/installer.nsi
else
    INSTALLER="open-tyndp-${VERSION}-Linux-x86_64.run"
    rm -rf linux-bundle
    mkdir linux-bundle
    mv repo-bundle linux-bundle/repo
    cp linux/pixi linux/setup.sh linux/oet_logo.png linux-bundle/
    pixi exec --spec makeself makeself --nox11 --tar-quietly linux-bundle "$INSTALLER" "Open-TYNDP $VERSION" \
        ./setup.sh "$VERSION" "$RESULTS_URL"
    rm -rf linux-bundle
fi

echo ""
echo "✅ Build complete!"
echo "   Installer: utils/installers/$INSTALLER"

# Clean up bundle directory
rm -rf repo-bundle
