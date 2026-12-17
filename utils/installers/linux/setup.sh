#!/bin/bash

# SPDX-FileCopyrightText: Contributors to Open-TYNDP <https://github.com/open-energy-transition/open-tyndp>
#
# SPDX-License-Identifier: MIT

set -euo pipefail

VERSION=$1
RESULTS_URL=$2
shift 2

usage() {
    cat <<EOF
Open-TYNDP $VERSION installer

Usage: bash open-tyndp-$VERSION-Linux-x86_64.run [-- OPTIONS]

Options:
  --yes          Do not ask, use the defaults or the options given
  --dir PATH     Folder for Open-TYNDP (default: ~/open-tyndp-$VERSION, no spaces)
  --no-env       Do not install the environment now (pixi installs it on first start)
  --no-results   Do not add the release results
  --help         Show this help
EOF
}

ASK=1
REPO_DIR="$HOME/open-tyndp-$VERSION"
INSTALL_ENV=1
INCLUDE_RESULTS=1
while [ $# -gt 0 ]; do
    case "$1" in
        --yes) ASK=0 ;;
        --dir) REPO_DIR=$2; shift ;;
        --no-env) INSTALL_ENV=0 ;;
        --no-results) INCLUDE_RESULTS=0 ;;
        --help) usage; exit 0 ;;
        *) echo "Unknown option: $1" >&2; usage >&2; exit 1 ;;
    esac
    shift
done

HERE=$(cd "$USER_PWD" && cd "$ARCHIVE_DIR" && pwd)
DATA_DIR="${XDG_DATA_HOME:-$HOME/.local/share}"
INSTDIR="$DATA_DIR/open-tyndp"
APPS_DIR="$DATA_DIR/applications"
PIXI="$INSTDIR/pixi"
ENV_PACK="$HERE/open-tyndp-env.tar"
RESULTS_ZIP="$HERE/results-v$VERSION.zip"
ADD_RESULTS_LATER="To add them later, run in 'Open-TYNDP terminal (advanced)':
  open-tyndp-app-get-results $RESULTS_URL --open-tyndp-root ."

ask() {
    if ! read -r -p "$1" answer; then
        echo "" >&2
        echo "No answer could be read. Run the installer in a terminal, or pass the options after '--' with --yes." >&2
        exit 1
    fi
}

if [ "$ASK" = 1 ]; then
    echo "Welcome to the Open-TYNDP $VERSION installer."
    echo ""
    ask "Folder for Open-TYNDP [$REPO_DIR]: "
    REPO_DIR=${answer:-$REPO_DIR}
    ask "Include the release results (download of several GB if not next to the installer)? [Y/n]: "
    case "$answer" in [Nn]*) INCLUDE_RESULTS=0 ;; esac
fi
REPO_DIR=$(realpath -m "${REPO_DIR/#\~/$HOME}")

case "$REPO_DIR" in
    *" "*) echo "The folder $REPO_DIR contains spaces, which Snakemake cannot handle. Choose a folder without spaces." >&2; exit 1 ;;
esac

if [ -e "$REPO_DIR/.git" ]; then
    if ! grep -qx "version = \"v$VERSION\"" "$REPO_DIR/pixi.toml"; then
        echo "The folder $REPO_DIR holds another version of Open-TYNDP. Choose another folder, for example $REPO_DIR-$VERSION." >&2
        exit 1
    fi
    echo "Using the existing Open-TYNDP $VERSION repository at $REPO_DIR"
elif [ -n "$(ls -A "$REPO_DIR" 2>/dev/null)" ]; then
    echo "The folder $REPO_DIR exists and is not empty. Choose another folder." >&2
    exit 1
else
    echo "Extracting the repository to $REPO_DIR..."
    mkdir -p "$REPO_DIR"
    cp -a repo/. "$REPO_DIR/"
fi

echo "Installing pixi to $PIXI..."
mkdir -p "$INSTDIR" "$APPS_DIR"
cp pixi oet_logo.png "$INSTDIR/"
"$PIXI" --version

ENV_READY=1
if [ -e "$REPO_DIR/.pixi/envs/open-tyndp" ]; then
    echo "Environment already installed, skipping..."
elif [ -f "$ENV_PACK" ]; then
    echo "Using the environment pack next to the installer: $ENV_PACK"
    "$HERE/pixi-unpack" "$ENV_PACK" --output-directory "$REPO_DIR/.pixi/envs" --env-name open-tyndp
    rm "$REPO_DIR/.pixi/envs/activate.sh"
    "$REPO_DIR/.pixi/envs/open-tyndp/bin/python" -I "$REPO_DIR/utils/installers/adopt_unpacked_env.py" "$REPO_DIR/pixi.lock"
elif [ "$INSTALL_ENV" = 1 ]; then
    echo "Downloading the environment from conda-forge (~500-800 MB, takes 5-15 minutes)..."
    "$PIXI" install --manifest-path "$REPO_DIR/pixi.toml" -e open-tyndp
else
    ENV_READY=0
    echo "Environment installation skipped. It will be installed when you first start Open-TYNDP (5-15 minutes)."
fi

if [ "$INCLUDE_RESULTS" = 1 ] && [ "$ENV_READY" = 0 ]; then
    echo "The release results were not added because the environment is not installed."
    echo "$ADD_RESULTS_LATER"
elif [ "$INCLUDE_RESULTS" = 1 ]; then
    if [ -f "$RESULTS_ZIP" ]; then
        RESULTS=$RESULTS_ZIP
        echo "Using the release results next to the installer: $RESULTS"
    else
        RESULTS=$RESULTS_URL
        echo "Downloading the release results from $RESULTS..."
    fi
    if ! "$PIXI" run --manifest-path "$REPO_DIR/pixi.toml" -e open-tyndp \
        open-tyndp-app-get-results "$RESULTS" --open-tyndp-root "$REPO_DIR"; then
        echo "The release results could not be added, see the details above. Open-TYNDP works without them."
        echo "$ADD_RESULTS_LATER"
    fi
fi

cat > "$INSTDIR/open-tyndp-app.sh" <<EOF
#!/bin/bash
cd "$REPO_DIR"
"$PIXI" run --manifest-path "$REPO_DIR/pixi.toml" -e open-tyndp open-tyndp-app --open-tyndp-root "$REPO_DIR" --pixi "$PIXI" --open-browser || {
    echo ""
    read -r -p "Open-TYNDP stopped with an error, see above. Press Enter to close." _
}
EOF
chmod +x "$INSTDIR/open-tyndp-app.sh"

echo "Creating the menu entries..."
cat > "$APPS_DIR/open-tyndp.desktop" <<EOF
[Desktop Entry]
Type=Application
Name=Open-TYNDP
Comment=Explore Open-TYNDP results, change assumptions and start runs in your browser
Exec="$INSTDIR/open-tyndp-app.sh"
Path=$REPO_DIR
Icon=$INSTDIR/oet_logo.png
Terminal=true
Categories=Science;
EOF
cat > "$APPS_DIR/open-tyndp-terminal.desktop" <<EOF
[Desktop Entry]
Type=Application
Name=Open-TYNDP terminal (advanced)
Comment=Shell with the Open-TYNDP environment activated
Exec="$PIXI" shell --manifest-path "$REPO_DIR/pixi.toml" -e open-tyndp
Path=$REPO_DIR
Icon=$INSTDIR/oet_logo.png
Terminal=true
Categories=Science;
EOF

cat > "$INSTDIR/uninstall.sh" <<EOF
#!/bin/bash
set -euo pipefail
rm -f "$APPS_DIR/open-tyndp.desktop" "$APPS_DIR/open-tyndp-terminal.desktop"
rm -rf "$INSTDIR"
echo "Removed the Open-TYNDP menu entries and pixi."
if [ "\${1:-}" = --remove-repo ]; then
    rm -rf "$REPO_DIR"
    echo "Removed $REPO_DIR."
else
    echo "Your Open-TYNDP folder $REPO_DIR was kept. Run with --remove-repo to delete it (deletes all your work)."
fi
EOF
chmod +x "$INSTDIR/uninstall.sh"

echo ""
echo "Open-TYNDP $VERSION is installed."
echo "Start it with 'Open-TYNDP' in your applications menu; it opens in your web browser."
echo "Keep its terminal window open while you use the app; stop it with 'Quit app' in the app's menu bar."
echo "To uninstall, run $INSTDIR/uninstall.sh"
