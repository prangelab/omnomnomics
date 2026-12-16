#!/bin/bash
set -euo pipefail
umask 022
here=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$here/../.." && pwd)
if [[ -n "${EXPLORER_RSCRIPT:-}" ]]; then
    [[ "$EXPLORER_RSCRIPT" = /* && -x "$EXPLORER_RSCRIPT" ]]
else
    : "${EXPLORER_R_PREFIX:?Set EXPLORER_R_PREFIX to the locked Conda prefix}"
fi
out=${1:-"$root/build/desktop"}
mkdir -p "$out"
app="$out/Omnomnomics DE Explorer.app"
if [[ -e "$app" ]]; then
    echo "Choose a new build directory; app already exists: $app" >&2
    exit 1
fi
stage=$(mktemp -d "$out/.explorer.XXXXXXXX")
trap 'rm -rf "$stage"' EXIT
contents="$stage/Omnomnomics DE Explorer.app/Contents"
mkdir -p "$contents/MacOS" "$contents/Resources"
cp -R "$root/src/omnomnomics/workflow/R/shiny_app" "$root/src/omnomnomics/workflow/R/de_shared" "$contents/Resources/"
cp "$here/launch.R" "$here/assets/ExplorerIcon.icns" "$root/LICENSE" "$contents/Resources/"
cp "$here/Info.plist" "$contents/"
if [[ -n "${EXPLORER_RSCRIPT:-}" ]]; then
    printf '%s\n' "$EXPLORER_RSCRIPT" > "$contents/Resources/development-rscript"
else
    "${EXPLORER_PYTHON:-/usr/bin/python3}" "$here/bundle_runtime.py" --prefix "$EXPLORER_R_PREFIX" --contents "$contents"
    /usr/libexec/PlistBuddy -c 'Set :CFBundleIdentifier org.prangelab.omnomnomics.de-explorer' "$contents/Info.plist"
fi
sources=("$here/"*.swift)
if [[ "${EXPLORER_SMOKE_BUILD:-0}" == 1 ]]; then
    sources+=(-D EXPLORER_SMOKE "$here/tests/Smoke.swift")
fi
xcrun swiftc -swift-version 5 -O -target arm64-apple-macos13.0 -module-cache-path "$stage/swift-cache" \
    "${sources[@]}" -o "$contents/MacOS/Explorer"
"$here/sign.sh" "$stage/Omnomnomics DE Explorer.app"
mv "$stage/Omnomnomics DE Explorer.app" "$app"
echo "$app"
