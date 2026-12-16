#!/bin/bash
set -euo pipefail

app=${1:?Supply the path to the standalone app}
destination=${2:?Supply the path for the new DMG}
[[ -d "$app" && "$destination" = *.dmg && ! -e "$destination" ]]
[[ -x "$app/Contents/MacOS/ExplorerR" && ! -f "$app/Contents/Resources/development-rscript" ]]
/usr/bin/codesign --verify --deep --strict "$app"

stage=$(mktemp -d "${TMPDIR:-/tmp}/omnomnomics-dmg.XXXXXXXX")
trap 'rm -rf "$stage"' EXIT
/usr/bin/ditto "$app" "$stage/Omnomnomics DE Explorer.app"
/bin/ln -s /Applications "$stage/Applications"
/usr/bin/hdiutil create -volname 'Omnomnomics DE Explorer' -srcfolder "$stage" -format UDZO "$destination"
/usr/bin/hdiutil verify "$destination"
if [[ -n "${EXPLORER_SIGN_IDENTITY:-}" ]]; then
    /usr/bin/codesign --sign "$EXPLORER_SIGN_IDENTITY" --timestamp "$destination"
    /usr/bin/codesign --verify --strict "$destination"
fi
(
    cd "$(dirname "$destination")"
    /usr/bin/shasum -a 256 "$(basename "$destination")" > "$(basename "$destination").sha256"
)
