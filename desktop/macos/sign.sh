#!/bin/bash
set -euo pipefail

app=${1:?Supply the path to the app bundle}
identity=${EXPLORER_SIGN_IDENTITY:--}
options=(--force --sign "$identity")
runtime=(--options runtime)
if [[ "$identity" == "-" ]]; then
    options+=(--timestamp=none)
    runtime=(--options 0)
else
    options+=(--timestamp)
fi

frameworks="$app/Contents/Frameworks"
if [[ -d "$frameworks" ]]; then
    while IFS= read -r -d '' library; do
        /usr/bin/codesign "${options[@]}" "$library"
        /usr/bin/codesign --verify --strict "$library"
    done < <(/usr/bin/find "$frameworks" -type f -print0)
fi
if [[ -f "$app/Contents/MacOS/ExplorerR" ]]; then
    /usr/bin/codesign "${options[@]}" --identifier org.prangelab.omnomnomics.de-explorer.r \
        "${runtime[@]}" "$app/Contents/MacOS/ExplorerR"
    /usr/bin/codesign --verify --strict "$app/Contents/MacOS/ExplorerR"
fi
/usr/bin/codesign "${options[@]}" --options runtime "$app"
/usr/bin/codesign --verify --deep --strict "$app"
