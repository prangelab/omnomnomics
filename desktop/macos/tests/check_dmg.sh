#!/bin/bash
set -euo pipefail

dmg=${1:?Supply the path to the DMG}
mount=$(mktemp -d "${TMPDIR:-/tmp}/omnomnomics-mount.XXXXXXXX")
trap 'rmdir "$mount"' EXIT
/usr/bin/hdiutil attach "$dmg" -readonly -nobrowse -mountpoint "$mount"
trap '/usr/bin/hdiutil detach "$mount"; rmdir "$mount" 2>/dev/null || true' EXIT
[[ "$(readlink "$mount/Applications")" == /Applications ]]
app="$mount/Omnomnomics DE Explorer.app"
/usr/bin/codesign --verify --deep --strict "$app"
/usr/bin/env -i PATH=/usr/bin:/bin LANG=en_US.UTF-8 R_HOME="$app/Contents/Resources/R" \
    "$app/Contents/MacOS/ExplorerR" --vanilla --slave -e '
      stopifnot(all(vapply(c("shiny", "ggplot2", "pheatmap"), requireNamespace, TRUE, quietly = TRUE)))
      cat("PASS R namespaces from the mounted read-only DMG\n")
    '
