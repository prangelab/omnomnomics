#!/bin/bash
set -euo pipefail

dmg=${1:?Supply the path to the Developer ID-signed DMG}
: "${EXPLORER_NOTARY_PROFILE:?Supply the name of the notarization profile already stored in Keychain}"
/usr/bin/codesign --verify --strict -R='anchor apple generic and certificate leaf[field.1.2.840.113635.100.6.1.13] exists' "$dmg"
/usr/bin/xcrun notarytool submit "$dmg" --keychain-profile "$EXPLORER_NOTARY_PROFILE" --wait
/usr/bin/xcrun stapler staple "$dmg"
/usr/bin/xcrun stapler validate "$dmg"
/usr/sbin/spctl --assess --type open --context context:primary-signature --verbose=2 "$dmg"
(
    cd "$(dirname "$dmg")"
    /usr/bin/shasum -a 256 "$(basename "$dmg")" > "$(basename "$dmg").sha256"
)
