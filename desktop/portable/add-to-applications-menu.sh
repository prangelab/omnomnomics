#!/bin/sh
set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd -P)
exec "$root/runtime/bin/python3" -IB "$root/app/install_menu.py"
