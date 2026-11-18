#!/bin/sh
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$here/siltweaver" ]; then "$here/build.sh"; fi
exec "$here/siltweaver" "$@"
