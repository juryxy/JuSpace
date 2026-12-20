#!/bin/sh
set -eu
root=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
if [ ! -x "$root/.venv/bin/python" ]; then
    echo 'Run ./setup.sh first to install JuSpace.' >&2
    exit 1
fi
exec "$root/.venv/bin/python" -m juspace "$@"
