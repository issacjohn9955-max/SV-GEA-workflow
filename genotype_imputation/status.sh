#!/usr/bin/env bash
set -eu
repository=$(cd "$(dirname "$0")" && pwd)
exec python3 "$repository/status.py" "$@"
