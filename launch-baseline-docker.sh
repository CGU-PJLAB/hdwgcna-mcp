#!/bin/sh
set -eu

project=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd -P)
export PATH="/usr/local/bin:/opt/homebrew/bin:/usr/bin:/bin:/usr/sbin:/sbin:${PATH:-}"

python="$project/.venv/bin/python"
if [ ! -x "$python" ]; then
  printf '%s\n' 'The project Python environment is missing.' >&2
  exit 1
fi

exec "$python" "$project/docker/baseline/shell_server.py"
