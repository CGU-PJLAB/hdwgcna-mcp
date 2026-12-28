#!/bin/sh
set -eu
# Host paths remain valid in MCP requests through a same-path bind mount.
# Override HDWGCNA_WORKSPACE if input/output files live outside the default mount.
PROJECT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd -P)
WORKSPACE=${HDWGCNA_WORKSPACE:-$(dirname -- "$PROJECT_DIR")}
IMAGE=${HDWGCNA_DOCKER_IMAGE:-sinnn90/hdwgcna-mcp-app:1.0.0}
exec docker run --rm -i --init \
  --mount "type=bind,src=$WORKSPACE,dst=$WORKSPACE" \
  --workdir "$WORKSPACE" \
  "$IMAGE"
