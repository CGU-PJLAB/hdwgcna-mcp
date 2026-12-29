#!/bin/sh
# Goose Desktop drops envs from config, so set the workspace here and run the unmodified project launcher.
export HDWGCNA_WORKSPACE=/Users/USER/MCP_apps/goose_rerun/workspace
export HDWGCNA_DOCKER_IMAGE=sinnn90/hdwgcna-mcp-app:1.0.0
exec /Users/USER/MCP_apps/hdWGCNA-MCP/hdwgcna_mcp_app/launch-docker.sh
