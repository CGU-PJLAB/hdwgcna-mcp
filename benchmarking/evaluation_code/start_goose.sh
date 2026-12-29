#!/bin/sh
# Second, isolated Goose Desktop instance; the user's own Goose is untouched.
T=/Users/USER/MCP_apps/goose_rerun
cd $T/workspace
export GOOSE_CONTEXT_LIMIT=256000
export GOOSE_PATH_ROOT=$T/profile ENABLE_PLAYWRIGHT=1 PLAYWRIGHT_DEBUG_PORT=9333 GOOSE_DISABLE_AUTO_DOWNLOAD=1 GOOSE_WORKING_DIR=$T/workspace
exec /Applications/Goose.app/Contents/MacOS/Goose --user-data-dir=$T/electron
