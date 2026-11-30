#!/usr/bin/env bash
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(dirname "$SCRIPT_DIR")"
BIN="${1:-$REPO_ROOT/build/bin/rovaca}"
export TMPDIR="${TMPDIR:-$REPO_ROOT/.tmp_test}"
mkdir -p "$TMPDIR"
trap 'rm -rf "$TMPDIR"' EXIT
python3 "$SCRIPT_DIR/run_regression.py" "$BIN"
