#!/bin/sh
# Uninstalls the knomes release installed on Linux and macOS.
set -eu

APP_DIR=$HOME/.local/share/knomes
BIN_DIR=$HOME/.local/bin

rm -f "$BIN_DIR/knomes"
rm -rf "$APP_DIR"

echo "Uninstalled knomes"
