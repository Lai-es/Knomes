#!/bin/sh
# Installs the latest knomes release on Linux and macOS.
set -eu

BASE_URL=${KNOMES_BASE_URL:-https://github.com/Lai-es/Knomes/releases/latest/download}
APP_DIR=$HOME/.local/share/knomes
BIN_DIR=$HOME/.local/bin

mkdir -p "$APP_DIR" "$BIN_DIR"
for file in knomes.jar knomes; do
    echo "Downloading $file ..."
    curl -fsSL "$BASE_URL/$file" -o "$APP_DIR/$file.tmp"
    mv "$APP_DIR/$file.tmp" "$APP_DIR/$file"
done
chmod +x "$APP_DIR/knomes"
ln -sf "$APP_DIR/knomes" "$BIN_DIR/knomes"

echo "Installed knomes to $APP_DIR"
case ":$PATH:" in
    *":$BIN_DIR:"*) ;;
    *) echo "Add this line to ~/.bashrc or ~/.zshrc, then open a new terminal:"
       echo '  export PATH="$HOME/.local/bin:$PATH"' ;;
esac
