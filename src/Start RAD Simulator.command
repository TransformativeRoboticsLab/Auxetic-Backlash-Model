#!/bin/bash
# macOS: double-click to open the RAD simulator in your browser (needs Node.js).
cd "$(dirname "$0")"
if ! command -v node >/dev/null 2>&1; then
  echo "Node.js is not installed. Install it from https://nodejs.org, or open web/index.html in Chrome directly."
  read -n 1 -s -r -p "Press any key to close"; exit 1
fi
node cli/serve.js --open
