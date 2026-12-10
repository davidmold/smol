#!/bin/bash
# Build the reaction applet: compile smol's reaction engine to WebAssembly and inline it into
# applet.html, giving one self-contained page, index.html (no server needed; open it directly).
set -euo pipefail
cd "$(dirname "$0")"
CARGO=${CARGO:-$HOME/.cargo/bin/cargo}
(cd wasm && "$CARGO" build --release --target wasm32-unknown-unknown)
python3 - <<'PY'
import base64
w = open('wasm/target/wasm32-unknown-unknown/release/smol_applet.wasm', 'rb').read()
t = open('applet.html').read()
assert t.count('__WASM_B64__') == 1
open('index.html', 'w').write(t.replace('__WASM_B64__', base64.b64encode(w).decode()))
print(f'index.html: {len(w)} bytes of wasm inlined')
PY
