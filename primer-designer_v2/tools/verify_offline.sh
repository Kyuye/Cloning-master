#!/usr/bin/env bash
# Checks the security properties this tool rests on. Run it before installing a
# bundle on a researcher PC, and after any change to web/ or the engine.
#
# Four independent controls are verified, strongest first:
#
#   1. The engine imports nothing. A WASM module can only reach the outside
#      world through a host function in its import section, so an empty import
#      section means no network, no filesystem, no clock, no randomness. This
#      is structural -- not a setting that can be misconfigured.
#   2. The bundle is self-contained. No URL, no fetch, no network API appears
#      in the shipped file, so there is nothing to misconfigure in the first
#      place.
#   3. The page's CSP sets connect-src 'none'. Even if 1 and 2 were wrong, the
#      browser refuses every outbound request. (Checked here by inspection;
#      the live-browser part is in the manual section below.)
#   4. Sequences are not persisted. Nothing writes to disk without an explicit
#      user action.
set -euo pipefail

repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$repo"
wasm="target/wasm32-unknown-unknown/release/wasm_api.wasm"
bundle="dist/index.html"
fails=0

note() { printf '\n== %s ==\n' "$1"; }
pass() { printf '  PASS  %s\n' "$1"; }
fail() { printf '  FAIL  %s\n' "$1"; fails=$((fails + 1)); }

note "1. engine has no host imports"
if [[ ! -f $wasm ]]; then
  fail "no wasm at $wasm; run tools/build.sh"
else
  if python3 -I tools/wasm_inspect.py "$wasm" | tee /dev/stderr | grep -q "IMPORTS  : 0"; then
    pass "import section is empty"
  else
    fail "the engine imports host functions; it can call out"
  fi
fi

note "2. bundle is self-contained"
if [[ ! -f $bundle ]]; then
  fail "no bundle at $bundle; run tools/build.sh"
else
  # bundle.py refuses to write a bundle containing a forbidden construct, so
  # reaching here already means the scan passed. Re-run it to be explicit.
  if python3 -I tools/bundle.py >/dev/null; then
    pass "no network API or external URL in the shipped file"
  else
    fail "forbidden constructs present"
  fi
  if grep -qE '(src|href)=["'"'"']https?:' "$bundle"; then
    fail "an external resource is referenced"
  else
    pass "no external resource references"
  fi
fi

note "3. content security policy"
for directive in "connect-src 'none'" "object-src 'none'" "frame-src 'none'" "form-action 'none'" "base-uri 'none'"; do
  if grep -qF "$directive" "$bundle" 2>/dev/null; then
    pass "$directive"
  else
    fail "missing: $directive"
  fi
done

note "4. no persistence of sequence data"
# localStorage is used only for the theme preference.
if grep -oE 'localStorage\.[a-zA-Z]+\([^)]*\)' "$bundle" 2>/dev/null | grep -qvE "pd-theme"; then
  fail "localStorage is used for something other than the theme preference"
else
  pass "localStorage holds only the theme preference"
fi
for api in indexedDB openDatabase 'navigator\.storage'; do
  if grep -qE "$api" "$bundle" 2>/dev/null; then
    fail "persistent storage API present: $api"
  else
    pass "no $api"
  fi
done

note "5. test fixtures are synthetic"
if grep -rlE '[ACGT]{200,}' test-fixtures/ 2>/dev/null | grep -q .; then
  fail "a long literal sequence is checked in; confirm it is synthetic"
else
  pass "no long literal sequences in test-fixtures/"
fi

printf '\n'
if [[ $fails -eq 0 ]]; then
  printf 'All automated checks passed.\n'
else
  printf '%d check(s) FAILED.\n' "$fails"
fi

cat <<'MANUAL'

Manual check, in the browser (do this once per deployment):

  1. python3 -m http.server 8787 --bind 127.0.0.1 --directory dist
  2. Open http://127.0.0.1:8787/index.html, then DevTools.
  3. Paste this in the console and wait three seconds:

     window.__v = [];
     document.addEventListener('securitypolicyviolation',
       e => window.__v.push(e.violatedDirective + ' <- ' + e.blockedURI));
     fetch('https://example.com/a').catch(() => {});
     new XMLHttpRequest().open('GET', 'https://example.com/a');
     try { new WebSocket('wss://example.com/a'); } catch (e) {}
     try { new EventSource('https://example.com/a'); } catch (e) {}
     navigator.sendBeacon('https://example.com/b', 'x');
     setTimeout(() => console.log(window.__v), 2500);

     Expect a connect-src violation for each. Note that sendBeacon returns
     true even when blocked -- it means "queued", not "sent" -- so trust the
     violation list, not the return value.

  4. On the Network tab, load a sequence and run a design. Expect no request
     to any host other than 127.0.0.1.

  5. For the strictest deployment, open dist/index.html directly from the
     filesystem with no server running at all, and block the machine's
     outbound traffic at the OS firewall.

Remember what none of this covers: a compromised OS, a malicious browser
extension, local malware, or physical access to the machine. Endpoint security
is a separate control.
MANUAL

exit $fails
