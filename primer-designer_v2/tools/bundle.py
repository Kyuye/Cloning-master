#!/usr/bin/env python3
"""Assembles dist/index.html: one self-contained file, no external references.

The WASM module is embedded as base64 rather than fetched. That is what lets
the page declare `connect-src 'none'` -- with nothing to fetch, every network
API can be switched off at the browser level -- and it means the bundle opens
straight from file:// with no server and no install step.

Run via tools/build.sh, which builds the WASM first.
"""
import base64
import hashlib
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
WEB = ROOT / "web"
WASM = ROOT / "target/wasm32-unknown-unknown/release/wasm_api.wasm"
OUT_DIR = ROOT / "dist"

# Anything that could reach the network or execute fetched code. The built
# bundle is scanned for these; a hit fails the build rather than shipping.
FORBIDDEN = [
    r"\bfetch\s*\(",
    r"\bXMLHttpRequest\b",
    r"\bWebSocket\b",
    r"\bEventSource\b",
    r"\bsendBeacon\b",
    r"\bnavigator\.sendBeacon\b",
    r"\bimportScripts\s*\(",
    r"\bimport\s*\(",
    r"\bnew\s+Worker\s*\(",
    r"\bSharedWorker\b",
    r"\bserviceWorker\b",
    r"\bRTCPeerConnection\b",
    r"\bWebTransport\b",
    r"\bnew\s+Image\s*\(",
    r"\bdocument\.write\b",
    r"\binnerHTML\b",
    r"\bouterHTML\b",
    r"\bnew\s+Function\b",
    r"\beval\s*\(",
    # Any absolute URL to another host.
    r"https?://(?!localhost|127\.0\.0\.1)",
    r"\bsrc\s*=\s*[\"']https?:",
    r"\bhref\s*=\s*[\"']https?:",
]


def fail(message):
    print(f"bundle: ERROR {message}", file=sys.stderr)
    sys.exit(1)


def strip_comments(text):
    """Blanks out comments while preserving string literals and line numbering.

    Scanning has to ignore comments, because the sources legitimately discuss
    the very APIs that are banned ("this file contains no fetch...").

    Naively deleting everything after `//` would be worse than useless: it
    would also delete the tail of a string like "https://example.com", hiding
    exactly the kind of line this scan exists to catch. So this walks the text
    with a small state machine that knows about quotes, and replaces only
    comment characters with spaces. Newlines are kept so reported line numbers
    still match the file.
    """
    out = list(text)
    i, n = 0, len(text)
    # None, or the character that will end the current string.
    quote = None

    def blank(start, end):
        for k in range(start, end):
            if out[k] != "\n":
                out[k] = " "

    while i < n:
        ch = text[i]
        if quote is not None:
            if ch == "\\":
                i += 2
                continue
            if ch == quote:
                quote = None
            i += 1
            continue
        if ch in "\"'`":
            quote = ch
            i += 1
            continue
        if text.startswith("<!--", i):
            end = text.find("-->", i)
            end = n if end == -1 else end + 3
            blank(i, end)
            i = end
            continue
        if text.startswith("/*", i):
            end = text.find("*/", i)
            end = n if end == -1 else end + 2
            blank(i, end)
            i = end
            continue
        if text.startswith("//", i):
            end = text.find("\n", i)
            end = n if end == -1 else end
            blank(i, end)
            i = end
            continue
        i += 1
    return "".join(out)


def main():
    for path in (WEB / "index.html", WEB / "app.js", WEB / "styles.css", WEB / "library.js"):
        if not path.is_file():
            fail(f"missing {path.relative_to(ROOT)}")
    if not WASM.is_file():
        fail(f"missing {WASM.relative_to(ROOT)}; build the wasm target first")

    html = (WEB / "index.html").read_text(encoding="utf-8")
    app = (WEB / "app.js").read_text(encoding="utf-8")
    library = (WEB / "library.js").read_text(encoding="utf-8")
    css = (WEB / "styles.css").read_text(encoding="utf-8")
    wasm = WASM.read_bytes()

    wasm_b64 = base64.b64encode(wasm).decode("ascii")
    wasm_sha = hashlib.sha256(wasm).hexdigest()

    # Wrap the base64 so the generated file stays readable in an editor.
    wrapped = "\n".join(wasm_b64[i : i + 120] for i in range(0, len(wasm_b64), 120))

    if "<!-- STYLES -->" not in html or "<!-- SCRIPTS -->" not in html:
        fail("index.html is missing its STYLES or SCRIPTS placeholder")

    html = html.replace("<!-- STYLES -->", f"<style>\n{css}\n</style>")

    scripts = (
        "<script>\n"
        f"// SHA-256 of the embedded engine: {wasm_sha}\n"
        f"// {len(wasm):,} bytes of WebAssembly, 0 imports.\n"
        'const WASM_BASE64 = "' + wrapped.replace("\n", '"\n  + "') + '";\n'
        "</script>\n"
        f"<script>\n{library}\n</script>\n"
        f"<script>\n{app}\n</script>"
    )
    html = html.replace("<!-- SCRIPTS -->", scripts)

    # Scan the assembled document, not the sources, so anything introduced by
    # the bundling step is caught too. Comments are blanked first; the base64
    # blob is replaced with filler because it is opaque data whose letters
    # would otherwise trip the word-boundary patterns by chance.
    blob_start = html.find('const WASM_BASE64 = "')
    blob_end = html.find("</script>", blob_start)
    scanned = html[:blob_start] + " " * (blob_end - blob_start) + html[blob_end:]
    scanned = strip_comments(scanned)
    assert len(scanned) == len(html), "scan text must stay aligned with the output"

    problems = []
    for pattern in FORBIDDEN:
        for m in re.finditer(pattern, scanned):
            line = scanned.count("\n", 0, m.start()) + 1
            problems.append(f"line {line}: {pattern} -> {m.group(0)[:60]!r}")
    if problems:
        print("bundle: forbidden constructs in the output:", file=sys.stderr)
        for p in problems:
            print(f"  {p}", file=sys.stderr)
        fail(f"{len(problems)} forbidden construct(s); refusing to write a bundle")

    OUT_DIR.mkdir(exist_ok=True)
    out = OUT_DIR / "index.html"
    out.write_text(html, encoding="utf-8")

    bundle_sha = hashlib.sha256(out.read_bytes()).hexdigest()
    (OUT_DIR / "SHA256SUMS.txt").write_text(
        f"{bundle_sha}  index.html\n{wasm_sha}  wasm_api.wasm (embedded)\n",
        encoding="utf-8",
    )

    print(f"bundle: wrote {out.relative_to(ROOT)}")
    print(f"  size        : {out.stat().st_size:,} bytes")
    print(f"  wasm        : {len(wasm):,} bytes, sha256 {wasm_sha[:16]}...")
    print(f"  bundle sha  : {bundle_sha}")
    print("  external refs: none (single self-contained file)")


if __name__ == "__main__":
    main()
