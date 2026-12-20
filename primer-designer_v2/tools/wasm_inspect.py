#!/usr/bin/env python3
"""Lists a WASM module's imports and exports.

The security claim this tool checks: the engine cannot reach the network or the
host at all, because it imports nothing. A WASM module can only call out
through a function the host supplied in its import section, so an empty import
section is a structural guarantee, not a policy.
"""
import sys, struct

def uleb(b, i):
    r = sh = 0
    while True:
        x = b[i]; i += 1
        r |= (x & 0x7f) << sh
        if not x & 0x80: return r, i
        sh += 7

KINDS = {0: "func", 1: "table", 2: "memory", 3: "global"}

def main(path):
    b = open(path, "rb").read()
    assert b[:4] == b"\0asm", "not a wasm module"
    ver = struct.unpack("<I", b[4:8])[0]
    print(f"module   : {path}")
    print(f"size     : {len(b):,} bytes")
    print(f"version  : {ver}")
    i = 8
    imports, exports, sections = [], [], []
    while i < len(b):
        sid = b[i]; i += 1
        size, i = uleb(b, i)
        body, i = b[i:i+size], i + size
        sections.append((sid, size))
        if sid == 2:   # imports
            j = 0
            n, j = uleb(body, j)
            for _ in range(n):
                ml, j = uleb(body, j); mod = body[j:j+ml].decode(); j += ml
                nl, j = uleb(body, j); nm = body[j:j+nl].decode(); j += nl
                k = body[j]; j += 1
                _, j = uleb(body, j)
                imports.append((mod, nm, KINDS.get(k, k)))
        elif sid == 7:  # exports
            j = 0
            n, j = uleb(body, j)
            for _ in range(n):
                nl, j = uleb(body, j); nm = body[j:j+nl].decode(); j += nl
                k = body[j]; j += 1
                _, j = uleb(body, j)
                exports.append((nm, KINDS.get(k, k)))

    print(f"sections : {len(sections)}")
    print(f"\nIMPORTS  : {len(imports)}")
    for mod, nm, k in imports:
        print(f"  !! {mod}.{nm}  ({k})")
    if not imports:
        print("  (none - the module has no way to call the host or the network)")
    print(f"\nEXPORTS  : {len(exports)}")
    for nm, k in sorted(exports):
        print(f"  {nm}  ({k})")
    return 0 if not imports else 1

if __name__ == "__main__":
    sys.exit(main(sys.argv[1]))
