#!/usr/bin/env bash
# Cross-checks this workspace's Tm against Primer3's ntthal (PRD section 6).
#
# Development-time only. Every fixture is a synthetic sequence generated here,
# so no lab sequence is ever handed to an external binary.
set -euo pipefail

repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
out="${1:-/tmp/tm-check}"
mkdir -p "$out"

MV=50; DV=1.5; DNTP=0.8; CONC=400

# Synthetic fixtures spanning length, GC content and composition extremes.
python3 - > "$out/seqs.txt" <<'PY'
import random
random.seed(20261027)  # fixed seed: this fixture set must be reproducible
out = []
# Hand-picked spread of GC content at a typical primer length.
out += [
    "ATGCGTACGTTGACCTGTAA", "GCTAGCTAGGTCAAGCTTAC", "ACGTTGCAATCGGATCCTAG",
    "GCGCGCGCGCGCGCGCGCGC", "ATATATATATATATATATAT", "AAAAAAAAAAAAAAAAAAAA",
    "GGGGGGGGGGGGGGGGGGGG", "ATGCATGCATGCATGCATGC",
]
# Random sequences across lengths 8..40 and a range of GC targets.
for ln in list(range(8, 41, 2)):
    for gc in (0.2, 0.4, 0.5, 0.6, 0.8):
        n_gc = round(ln * gc)
        bases = ["G", "C"] * ln
        seq = [random.choice("GC") for _ in range(n_gc)] + \
              [random.choice("AT") for _ in range(ln - n_gc)]
        random.shuffle(seq)
        out.append("".join(seq))
for s in out:
    print(s)
PY

echo "fixtures: $(wc -l < "$out/seqs.txt")"

# Reference: ntthal, each sequence against its exact reverse complement.
docker run --rm -i -v "$out":/out lab-primer-ref:1 python3 - <<PY > "$out/ref.tsv"
import subprocess
comp = str.maketrans("ACGT", "TGCA")
for line in open("/out/seqs.txt"):
    s = line.strip()
    if not s:
        continue
    rc = s.translate(comp)[::-1]
    r = subprocess.run(
        ["ntthal", "-s1", s, "-s2", rc,
         "-mv", "$MV", "-dv", "$DV", "-n", "$DNTP", "-d", "$CONC", "-r"],
        capture_output=True, text=True)
    print(f"{s}\t{r.stdout.strip()}")
PY

# Ours.
docker run --rm -i \
  --user "$(id -u):$(id -g)" \
  -v "$repo":/work -w /work \
  -e HOME=/work/.cargo-home -e CARGO_HOME=/work/.cargo-home \
  -e CARGO_TARGET_DIR=/work/target \
  lab-primer-designer-build:1.90 \
  cargo run -q --example tm_dump -p primer-thermo -- \
    -mv "$MV" -dv "$DV" -n "$DNTP" -d "$CONC" \
  < "$out/seqs.txt" > "$out/ours.tsv"

python3 - "$out" <<'PY'
import sys, statistics
d = sys.argv[1]
ref = {}
for line in open(f"{d}/ref.tsv"):
    parts = line.rstrip("\n").split("\t")
    if len(parts) == 2 and parts[1]:
        try:
            ref[parts[0]] = float(parts[1])
        except ValueError:
            pass
ours = {}
for line in open(f"{d}/ours.tsv"):
    parts = line.rstrip("\n").split("\t")
    if len(parts) == 2 and not parts[1].startswith("ERR"):
        ours[parts[0]] = float(parts[1])

common = sorted(set(ref) & set(ours))
if not common:
    print("NO COMPARABLE ROWS"); sys.exit(1)
diffs = [(ours[s] - ref[s], s) for s in common]
vals = [x for x, _ in diffs]
print(f"compared      : {len(common)}")
print(f"mean delta    : {statistics.mean(vals):+.3f} C")
print(f"median delta  : {statistics.median(vals):+.3f} C")
print(f"stdev delta   : {statistics.pstdev(vals):.3f} C")
print(f"max |delta|   : {max(abs(x) for x in vals):.3f} C")
print("\nworst 12:")
for x, s in sorted(diffs, key=lambda t: -abs(t[0]))[:12]:
    print(f"  {x:+8.3f}  len={len(s):2d} gc={100*sum(c in 'GC' for c in s)/len(s):5.1f}%  "
          f"ref={ref[s]:7.3f} ours={ours[s]:7.3f}")
PY
