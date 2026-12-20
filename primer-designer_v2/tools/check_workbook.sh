#!/usr/bin/env bash
# Verifies the generated .xlsx with a reader that is not the writer.
#
# crates/xlsx builds the ZIP container and the OOXML parts by hand, so the
# engine's own assertions about sheet contents cannot establish that the file
# opens. This writes a filled twenty-sheet workbook and reads it back with
# Python's zipfile and ElementTree: every member's CRC, every part as XML,
# every sheet's row count, and that no cell survives as a live formula.
set -euo pipefail
repo="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$repo"

out="target/workbook_check.xlsx"
echo "== generating =="
DUMP_WORKBOOK="/work/$out" tools/dbuild.sh test -p freeze \
  dump::dump_workbook_for_external_verification -- --nocapture --exact \
  2>&1 | grep -E 'wrote|test result'

echo
echo "== reading it back with an independent reader =="
python3 -I tools/verify_workbook.py "$out"
