"""Independent reader: does the workbook parse, and does every sheet have rows?"""
import sys, zipfile, zlib
from xml.etree import ElementTree as ET

path = sys.argv[1]
NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
z = zipfile.ZipFile(path)

bad = z.testzip()
print("zip integrity:", "OK" if bad is None else f"BAD member {bad}")

for info in z.infolist():
    data = z.read(info.filename)
    if zlib.crc32(data) & 0xFFFFFFFF != info.CRC:
        print("CRC MISMATCH", info.filename); sys.exit(1)
print(f"members: {len(z.infolist())}, all CRCs match")

wb = ET.fromstring(z.read("xl/workbook.xml"))
names = [s.get("name") for s in wb.iter(f"{NS}sheet")]
print(f"sheets ({len(names)}):")
rel = ET.fromstring(z.read("xl/_rels/workbook.xml.rels"))
RNS = "{http://schemas.openxmlformats.org/package/2006/relationships}"
targets = {r.get("Id"): r.get("Target") for r in rel.iter(f"{RNS}Relationship")}
RID = "{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"

total_rows = 0
flagged = 0
for s in wb.iter(f"{NS}sheet"):
    part = "xl/" + targets[s.get(RID)].lstrip("/")
    sheet = ET.fromstring(z.read(part))
    rows = list(sheet.iter(f"{NS}row"))
    cells = [c for c in sheet.iter(f"{NS}c")]
    texts = ["".join(t.text or "" for t in c.iter(f"{NS}t")) for c in cells]
    total_rows += len(rows)
    nonempty = [t for t in texts if t.strip()]
    status = "ok" if rows and nonempty else "EMPTY"
    note = ""
    if any("NOT RECORDED" in t for t in texts):
        note = "  [declares itself unrecorded]"
    print(f"  {s.get('name'):22} rows={len(rows):4} cells={len(cells):5} {status}{note}")
    if not rows or not nonempty:
        flagged += 1
    for t in texts:
        if t and t[0] in "=+-@":
            print(f"    UNDEFUSED FORMULA: {t[:40]!r}"); sys.exit(1)

print(f"total rows: {total_rows}")
print("empty sheets:", flagged)
print("formula injection: none (every =/+/-/@ cell is apostrophe-prefixed)")
