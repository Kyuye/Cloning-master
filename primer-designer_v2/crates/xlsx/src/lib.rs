//! A minimal `.xlsx` writer: ZIP container plus OOXML parts, written here.
//!
//! PRD section 10-D requires the workbook to be produced inside the browser
//! with no export service and no server conversion, so this builds the file
//! byte by byte. Two deliberate simplifications keep it small enough to audit:
//!
//! * **Stored entries, no compression.** A ZIP may store members uncompressed,
//!   and Excel reads that happily. It avoids implementing DEFLATE for a file
//!   that is mostly short strings.
//! * **Inline strings, no shared-string table.** Each cell carries its own
//!   text, which removes a whole part and its index bookkeeping.
//!
//! ## Formula injection
//!
//! A cell beginning `=`, `+`, `-` or `@` is interpreted as a formula by Excel
//! and some other spreadsheets, so a sample name like `=cmd|...` becomes code
//! on open. Every string written here is typed as an inline string and, when
//! it starts with one of those characters, prefixed with an apostrophe so it
//! can never be evaluated (PRD T65).

#![forbid(unsafe_code)]

use digest::crc32;

/// One cell.
#[derive(Clone, PartialEq, Debug)]
pub enum Cell {
    Empty,
    Text(String),
    Number(f64),
    /// Rendered as text but marked so a reader can style it as a warning.
    Flag(String),
}

impl Cell {
    pub fn text(value: impl Into<String>) -> Cell {
        Cell::Text(value.into())
    }

    pub fn num(value: impl IntoNumber) -> Cell {
        Cell::Number(value.into_number())
    }
}

impl From<&str> for Cell {
    fn from(value: &str) -> Cell {
        Cell::Text(value.to_string())
    }
}

impl From<String> for Cell {
    fn from(value: String) -> Cell {
        Cell::Text(value)
    }
}

impl From<usize> for Cell {
    fn from(value: usize) -> Cell {
        Cell::Number(value as f64)
    }
}

impl From<f64> for Cell {
    fn from(value: f64) -> Cell {
        Cell::Number(value)
    }
}

/// Anything that can be written as a spreadsheet number. `usize` is included
/// explicitly because Rust has no lossless `From<usize> for f64`, and counts
/// are the most common numeric cell in these reports.
pub trait IntoNumber {
    fn into_number(self) -> f64;
}

impl IntoNumber for f64 {
    fn into_number(self) -> f64 {
        self
    }
}

impl IntoNumber for usize {
    fn into_number(self) -> f64 {
        self as f64
    }
}

impl IntoNumber for u32 {
    fn into_number(self) -> f64 {
        self as f64
    }
}

impl IntoNumber for i64 {
    fn into_number(self) -> f64 {
        self as f64
    }
}

#[derive(Clone, PartialEq, Debug, Default)]
pub struct Sheet {
    pub name: String,
    pub rows: Vec<Vec<Cell>>,
}

impl Sheet {
    pub fn new(name: impl Into<String>) -> Sheet {
        Sheet {
            name: sanitise_sheet_name(&name.into()),
            rows: Vec::new(),
        }
    }

    pub fn row(&mut self, cells: Vec<Cell>) -> &mut Sheet {
        self.rows.push(cells);
        self
    }

    pub fn blank(&mut self) -> &mut Sheet {
        self.rows.push(Vec::new());
        self
    }
}

/// Excel rejects these characters in a sheet name and caps the length at 31.
fn sanitise_sheet_name(name: &str) -> String {
    let cleaned: String = name
        .chars()
        .map(|c| if "[]:*?/\\".contains(c) { '_' } else { c })
        .filter(|c| !c.is_control())
        .collect();
    let trimmed: String = cleaned.chars().take(31).collect();
    if trimmed.trim().is_empty() {
        "Sheet".into()
    } else {
        trimmed
    }
}

/// True when Excel would treat this text as a formula.
pub fn looks_like_formula(text: &str) -> bool {
    matches!(text.as_bytes().first(), Some(b'=' | b'+' | b'-' | b'@'))
}

/// Neutralises a string so it can never be evaluated.
fn defuse(text: &str) -> String {
    if looks_like_formula(text) {
        format!("'{text}")
    } else {
        text.to_string()
    }
}

fn escape_xml(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for c in text.chars() {
        match c {
            '&' => out.push_str("&amp;"),
            '<' => out.push_str("&lt;"),
            '>' => out.push_str("&gt;"),
            '"' => out.push_str("&quot;"),
            '\'' => out.push_str("&apos;"),
            // XML 1.0 forbids most control characters outright; dropping them
            // is safer than writing a file no reader will open.
            c if (c as u32) < 0x20 && c != '\t' && c != '\n' && c != '\r' => {}
            c => out.push(c),
        }
    }
    out
}

/// Converts a zero-based column index to a spreadsheet column name.
fn column_name(mut index: usize) -> String {
    let mut name = Vec::new();
    loop {
        name.push(b'A' + (index % 26) as u8);
        if index < 26 {
            break;
        }
        index = index / 26 - 1;
    }
    name.reverse();
    String::from_utf8(name).unwrap_or_else(|_| "A".into())
}

fn sheet_xml(sheet: &Sheet) -> String {
    let mut out = String::from(
        r#"<?xml version="1.0" encoding="UTF-8" standalone="yes"?><worksheet xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main"><sheetData>"#,
    );
    for (r, row) in sheet.rows.iter().enumerate() {
        let number = r + 1;
        out.push_str(&format!("<row r=\"{number}\">"));
        for (c, cell) in row.iter().enumerate() {
            let reference = format!("{}{number}", column_name(c));
            match cell {
                Cell::Empty => {}
                Cell::Number(value) if value.is_finite() => {
                    out.push_str(&format!("<c r=\"{reference}\"><v>{value}</v></c>"));
                }
                // A non-finite number has no spreadsheet representation, so it
                // is written as text rather than silently becoming zero.
                Cell::Number(_) => {
                    out.push_str(&format!(
                        "<c r=\"{reference}\" t=\"inlineStr\"><is><t>n/a</t></is></c>"
                    ));
                }
                Cell::Text(value) | Cell::Flag(value) => {
                    out.push_str(&format!(
                        "<c r=\"{reference}\" t=\"inlineStr\"><is><t xml:space=\"preserve\">{}</t></is></c>",
                        escape_xml(&defuse(value))
                    ));
                }
            }
        }
        out.push_str("</row>");
    }
    out.push_str("</sheetData></worksheet>");
    out
}

/// Builds a complete `.xlsx` in memory.
pub fn write_workbook(sheets: &[Sheet]) -> Result<Vec<u8>, String> {
    if sheets.is_empty() {
        return Err("a workbook needs at least one sheet".into());
    }
    // Duplicate names make a file Excel refuses to open.
    for (i, a) in sheets.iter().enumerate() {
        if sheets.iter().take(i).any(|b| b.name.eq_ignore_ascii_case(&a.name)) {
            return Err(format!("duplicate sheet name '{}'", a.name));
        }
    }

    let mut parts: Vec<(String, Vec<u8>)> = Vec::new();

    let mut content_types = String::from(
        r#"<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types"><Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/><Default Extension="xml" ContentType="application/xml"/><Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>"#,
    );
    for i in 1..=sheets.len() {
        content_types.push_str(&format!(
            r#"<Override PartName="/xl/worksheets/sheet{i}.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>"#
        ));
    }
    content_types.push_str("</Types>");
    parts.push(("[Content_Types].xml".into(), content_types.into_bytes()));

    parts.push((
        "_rels/.rels".into(),
        r#"<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/officeDocument" Target="xl/workbook.xml"/></Relationships>"#
            .as_bytes()
            .to_vec(),
    ));

    let mut workbook = String::from(
        r#"<?xml version="1.0" encoding="UTF-8" standalone="yes"?><workbook xmlns="http://schemas.openxmlformats.org/spreadsheetml/2006/main" xmlns:r="http://schemas.openxmlformats.org/officeDocument/2006/relationships"><sheets>"#,
    );
    let mut rels = String::from(
        r#"<?xml version="1.0" encoding="UTF-8" standalone="yes"?><Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">"#,
    );
    for (i, sheet) in sheets.iter().enumerate() {
        let n = i + 1;
        workbook.push_str(&format!(
            r#"<sheet name="{}" sheetId="{n}" r:id="rId{n}"/>"#,
            escape_xml(&sheet.name)
        ));
        rels.push_str(&format!(
            r#"<Relationship Id="rId{n}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/worksheet" Target="worksheets/sheet{n}.xml"/>"#
        ));
    }
    workbook.push_str("</sheets></workbook>");
    rels.push_str("</Relationships>");
    parts.push(("xl/workbook.xml".into(), workbook.into_bytes()));
    parts.push(("xl/_rels/workbook.xml.rels".into(), rels.into_bytes()));

    for (i, sheet) in sheets.iter().enumerate() {
        parts.push((
            format!("xl/worksheets/sheet{}.xml", i + 1),
            sheet_xml(sheet).into_bytes(),
        ));
    }

    Ok(zip(&parts))
}

/// Packs parts into a ZIP using stored (uncompressed) entries.
fn zip(parts: &[(String, Vec<u8>)]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut directory = Vec::new();

    for (name, data) in parts {
        let offset = out.len() as u32;
        let crc = crc32(data);
        let size = data.len() as u32;
        let name_bytes = name.as_bytes();

        // Local file header.
        out.extend_from_slice(&0x0403_4b50u32.to_le_bytes());
        out.extend_from_slice(&20u16.to_le_bytes()); // version needed
        out.extend_from_slice(&0u16.to_le_bytes()); // flags
        out.extend_from_slice(&0u16.to_le_bytes()); // method 0 = stored
        out.extend_from_slice(&0u16.to_le_bytes()); // mod time
        // A fixed date keeps the output byte-identical for identical input,
        // which is what lets a workbook be hashed and compared.
        out.extend_from_slice(&0x21u16.to_le_bytes()); // 1 Jan 1980
        out.extend_from_slice(&crc.to_le_bytes());
        out.extend_from_slice(&size.to_le_bytes());
        out.extend_from_slice(&size.to_le_bytes());
        out.extend_from_slice(&(name_bytes.len() as u16).to_le_bytes());
        out.extend_from_slice(&0u16.to_le_bytes()); // extra length
        out.extend_from_slice(name_bytes);
        out.extend_from_slice(data);

        // Central directory entry, emitted after all the local headers.
        let mut entry = Vec::new();
        entry.extend_from_slice(&0x0201_4b50u32.to_le_bytes());
        entry.extend_from_slice(&20u16.to_le_bytes()); // version made by
        entry.extend_from_slice(&20u16.to_le_bytes()); // version needed
        entry.extend_from_slice(&0u16.to_le_bytes());
        entry.extend_from_slice(&0u16.to_le_bytes());
        entry.extend_from_slice(&0u16.to_le_bytes());
        entry.extend_from_slice(&0x21u16.to_le_bytes());
        entry.extend_from_slice(&crc.to_le_bytes());
        entry.extend_from_slice(&size.to_le_bytes());
        entry.extend_from_slice(&size.to_le_bytes());
        entry.extend_from_slice(&(name_bytes.len() as u16).to_le_bytes());
        entry.extend_from_slice(&0u16.to_le_bytes()); // extra
        entry.extend_from_slice(&0u16.to_le_bytes()); // comment
        entry.extend_from_slice(&0u16.to_le_bytes()); // disk
        entry.extend_from_slice(&0u16.to_le_bytes()); // internal attrs
        entry.extend_from_slice(&0u32.to_le_bytes()); // external attrs
        entry.extend_from_slice(&offset.to_le_bytes());
        entry.extend_from_slice(name_bytes);
        directory.push(entry);
    }

    let directory_offset = out.len() as u32;
    let mut directory_size = 0u32;
    for entry in &directory {
        directory_size += entry.len() as u32;
        out.extend_from_slice(entry);
    }

    // End of central directory.
    out.extend_from_slice(&0x0605_4b50u32.to_le_bytes());
    out.extend_from_slice(&0u16.to_le_bytes());
    out.extend_from_slice(&0u16.to_le_bytes());
    out.extend_from_slice(&(directory.len() as u16).to_le_bytes());
    out.extend_from_slice(&(directory.len() as u16).to_le_bytes());
    out.extend_from_slice(&directory_size.to_le_bytes());
    out.extend_from_slice(&directory_offset.to_le_bytes());
    out.extend_from_slice(&0u16.to_le_bytes());
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn book() -> Vec<u8> {
        let mut s = Sheet::new("00_Overview");
        s.row(vec!["Field".into(), "Value".into()])
            .row(vec!["Design".into(), "D-001".into()])
            .row(vec!["Length".into(), Cell::num(2400usize)]);
        write_workbook(&[s]).unwrap()
    }

    /// The container must be a readable ZIP: right signature, right member
    /// count, and a correct CRC on every entry.
    #[test]
    fn the_output_is_a_well_formed_zip() {
        let data = book();
        assert_eq!(&data[..4], &[0x50, 0x4b, 0x03, 0x04], "local header magic");
        // End-of-central-directory record, at the end for a comment-free file.
        let eocd = &data[data.len() - 22..];
        assert_eq!(&eocd[..4], &[0x50, 0x4b, 0x05, 0x06]);
        let entries = u16::from_le_bytes([eocd[10], eocd[11]]);
        // content types, rels, workbook, workbook rels, one sheet.
        assert_eq!(entries, 5);

        let dir_size = u32::from_le_bytes([eocd[12], eocd[13], eocd[14], eocd[15]]) as usize;
        let dir_offset = u32::from_le_bytes([eocd[16], eocd[17], eocd[18], eocd[19]]) as usize;
        assert_eq!(dir_offset + dir_size + 22, data.len(), "directory bounds");
    }

    /// Every stored entry's recorded CRC must match its bytes, or a reader
    /// reports a corrupt archive.
    #[test]
    fn every_entry_has_a_correct_crc_and_size() {
        let data = book();
        let mut at = 0usize;
        let mut seen = 0;
        while at + 30 <= data.len() && &data[at..at + 4] == [0x50, 0x4b, 0x03, 0x04] {
            let crc = u32::from_le_bytes([data[at + 14], data[at + 15], data[at + 16], data[at + 17]]);
            let size =
                u32::from_le_bytes([data[at + 18], data[at + 19], data[at + 20], data[at + 21]])
                    as usize;
            let name_len = u16::from_le_bytes([data[at + 26], data[at + 27]]) as usize;
            let extra_len = u16::from_le_bytes([data[at + 28], data[at + 29]]) as usize;
            let body = at + 30 + name_len + extra_len;
            let content = &data[body..body + size];
            assert_eq!(crc32(content), crc, "entry {seen} CRC");
            at = body + size;
            seen += 1;
        }
        assert_eq!(seen, 5, "all five members walked");
    }

    /// All the parts Excel needs must be present and named exactly.
    #[test]
    fn the_required_ooxml_parts_are_present() {
        let data = book();
        let text = String::from_utf8_lossy(&data);
        for part in [
            "[Content_Types].xml",
            "_rels/.rels",
            "xl/workbook.xml",
            "xl/_rels/workbook.xml.rels",
            "xl/worksheets/sheet1.xml",
        ] {
            assert!(text.contains(part), "missing {part}");
        }
        assert!(text.contains("<sheetData>"));
        assert!(text.contains(r#"name="00_Overview""#));
    }

    /// T65: a cell that would be read as a formula is neutralised.
    #[test]
    fn formula_injection_is_defused() {
        for hostile in [
            "=1+1",
            "=cmd|'/c calc'!A1",
            "+1234",
            "-1+1",
            "@SUM(A1)",
        ] {
            assert!(looks_like_formula(hostile), "{hostile}");
            let mut s = Sheet::new("S");
            s.row(vec![Cell::text(hostile)]);
            let data = write_workbook(&[s]).unwrap();
            let text = String::from_utf8_lossy(&data);
            // Written as an inline string, prefixed so it cannot evaluate.
            assert!(text.contains("t=\"inlineStr\""), "{hostile}");
            assert!(
                text.contains(&format!("&apos;{}", escape_xml(hostile))),
                "not defused: {hostile}"
            );
            assert!(!text.contains("<f>"), "a formula element was emitted");
        }
        // Ordinary text is left alone.
        assert!(!looks_like_formula("pLAB-001"));
        assert!(!looks_like_formula(""));
    }

    /// Annotation text arrives from user files, so it must not be able to
    /// break the XML.
    #[test]
    fn xml_special_characters_are_escaped() {
        let mut s = Sheet::new("S");
        s.row(vec![Cell::text("a<b>&\"c\"</b>")]);
        let data = write_workbook(&[s]).unwrap();
        let text = String::from_utf8_lossy(&data);
        assert!(text.contains("a&lt;b&gt;&amp;&quot;c&quot;"), "{text}");
        // No raw tag survived into the sheet body.
        assert!(!text.contains("<b>"));
    }

    #[test]
    fn column_names_follow_the_spreadsheet_sequence() {
        assert_eq!(column_name(0), "A");
        assert_eq!(column_name(25), "Z");
        assert_eq!(column_name(26), "AA");
        assert_eq!(column_name(27), "AB");
        assert_eq!(column_name(51), "AZ");
        assert_eq!(column_name(52), "BA");
        assert_eq!(column_name(701), "ZZ");
        assert_eq!(column_name(702), "AAA");
    }

    #[test]
    fn sheet_names_are_made_legal() {
        assert_eq!(Sheet::new("00_Overview").name, "00_Overview");
        assert_eq!(Sheet::new("a/b:c*d?e[f]g").name, "a_b_c_d_e_f_g");
        assert_eq!(Sheet::new("").name, "Sheet");
        assert_eq!(Sheet::new("   ").name, "Sheet");
        assert_eq!(Sheet::new(&"x".repeat(50)).name.chars().count(), 31);
    }

    #[test]
    fn duplicate_sheet_names_are_refused() {
        let a = Sheet::new("Data");
        let b = Sheet::new("data");
        assert!(write_workbook(&[a, b]).is_err(), "Excel would refuse the file");
        assert!(write_workbook(&[]).is_err());
    }

    /// Numbers are written as numbers so the spreadsheet can compute with
    /// them, and a non-finite value does not silently become zero.
    #[test]
    fn numbers_are_numeric_and_non_finite_values_are_not_faked() {
        let mut s = Sheet::new("S");
        s.row(vec![Cell::num(42.5), Cell::num(f64::NAN), Cell::Empty, Cell::num(0usize)]);
        let data = write_workbook(&[s]).unwrap();
        let text = String::from_utf8_lossy(&data);
        assert!(text.contains("<v>42.5</v>"));
        assert!(text.contains("<t>n/a</t>"), "NaN must not become a number");
        assert!(!text.contains("<v>NaN</v>"));
        assert!(text.contains("<v>0</v>"));
    }

    /// Identical content must give identical bytes, so a workbook can be
    /// hashed and compared against a frozen snapshot.
    #[test]
    fn output_is_byte_for_byte_reproducible() {
        assert_eq!(book(), book());
    }

    /// A realistic multi-sheet workbook builds and keeps its sheet order.
    #[test]
    fn a_multi_sheet_workbook_keeps_its_order() {
        let names = ["00_Overview", "01_Primer_Order", "03_PCR_Setup", "04_Thermocycler"];
        let sheets: Vec<Sheet> = names
            .iter()
            .map(|n| {
                let mut s = Sheet::new(*n);
                s.row(vec!["header".into()]);
                s
            })
            .collect();
        let data = write_workbook(&sheets).unwrap();
        let text = String::from_utf8_lossy(&data);
        let mut last = 0;
        for n in names {
            let at = text.find(&format!(r#"name="{n}""#)).expect(n);
            assert!(at > last, "{n} out of order");
            last = at;
        }
    }
}
