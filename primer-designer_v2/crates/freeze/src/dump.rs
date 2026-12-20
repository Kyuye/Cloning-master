//! Writing a sample workbook out for an independent reader to check.
//!
//! The engine's own tests assert what the sheets say, which proves the builder
//! agrees with itself. They cannot tell whether the bytes are a file Excel
//! will open: `xlsx` writes the ZIP container and the OOXML by hand, so the
//! only real check is a different implementation reading it back. That is what
//! `tools/verify_workbook.py` does, and this is how it gets a file.
//!
//! Gated behind an environment variable so the normal test run writes nothing:
//!
//! ```text
//! tools/check_workbook.sh
//! ```

#![cfg(test)]

/// Writes a filled twenty-sheet workbook when `DUMP_WORKBOOK` names a path.
///
/// Without the variable this is a no-op that still exercises the builder, so
/// it costs the ordinary test run nothing but a workbook it throws away.
#[test]
fn dump_workbook_for_external_verification() {
    let bytes = crate::workbook::tests_support::full_workbook_bytes();
    assert!(bytes.starts_with(b"PK"), "not a ZIP container");

    match std::env::var("DUMP_WORKBOOK") {
        Ok(path) if !path.trim().is_empty() => {
            std::fs::write(&path, &bytes)
                .unwrap_or_else(|e| panic!("could not write {path}: {e}"));
            println!("wrote {} bytes to {path}", bytes.len());
        }
        _ => {}
    }
}
