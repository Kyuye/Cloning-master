//! Writes a sample workbook to stdout for the independent reader check in
//! tools/check_xlsx.sh. Development harness only.
use xlsx::{Cell, Sheet};
use std::io::Write;

fn main() {
    let mut a = Sheet::new("00_Overview");
    a.row(vec!["Field".into(), "Value".into()])
        .row(vec!["Design ID".into(), "D-2026-001".into()])
        .row(vec!["Product bp".into(), Cell::num(2400usize)])
        .row(vec!["Hostile name".into(), Cell::text("=cmd|'/c calc'!A1")])
        .row(vec!["Markup".into(), Cell::text("a<b>&\"c\"")]);
    let mut b = Sheet::new("03_PCR_Setup");
    b.row(vec!["Component".into(), "uL".into()])
        .row(vec!["2x master mix".into(), Cell::num(25.0)])
        .row(vec!["Water".into(), Cell::num(20.0)]);
    let data = xlsx::write_workbook(&[a, b]).expect("workbook");
    std::io::stdout().write_all(&data).unwrap();
}
