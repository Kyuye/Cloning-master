//! Layer 2A: Exact SantaLucia (1998) nearest-neighbor thermodynamics,
//! fixed-point integer `(dH10, dS10)` matching `lean/CloningSpec/Thermo.lean` bit-for-bit,
//! salt-corrected `Tm`, whole-oligo hairpin, homodimer, heterodimer, and slippage scanner.

#![forbid(unsafe_code)]

use crate::base::{revcomp, Base};

const R: f64 = 1.987;
const KELVIN: f64 = 273.15;

/// Fixed-point SantaLucia (1998) unified nearest-neighbor parameters (`dH * 10`, `dS * 10`).
/// Bit-for-bit identical to `nnDoublet` in `lean/CloningSpec/Thermo.lean` and Primer3 `ntthal`.
const NN_INT: [(i64, i64); 16] = {
    let mut t = [(0, 0); 16];
    // A=0, C=1, G=2, T=3
    t[0 * 4 + 0] = (-79, -222); // AA/TT
    t[0 * 4 + 3] = (-72, -204); // AT/AT
    t[3 * 4 + 0] = (-72, -213); // TA/TA
    t[1 * 4 + 0] = (-85, -227); // CA/TG
    t[2 * 4 + 3] = (-84, -224); // GT/AC
    t[1 * 4 + 3] = (-78, -210); // CT/AG
    t[2 * 4 + 0] = (-82, -222); // GA/TC
    t[1 * 4 + 2] = (-106, -272); // CG/CG
    t[2 * 4 + 1] = (-98, -244); // GC/GC
    t[2 * 4 + 2] = (-80, -199); // GG/CC
    // Reverse-complement symmetry
    t[3 * 4 + 3] = t[0 * 4 + 0]; // TT
    t[3 * 4 + 2] = t[1 * 4 + 0]; // TG
    t[0 * 4 + 1] = t[2 * 4 + 3]; // AC
    t[0 * 4 + 2] = t[1 * 4 + 3]; // AG
    t[3 * 4 + 1] = t[2 * 4 + 0]; // TC
    t[1 * 4 + 1] = t[2 * 4 + 2]; // CC
    t
};

const INIT_GC_INT: (i64, i64) = (1, -28);
const INIT_AT_INT: (i64, i64) = (23, 41);

/// Exact integer-scaled duplex enthalpy (`0.1 kcal/mol`) and entropy (`0.1 cal/(mol·K)`),
/// matching `ThermoInt` in `lean/CloningSpec/Thermo.lean`.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct ThermoInt {
    pub dh10: i64,
    pub ds10: i64,
}

impl ThermoInt {
    pub fn dh_kcal(self) -> f64 {
        self.dh10 as f64 / 10.0
    }

    pub fn ds_cal(self) -> f64 {
        self.ds10 as f64 / 10.0
    }

    pub fn dg_1m(self, temp_c: f64) -> f64 {
        self.dh_kcal() - (temp_c + KELVIN) * self.ds_cal() / 1000.0
    }
}

#[derive(Clone, Copy, PartialEq, Debug)]
pub struct PcrConditions {
    pub monovalent_mm: f64,
    pub divalent_mm: f64,
    pub dntp_mm: f64,
    pub primer_nm: f64,
}

impl Default for PcrConditions {
    /// Standard lab PCR defaults matching `primer-thermo`: 50 mM Na+, 1.5 mM Mg2+, 0.8 mM dNTP, 400 nM primer.
    fn default() -> Self {
        Self {
            monovalent_mm: 50.0,
            divalent_mm: 1.5,
            dntp_mm: 0.8,
            primer_nm: 400.0,
        }
    }
}

impl PcrConditions {
    /// Platinum SuperFi II official buffer (`1.75 mM MgCl2`, `0.8 mM dNTP`, `500 nM primer`).
    pub fn superfi_ii() -> Self {
        Self {
            monovalent_mm: 50.0,
            divalent_mm: 1.75,
            dntp_mm: 0.8,
            primer_nm: 500.0,
        }
    }

    /// KOD Hot Start standard reaction (`1.5 mM MgSO4`, `0.8 mM dNTP`, `300 nM primer`).
    pub fn kod_hot_start() -> Self {
        Self {
            monovalent_mm: 50.0,
            divalent_mm: 1.5,
            dntp_mm: 0.8,
            primer_nm: 300.0,
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum ThermoError {
    TooShort,
    AmbiguousBase { at: usize },
}

/// Exact integer-scaled `duplexThermo` matching `lean/CloningSpec/Thermo.lean`.
/// Strictly refuses ambiguous IUPAC bases (PRD T33).
pub fn duplex_thermo_int(seq: &[Base]) -> Result<ThermoInt, ThermoError> {
    if seq.len() < 2 {
        return Err(ThermoError::TooShort);
    }
    let mut idx = Vec::with_capacity(seq.len());
    for (i, &b) in seq.iter().enumerate() {
        match b.definite_index() {
            Some(k) => idx.push(k),
            None => return Err(ThermoError::AmbiguousBase { at: i }),
        }
    }
    let mut dh10 = 0i64;
    let mut ds10 = 0i64;
    for w in idx.windows(2) {
        let (h, s) = NN_INT[w[0] * 4 + w[1]];
        dh10 += h;
        ds10 += s;
    }
    for &end in &[idx[0], idx[idx.len() - 1]] {
        let (h, s) = if end == 1 || end == 2 {
            INIT_GC_INT
        } else {
            INIT_AT_INT
        };
        dh10 += h;
        ds10 += s;
    }
    Ok(ThermoInt { dh10, ds10 })
}

pub fn salt_corrected_ds(ds_cal: f64, seq_len: usize, c: &PcrConditions) -> f64 {
    let free_mg = (c.divalent_mm - c.dntp_mm).max(0.0);
    let na_eq_mm = c.monovalent_mm + 120.0 * free_mg.sqrt();
    let na_eq_m = (na_eq_mm / 1000.0).max(1e-6);
    ds_cal + 0.368 * (seq_len as f64 - 1.0) * na_eq_m.ln()
}

pub fn is_self_complementary(seq: &[Base]) -> bool {
    let n = seq.len();
    if n == 0 || n % 2 != 0 {
        return false;
    }
    seq == revcomp(seq).as_slice()
}

/// Core-only SantaLucia (1998) melting temperature in Celsius.
pub fn tm_sl98(seq: &[Base], c: &PcrConditions) -> Result<f64, ThermoError> {
    let t = duplex_thermo_int(seq)?;
    let ds = salt_corrected_ds(t.ds_cal(), seq.len(), c);
    let ct = (c.primer_nm / 1e9).max(1e-12);
    let div = if is_self_complementary(seq) { 1.0 } else { 4.0 };
    let tm_k = (t.dh_kcal() * 1000.0) / (ds + R * (ct / div).ln());
    Ok(tm_k - KELVIN)
}

#[derive(Clone, Debug)]
pub struct StructureHit {
    pub dg37: f64,
    pub tm_c: Option<f64>,
    pub pairs: usize,
    pub motif: String,
    pub three_prime_anchored: bool,
}

impl StructureHit {
    pub fn none() -> Self {
        Self {
            dg37: 0.0,
            tm_c: None,
            pairs: 0,
            motif: String::new(),
            three_prime_anchored: false,
        }
    }
}

/// Whole-oligo hairpin screening matching `primer-thermo/src/lib.rs`.
pub fn worst_hairpin(seq: &[Base], c: &PcrConditions, min_loop: usize) -> StructureHit {
    let n = seq.len();
    let mut best = StructureHit::none();
    if n < 4 + min_loop {
        return best;
    }
    for i in 0..n {
        for j in (i + min_loop + 2)..=n {
            let mut a = i as isize;
            let mut b = j as isize - 1;
            let mut stem = Vec::new();
            while a >= 0 && b < n as isize && a < b {
                let x = seq[a as usize];
                let y = seq[b as usize];
                if !(x.is_definite() && y.is_definite() && x == y.comp()) {
                    break;
                }
                if (b - a) as usize <= min_loop {
                    break;
                }
                stem.push(x);
                a -= 1;
                b += 1;
            }
            if stem.len() < 3 {
                continue;
            }
            let Ok(t) = duplex_thermo_int(&stem) else {
                continue;
            };
            let actual_loop = ((b - a - 1) as usize).saturating_sub(2).max(3);
            let loop_penalty =
                1.75 * R * (KELVIN + 37.0) * (actual_loop as f64).ln() / 1000.0;
            let dg = t.dg_1m(37.0) + loop_penalty;
            if dg < best.dg37 {
                let ds = salt_corrected_ds(t.ds_cal(), stem.len(), c);
                let tm = (t.dh_kcal() * 1000.0) / ds - KELVIN;
                best = StructureHit {
                    dg37: dg,
                    tm_c: Some(tm),
                    pairs: stem.len(),
                    motif: stem.iter().map(|x| x.to_char()).collect(),
                    three_prime_anchored: false,
                };
            }
        }
    }
    best
}

#[derive(Clone, Debug)]
pub struct DimerReport {
    pub worst_overall: StructureHit,
    pub worst_three_prime: StructureHit,
}

/// Scans all antiparallel alignments of `s1` against `s2`.
/// When `skip_intended_5p_overlap` is `Some(ov_len)`, skips the exact intended 5'-tail overlap
/// register so that unintended slippage alignments (e.g. `GGTGGCGGA` 9-bp repeat!) are exposed!
pub fn scan_dimers(
    s1: &[Base],
    s2: &[Base],
    c: &PcrConditions,
    skip_intended_5p_overlap: Option<usize>,
) -> DimerReport {
    let n1 = s1.len() as isize;
    let n2 = s2.len() as isize;
    let s2r: Vec<Base> = s2.iter().rev().copied().collect();
    let skip_shift = skip_intended_5p_overlap.map(|ov| -(n2 - ov as isize));

    let mut worst_overall = StructureHit::none();
    let mut worst_three_prime = StructureHit::none();

    for shift in -(n2 - 1)..n1 {
        if skip_shift == Some(shift) {
            continue;
        }
        let i_start = shift.max(0);
        let i_end = n1.min(n2 + shift);
        let mut run: Vec<(usize, usize, Base)> = Vec::new();

        let flush = |run: &mut Vec<(usize, usize, Base)>,
                     worst_overall: &mut StructureHit,
                     worst_three_prime: &mut StructureHit| {
            if run.len() >= 3 {
                let st: Vec<Base> = run.iter().map(|x| x.2).collect();
                if let Ok(t) = duplex_thermo_int(&st) {
                    let dg = t.dg_1m(37.0);
                    let tm = tm_sl98(&st, c).ok();
                    let end3 = run.last().unwrap().0 == (n1 as usize - 1)
                        || run.first().unwrap().1 == (n2 as usize - 1);
                    let hit = StructureHit {
                        dg37: dg,
                        tm_c: tm,
                        pairs: st.len(),
                        motif: st.iter().map(|b| b.to_char()).collect(),
                        three_prime_anchored: end3,
                    };
                    if dg < worst_overall.dg37 {
                        *worst_overall = hit.clone();
                    }
                    if end3 && dg < worst_three_prime.dg37 {
                        *worst_three_prime = hit;
                    }
                }
            }
            run.clear();
        };

        for i in i_start..i_end {
            let j = (i - shift) as usize;
            let b1 = s1[i as usize];
            let b2 = s2r[j];
            if b1.is_definite() && b2.is_definite() && b1 == b2.comp() {
                run.push((i as usize, (n2 as usize - 1) - j, b1));
            } else {
                flush(&mut run, &mut worst_overall, &mut worst_three_prime);
            }
        }
        flush(&mut run, &mut worst_overall, &mut worst_three_prime);
    }

    DimerReport {
        worst_overall,
        worst_three_prime,
    }
}
