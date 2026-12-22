//! Layer 0: Exact 4-bit IUPAC nucleotide algebra, reverse complement,
//! and circular DNA rotational equivalence (`RotEquiv` in `lean/CloningSpec/Topology.lean`).

#![forbid(unsafe_code)]

use std::fmt;

/// 4-bit IUPAC base representation (`A=0001, C=0010, G=0100, T=1000`).
#[derive(Clone, Copy, PartialEq, Eq, Hash, Debug)]
pub struct Base(u8);

impl Base {
    pub const A: Base = Base(0b0001);
    pub const C: Base = Base(0b0010);
    pub const G: Base = Base(0b0100);
    pub const T: Base = Base(0b1000);
    pub const N: Base = Base(0b1111);

    pub fn from_char(ch: char) -> Result<Self, String> {
        let bits = match ch.to_ascii_uppercase() {
            'A' => 0b0001,
            'C' => 0b0010,
            'G' => 0b0100,
            'T' | 'U' => 0b1000,
            'M' => 0b0011,
            'R' => 0b0101,
            'W' => 0b1001,
            'S' => 0b0110,
            'Y' => 0b1010,
            'K' => 0b1100,
            'V' => 0b0111,
            'H' => 0b1011,
            'D' => 0b1101,
            'B' => 0b1110,
            'N' => 0b1111,
            other => return Err(format!("invalid IUPAC nucleotide character: '{other}'")),
        };
        Ok(Base(bits))
    }

    pub fn to_char(self) -> char {
        match self.0 {
            0b0001 => 'A',
            0b0010 => 'C',
            0b0100 => 'G',
            0b1000 => 'T',
            0b0011 => 'M',
            0b0101 => 'R',
            0b1001 => 'W',
            0b0110 => 'S',
            0b1010 => 'Y',
            0b1100 => 'K',
            0b0111 => 'V',
            0b1011 => 'H',
            0b1101 => 'D',
            0b1110 => 'B',
            0b1111 => 'N',
            _ => '?',
        }
    }

    #[inline]
    pub fn bits(self) -> u8 {
        self.0
    }

    #[inline]
    pub fn is_definite(self) -> bool {
        self.0.count_ones() == 1
    }

    #[inline]
    pub fn is_gc(self) -> bool {
        self == Base::C || self == Base::G
    }

    /// Exact bitwise Watson-Crick complement (`A↔T`, `C↔G`), matching `Iupac.comp` in Lean 4.
    #[inline]
    pub fn comp(self) -> Base {
        let a = (self.0 & 0b0001) << 3;
        let c = (self.0 & 0b0010) << 1;
        let g = (self.0 & 0b0100) >> 1;
        let t = (self.0 & 0b1000) >> 3;
        Base(a | c | g | t)
    }

    /// True iff two IUPAC masks share at least one concrete base.
    #[inline]
    pub fn matches(self, other: Base) -> bool {
        (self.0 & other.0) != 0
    }

    /// Definite 0..4 index (`A=0, C=1, G=2, T=3`), `None` for ambiguous IUPAC codes.
    #[inline]
    pub fn definite_index(self) -> Option<usize> {
        match self.0 {
            0b0001 => Some(0),
            0b0010 => Some(1),
            0b0100 => Some(2),
            0b1000 => Some(3),
            _ => None,
        }
    }
}

impl fmt::Display for Base {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.to_char())
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Topology {
    Linear,
    Circular,
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Orientation {
    Plus,
    Minus,
}

/// Parses an ASCII DNA string (ignoring whitespace) into definite/IUPAC `Vec<Base>`.
pub fn parse_strand(s: &str) -> Result<Vec<Base>, String> {
    let mut out = Vec::with_capacity(s.len());
    for ch in s.chars() {
        if ch.is_ascii_whitespace() {
            continue;
        }
        out.push(Base::from_char(ch)?);
    }
    Ok(out)
}

pub fn format_strand(seq: &[Base]) -> String {
    seq.iter().map(|b| b.to_char()).collect()
}

pub fn revcomp(seq: &[Base]) -> Vec<Base> {
    seq.iter().rev().map(|b| b.comp()).collect()
}

pub fn rotate(seq: &[Base], k: usize) -> Vec<Base> {
    if seq.is_empty() {
        return Vec::new();
    }
    let r = k % seq.len();
    let mut out = Vec::with_capacity(seq.len());
    out.extend_from_slice(&seq[r..]);
    out.extend_from_slice(&seq[..r]);
    out
}

/// Circular slice starting at `start` (mod `n`) of length `len`.
pub fn circular_slice(seq: &[Base], start: usize, len: usize) -> Vec<Base> {
    if seq.is_empty() || len == 0 {
        return Vec::new();
    }
    let n = seq.len();
    let mut out = Vec::with_capacity(len);
    for i in 0..len {
        out.push(seq[(start + i) % n]);
    }
    out
}

/// Exact rotational equivalence (`RotEquiv` in Lean 4): returns the rotation offset `r`
/// such that `rotate(a, r) == b`, or `None` if not rotationally equivalent.
pub fn find_rotation(a: &[Base], b: &[Base]) -> Option<usize> {
    if a.len() != b.len() {
        return None;
    }
    if a.is_empty() {
        return Some(0);
    }
    let n = a.len();
    // O(n) via doubled buffer + simple KMP prefix function (deterministic, zero deps).
    let mut lps = vec![0usize; n];
    let mut len = 0usize;
    let mut i = 1usize;
    while i < n {
        if b[i] == b[len] {
            len += 1;
            lps[i] = len;
            i += 1;
        } else if len > 0 {
            len = lps[len - 1];
        } else {
            lps[i] = 0;
            i += 1;
        }
    }

    let mut j = 0usize;
    for idx in 0..(2 * n - 1) {
        let cur = a[idx % n];
        while j > 0 && cur != b[j] {
            j = lps[j - 1];
        }
        if cur == b[j] {
            j += 1;
            if j == n {
                return Some(idx + 1 - n);
            }
        }
    }
    None
}

pub fn rot_equiv(a: &[Base], b: &[Base]) -> bool {
    find_rotation(a, b).is_some()
}

pub fn gc_fraction(seq: &[Base]) -> f64 {
    if seq.is_empty() {
        return 0.0;
    }
    let gc = seq.iter().filter(|b| b.is_gc()).count();
    gc as f64 / seq.len() as f64
}

pub fn max_homopolymer(seq: &[Base]) -> usize {
    let mut best = 0usize;
    let mut cur = 0usize;
    let mut prev: Option<Base> = None;
    for &b in seq {
        if prev == Some(b) {
            cur += 1;
        } else {
            prev = Some(b);
            cur = 1;
        }
        if cur > best {
            best = cur;
        }
    }
    best
}

/// Exact template binding check matching `bindsExactAt` in `lean/CloningSpec/PcrAndSdm.lean`.
pub fn binds_exact_at(
    core: &[Base],
    template: &[Base],
    topology: Topology,
    pos: usize,
    orient: Orientation,
) -> bool {
    if core.is_empty() || template.is_empty() {
        return false;
    }
    if topology == Topology::Linear && pos + core.len() > template.len() {
        return false;
    }
    let slice = match topology {
        Topology::Linear => template[pos..pos + core.len()].to_vec(),
        Topology::Circular => circular_slice(template, pos, core.len()),
    };
    match orient {
        Orientation::Plus => slice == core,
        Orientation::Minus => revcomp(&slice) == core,
    }
}

/// Exact terminal-repeat circularization matching `collapseTerminalRepeat` in Lean 4.
pub fn collapse_terminal_repeat(amp: &[Base], ov: usize) -> Option<Vec<Base>> {
    if ov == 0 || amp.len() <= ov {
        return None;
    }
    let n = amp.len() - ov;
    if amp[..ov] == amp[n..] {
        Some(amp[..n].to_vec())
    } else {
        None
    }
}
