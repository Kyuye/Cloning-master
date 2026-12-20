//! Core DNA representation: IUPAC bases, topology-aware sequences, strands.
//!
//! Coordinates are **0-based half-open** internally, per PRD section 2. Conversion
//! to the 1-based inclusive form used in the UI and GenBank output happens only
//! at the presentation boundary, never here.
//!
//! No I/O, no randomness, no clocks: every function is a pure computation so the
//! same inputs always yield the same design.

#![forbid(unsafe_code)]

pub mod feature;
pub mod orf;
pub mod translate;

pub use feature::{Feature, FeatureKind};

/// A single IUPAC nucleotide code, stored as a 4-bit set over {A, C, G, T}.
///
/// Representing a base as the *set of bases it could be* makes ambiguity handling
/// fall out of bit arithmetic: complementing is a bit permutation, and asking
/// "could these two bases pair" is a single AND. `A=1, C=2, G=4, T=8`.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub struct Nuc(u8);

impl Nuc {
    pub const A: Nuc = Nuc(0b0001);
    pub const C: Nuc = Nuc(0b0010);
    pub const G: Nuc = Nuc(0b0100);
    pub const T: Nuc = Nuc(0b1000);
    pub const N: Nuc = Nuc(0b1111);

    /// Parses one ASCII character. `U` is accepted as `T`; gaps and whitespace
    /// are rejected so that callers must normalise explicitly rather than
    /// silently dropping positions and shifting every downstream coordinate.
    pub fn from_ascii(c: u8) -> Option<Nuc> {
        let mask = match c.to_ascii_uppercase() {
            b'A' => 0b0001,
            b'C' => 0b0010,
            b'G' => 0b0100,
            b'T' | b'U' => 0b1000,
            b'R' => 0b0101, // A/G
            b'Y' => 0b1010, // C/T
            b'S' => 0b0110, // C/G
            b'W' => 0b1001, // A/T
            b'K' => 0b1100, // G/T
            b'M' => 0b0011, // A/C
            b'B' => 0b1110, // C/G/T
            b'D' => 0b1101, // A/G/T
            b'H' => 0b1011, // A/C/T
            b'V' => 0b0111, // A/C/G
            b'N' => 0b1111,
            _ => return None,
        };
        Some(Nuc(mask))
    }

    pub fn to_ascii(self) -> u8 {
        match self.0 {
            0b0001 => b'A',
            0b0010 => b'C',
            0b0100 => b'G',
            0b1000 => b'T',
            0b0101 => b'R',
            0b1010 => b'Y',
            0b0110 => b'S',
            0b1001 => b'W',
            0b1100 => b'K',
            0b0011 => b'M',
            0b1110 => b'B',
            0b1101 => b'D',
            0b1011 => b'H',
            0b0111 => b'V',
            0b1111 => b'N',
            _ => b'?',
        }
    }

    /// Watson-Crick complement. A<->T swaps bits 0 and 3, C<->G swaps bits 1
    /// and 2, which complements ambiguity codes correctly for free (R<->Y etc.).
    pub fn complement(self) -> Nuc {
        let m = self.0;
        Nuc(((m & 0b0001) << 3) | ((m & 0b0010) << 1) | ((m & 0b0100) >> 1) | ((m & 0b1000) >> 3))
    }

    /// True when this code denotes exactly one base. Ambiguous positions must
    /// never be treated as a definite match when validating an exact target.
    pub fn is_definite(self) -> bool {
        self.0.count_ones() == 1
    }

    pub fn is_gc(self) -> bool {
        self == Nuc::C || self == Nuc::G
    }

    /// True when the two codes have any base in common, i.e. they *could*
    /// denote the same base. This is compatibility, not equality: `N.could_equal(A)`
    /// is true while `N == A` is false. Exact-target checks use `==`.
    pub fn could_equal(self, other: Nuc) -> bool {
        (self.0 & other.0) != 0
    }

    pub fn bits(self) -> u8 {
        self.0
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Topology {
    Linear,
    Circular,
}

/// `Ord` is derived so that hits and products can be sorted into a stable,
/// reproducible order; `Plus` sorts before `Minus`.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum Strand {
    Plus,
    Minus,
}

impl Strand {
    pub fn flip(self) -> Strand {
        match self {
            Strand::Plus => Strand::Minus,
            Strand::Minus => Strand::Plus,
        }
    }
}

/// A DNA molecule: bases plus the topology that determines whether coordinates
/// wrap. Topology is not cosmetic -- treating a circular plasmid as linear loses
/// the origin-spanning products that inverse PCR depends on, so it is carried
/// in the type rather than passed alongside it.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Dna {
    bases: Vec<Nuc>,
    topology: Topology,
}

/// Why a sequence string could not be parsed. Carries the offending position so
/// the UI can point at it, and deliberately does **not** carry the character or
/// surrounding sequence: error values flow into log and display paths, and
/// private sequence must not leak there (PRD section 11).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum SeqError {
    /// A character that is not an IUPAC code, at this 0-based offset within the
    /// cleaned input.
    InvalidBase { at: usize },
    Empty,
}

impl core::fmt::Display for SeqError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            SeqError::InvalidBase { at } => {
                write!(f, "invalid IUPAC character at position {}", at + 1)
            }
            SeqError::Empty => write!(f, "sequence is empty"),
        }
    }
}

impl Dna {
    pub fn new(bases: Vec<Nuc>, topology: Topology) -> Dna {
        Dna { bases, topology }
    }

    /// Parses a sequence, ignoring ASCII whitespace and digits so that pasted
    /// text and numbered listings work. Every other unexpected character is an
    /// error rather than a silent skip.
    pub fn parse(text: &str, topology: Topology) -> Result<Dna, SeqError> {
        let mut bases = Vec::new();
        for b in text.bytes() {
            if b.is_ascii_whitespace() || b.is_ascii_digit() {
                continue;
            }
            match Nuc::from_ascii(b) {
                Some(n) => bases.push(n),
                None => return Err(SeqError::InvalidBase { at: bases.len() }),
            }
        }
        if bases.is_empty() {
            return Err(SeqError::Empty);
        }
        Ok(Dna { bases, topology })
    }

    pub fn len(&self) -> usize {
        self.bases.len()
    }

    pub fn is_empty(&self) -> bool {
        self.bases.is_empty()
    }

    pub fn topology(&self) -> Topology {
        self.topology
    }

    pub fn is_circular(&self) -> bool {
        self.topology == Topology::Circular
    }

    pub fn bases(&self) -> &[Nuc] {
        &self.bases
    }

    pub fn to_string_upper(&self) -> String {
        self.bases.iter().map(|n| n.to_ascii() as char).collect()
    }

    /// Base at `i`, wrapping for circular molecules and returning `None` past
    /// the end for linear ones.
    pub fn get(&self, i: usize) -> Option<Nuc> {
        if self.bases.is_empty() {
            return None;
        }
        match self.topology {
            Topology::Circular => Some(self.bases[i % self.bases.len()]),
            Topology::Linear => self.bases.get(i).copied(),
        }
    }

    /// `len` bases starting at `start`, wrapping past the origin when circular.
    /// Returns `None` if a linear molecule would be overrun, so callers cannot
    /// accidentally read a truncated primer binding site as a full-length one.
    pub fn slice(&self, start: usize, len: usize) -> Option<Vec<Nuc>> {
        if len == 0 {
            return Some(Vec::new());
        }
        match self.topology {
            Topology::Linear => {
                let end = start.checked_add(len)?;
                if end > self.bases.len() {
                    None
                } else {
                    Some(self.bases[start..end].to_vec())
                }
            }
            Topology::Circular => {
                if self.bases.is_empty() || len > self.bases.len() {
                    return None;
                }
                let n = self.bases.len();
                Some((0..len).map(|k| self.bases[(start + k) % n]).collect())
            }
        }
    }

    pub fn reverse_complement(&self) -> Dna {
        Dna {
            bases: self.bases.iter().rev().map(|n| n.complement()).collect(),
            topology: self.topology,
        }
    }

    pub fn gc_fraction(&self) -> f64 {
        if self.bases.is_empty() {
            return 0.0;
        }
        let gc = self.bases.iter().filter(|n| n.is_gc()).count();
        gc as f64 / self.bases.len() as f64
    }

    pub fn has_ambiguity(&self) -> bool {
        self.bases.iter().any(|n| !n.is_definite())
    }

    /// Rotates a circular molecule so position `offset` becomes the new origin.
    /// Linear molecules are returned unchanged, since rotating one would splice
    /// together ends that are not joined.
    pub fn rotated(&self, offset: usize) -> Dna {
        if self.topology == Topology::Linear || self.bases.is_empty() {
            return self.clone();
        }
        let n = self.bases.len();
        let k = offset % n;
        let mut bases = Vec::with_capacity(n);
        bases.extend_from_slice(&self.bases[k..]);
        bases.extend_from_slice(&self.bases[..k]);
        Dna {
            bases,
            topology: Topology::Circular,
        }
    }

    /// Smallest rotation offset making `self` equal `other`, or `None` if no
    /// rotation does. Only meaningful for circular molecules; for linear ones
    /// this is plain equality at offset 0.
    ///
    /// Gate 3 uses this: a plasmid cloned at a different origin is the same
    /// molecule, so exact-match validation must accept rotation while still
    /// rejecting a single changed base.
    pub fn rotation_offset_to(&self, other: &Dna) -> Option<usize> {
        if self.topology != other.topology || self.len() != other.len() {
            return None;
        }
        if self.topology == Topology::Linear {
            return if self.bases == other.bases {
                Some(0)
            } else {
                None
            };
        }
        let n = self.len();
        if n == 0 {
            return Some(0);
        }
        // Doubling self and searching for other is O(n^2) worst case but needs
        // no allocation beyond the doubled buffer and is exact; plasmids here
        // are at most ~100 kb (T36) which stays well inside the time budget.
        (0..n).find(|&k| (0..n).all(|j| self.bases[(k + j) % n] == other.bases[j]))
    }

    /// True when the molecules denote the same DNA, allowing circular rotation.
    /// Reverse-complement identity is *not* included: whether a flipped insert
    /// counts as the same construct depends on feature orientation and user
    /// intent, so that judgement is made by the caller (PRD section 2).
    pub fn same_molecule(&self, other: &Dna) -> bool {
        self.rotation_offset_to(other).is_some()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dna(s: &str) -> Dna {
        Dna::parse(s, Topology::Linear).unwrap()
    }

    fn circ(s: &str) -> Dna {
        Dna::parse(s, Topology::Circular).unwrap()
    }

    /// T01: reverse complement correctness.
    #[test]
    fn reverse_complement_is_correct() {
        assert_eq!(dna("ATGC").reverse_complement().to_string_upper(), "GCAT");
        assert_eq!(
            dna("AAATTTCCCGGG").reverse_complement().to_string_upper(),
            "CCCGGGAAATTT"
        );
    }

    #[test]
    fn reverse_complement_is_an_involution() {
        for s in ["A", "ATGC", "GGGGCCCCATATAT", "NRYSWKMBDHV"] {
            let d = dna(s);
            assert_eq!(d.reverse_complement().reverse_complement(), d, "{s}");
        }
    }

    /// Ambiguity codes must complement to their correct partners, not to N.
    #[test]
    fn ambiguity_codes_complement_pairwise() {
        let pairs = [
            (b'A', b'T'),
            (b'C', b'G'),
            (b'R', b'Y'),
            (b'S', b'S'),
            (b'W', b'W'),
            (b'K', b'M'),
            (b'B', b'V'),
            (b'D', b'H'),
            (b'N', b'N'),
        ];
        for (a, b) in pairs {
            let na = Nuc::from_ascii(a).unwrap();
            let nb = Nuc::from_ascii(b).unwrap();
            assert_eq!(na.complement(), nb, "complement of {}", a as char);
            assert_eq!(nb.complement(), na, "complement of {}", b as char);
        }
    }

    #[test]
    fn roundtrips_every_iupac_code() {
        for c in b"ACGTRYSWKMBDHVN" {
            let n = Nuc::from_ascii(*c).unwrap();
            assert_eq!(n.to_ascii(), *c, "{}", *c as char);
        }
    }

    #[test]
    fn u_is_read_as_t_and_case_is_ignored() {
        assert_eq!(Nuc::from_ascii(b'u'), Some(Nuc::T));
        assert_eq!(Nuc::from_ascii(b'a'), Some(Nuc::A));
    }

    /// T34: whitespace and digits in pasted sequence are normalised away.
    #[test]
    fn parsing_ignores_whitespace_and_numbering() {
        let d = Dna::parse("  1 ATGC\n 5 GGTT\t", Topology::Linear).unwrap();
        assert_eq!(d.to_string_upper(), "ATGCGGTT");
    }

    /// T35: malformed input is a typed error, and the error does not embed the
    /// sequence, so it is safe to display and log.
    #[test]
    fn invalid_characters_are_rejected_without_echoing_sequence() {
        let err = Dna::parse("ATGCXATG", Topology::Linear).unwrap_err();
        assert_eq!(err, SeqError::InvalidBase { at: 4 });
        let shown = err.to_string();
        assert!(!shown.contains("ATGC"), "error text leaked sequence: {shown}");
        assert_eq!(Dna::parse("", Topology::Linear), Err(SeqError::Empty));
        assert_eq!(Dna::parse("\n  \n", Topology::Linear), Err(SeqError::Empty));
    }

    #[test]
    fn definiteness_distinguishes_exact_bases_from_ambiguity() {
        assert!(Nuc::A.is_definite());
        assert!(!Nuc::N.is_definite());
        assert!(!Nuc::from_ascii(b'R').unwrap().is_definite());
        assert!(!dna("ATGC").has_ambiguity());
        assert!(dna("ATGN").has_ambiguity());
    }

    /// Compatibility must not be mistaken for equality: this is what keeps an
    /// ambiguous base from passing an exact-target check (T33).
    #[test]
    fn compatibility_is_weaker_than_equality() {
        assert!(Nuc::N.could_equal(Nuc::A));
        assert_ne!(Nuc::N, Nuc::A);
        assert!(!Nuc::A.could_equal(Nuc::C));
        let r = Nuc::from_ascii(b'R').unwrap();
        assert!(r.could_equal(Nuc::A) && r.could_equal(Nuc::G));
        assert!(!r.could_equal(Nuc::C) && !r.could_equal(Nuc::T));
    }

    #[test]
    fn linear_slice_refuses_to_run_off_the_end() {
        let d = dna("ATGCATGC");
        assert_eq!(d.slice(0, 4).unwrap().len(), 4);
        assert_eq!(d.slice(4, 4).unwrap().len(), 4);
        assert_eq!(d.slice(5, 4), None);
        assert_eq!(d.slice(8, 1), None);
    }

    #[test]
    fn circular_slice_wraps_the_origin() {
        let d = circ("ATGCATGC");
        let s: String = d
            .slice(6, 4)
            .unwrap()
            .iter()
            .map(|n| n.to_ascii() as char)
            .collect();
        assert_eq!(s, "GCAT");
        // A slice longer than the molecule would read a base twice.
        assert_eq!(d.slice(0, 9), None);
    }

    /// T02: the same plasmid entered at a different origin is the same molecule.
    #[test]
    fn circular_rotation_is_recognised_as_equivalent() {
        // Length 13 and no shorter period, so each rotation is distinct and the
        // recovered offset is unique.
        let a = circ("ATGCCGTAAGGCT");
        for k in 0..a.len() {
            let b = a.rotated(k);
            assert!(a.same_molecule(&b), "rotation {k} not recognised");
            let off = a.rotation_offset_to(&b).expect("offset for rotation {k}");
            assert_eq!(off, k, "recovered offset for rotation {k}");
            // The returned offset is the one that actually reproduces `other`.
            assert_eq!(a.rotated(off), b, "offset {off} does not reconstruct");
        }
    }

    /// Rotation tolerance must not become tolerance for a changed base.
    #[test]
    fn rotation_equivalence_still_rejects_a_single_substitution() {
        let a = circ("ATGCCGTAAGGCT");
        let b = circ("ATGCCGTAAGGCA");
        assert!(!a.same_molecule(&b));
        let c = circ("ATGCCGTAAGGC");
        assert!(!a.same_molecule(&c), "different lengths are different molecules");
    }

    /// T03: confusing linear and circular is an error, never an equivalence.
    #[test]
    fn linear_and_circular_are_never_equivalent() {
        let l = dna("ATGCCGTAAGGCT");
        let c = circ("ATGCCGTAAGGCT");
        assert!(!l.same_molecule(&c));
        assert_eq!(l.rotation_offset_to(&c), None);
        // Rotating a linear molecule would join ends that are not joined.
        assert_eq!(l.rotated(5), l);
    }

    #[test]
    fn gc_fraction_counts_only_definite_g_and_c() {
        assert_eq!(dna("GCGC").gc_fraction(), 1.0);
        assert_eq!(dna("ATAT").gc_fraction(), 0.0);
        assert_eq!(dna("ATGC").gc_fraction(), 0.5);
        // S is C-or-G but is not a definite G/C, so it is not counted.
        assert_eq!(dna("ATSS").gc_fraction(), 0.0);
    }
}
