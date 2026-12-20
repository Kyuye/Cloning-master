//! Sequence annotations.
//!
//! Features matter to validation, not just display: PRD section 8 requires that
//! an origin of replication, resistance marker, promoter, terminator or ORF is
//! not silently destroyed by an edit, so `FeatureKind` marks which annotations
//! are protected by default.

use crate::Strand;

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum FeatureKind {
    Cds,
    Gene,
    Promoter,
    Terminator,
    Origin,
    ResistanceMarker,
    PolyA,
    SignalPeptide,
    Tag,
    Repeat,
    PrimerBind,
    Other,
}

impl FeatureKind {
    /// Features whose loss almost always breaks the construct, so an edit
    /// overlapping one needs explicit user acknowledgement (PRD T25).
    pub fn is_protected_by_default(self) -> bool {
        matches!(
            self,
            FeatureKind::Cds
                | FeatureKind::Origin
                | FeatureKind::ResistanceMarker
                | FeatureKind::Promoter
                | FeatureKind::Terminator
                | FeatureKind::PolyA
        )
    }

    /// Parses a GenBank feature key. Unrecognised keys become `Other` rather
    /// than an error, since an unknown annotation should still be carried
    /// through import and export.
    pub fn from_genbank_key(key: &str) -> FeatureKind {
        match key.to_ascii_uppercase().as_str() {
            "CDS" => FeatureKind::Cds,
            "GENE" => FeatureKind::Gene,
            "PROMOTER" | "REGULATORY" => FeatureKind::Promoter,
            "TERMINATOR" => FeatureKind::Terminator,
            "REP_ORIGIN" | "ORIT" => FeatureKind::Origin,
            "POLYA_SITE" | "POLYA_SIGNAL" => FeatureKind::PolyA,
            "SIG_PEPTIDE" => FeatureKind::SignalPeptide,
            "REPEAT_REGION" => FeatureKind::Repeat,
            "PRIMER_BIND" => FeatureKind::PrimerBind,
            _ => FeatureKind::Other,
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            FeatureKind::Cds => "CDS",
            FeatureKind::Gene => "gene",
            FeatureKind::Promoter => "promoter",
            FeatureKind::Terminator => "terminator",
            FeatureKind::Origin => "rep_origin",
            FeatureKind::ResistanceMarker => "resistance_marker",
            FeatureKind::PolyA => "polyA_signal",
            FeatureKind::SignalPeptide => "sig_peptide",
            FeatureKind::Tag => "tag",
            FeatureKind::Repeat => "repeat_region",
            FeatureKind::PrimerBind => "primer_bind",
            FeatureKind::Other => "misc_feature",
        }
    }
}

/// An annotated interval, 0-based half-open on the plus strand.
///
/// `end` may exceed the molecule length for a circular feature that spans the
/// origin; use `spans_origin` to detect that rather than assuming `start < end`
/// implies a contiguous slice.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Feature {
    pub name: String,
    pub kind: FeatureKind,
    pub start: usize,
    pub end: usize,
    pub strand: Strand,
    /// Set when the user has explicitly allowed this feature to be modified,
    /// overriding `FeatureKind::is_protected_by_default`.
    pub edit_permitted: bool,
}

impl Feature {
    pub fn new(name: impl Into<String>, kind: FeatureKind, start: usize, end: usize) -> Feature {
        Feature {
            name: name.into(),
            kind,
            start,
            end,
            strand: Strand::Plus,
            edit_permitted: false,
        }
    }

    pub fn with_strand(mut self, strand: Strand) -> Feature {
        self.strand = strand;
        self
    }

    pub fn len(&self) -> usize {
        self.end.saturating_sub(self.start)
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn spans_origin(&self, molecule_len: usize) -> bool {
        self.end > molecule_len
    }

    pub fn is_protected(&self) -> bool {
        self.kind.is_protected_by_default() && !self.edit_permitted
    }

    /// Whether this feature overlaps `[start, end)`, accounting for a feature
    /// that wraps the origin of a circular molecule of length `molecule_len`.
    pub fn overlaps(&self, start: usize, end: usize, molecule_len: usize) -> bool {
        if start >= end {
            return false;
        }
        let mine = self.normalised_ranges(molecule_len);
        let theirs = normalise(start, end, molecule_len);
        mine.iter()
            .any(|a| theirs.iter().any(|b| a.0 < b.1 && b.0 < a.1))
    }

    /// This feature as one or two non-wrapping half-open ranges.
    fn normalised_ranges(&self, molecule_len: usize) -> Vec<(usize, usize)> {
        normalise(self.start, self.end, molecule_len)
    }
}

fn normalise(start: usize, end: usize, molecule_len: usize) -> Vec<(usize, usize)> {
    if molecule_len == 0 || end <= molecule_len {
        return vec![(start, end)];
    }
    // Wraps the origin: split into a tail and a head segment.
    vec![(start, molecule_len), (0, end - molecule_len)]
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn critical_annotations_are_protected_but_cosmetic_ones_are_not() {
        assert!(Feature::new("ori", FeatureKind::Origin, 0, 100).is_protected());
        assert!(Feature::new("AmpR", FeatureKind::ResistanceMarker, 0, 100).is_protected());
        assert!(Feature::new("note", FeatureKind::Other, 0, 100).is_protected() == false);
        assert!(!Feature::new("His", FeatureKind::Tag, 0, 100).is_protected());
    }

    /// An explicit user permission is the only thing that unprotects a feature.
    #[test]
    fn explicit_permission_unprotects_a_feature() {
        let mut f = Feature::new("cds", FeatureKind::Cds, 0, 100);
        assert!(f.is_protected());
        f.edit_permitted = true;
        assert!(!f.is_protected());
    }

    #[test]
    fn overlap_detection_on_a_linear_molecule() {
        let f = Feature::new("x", FeatureKind::Cds, 100, 200);
        assert!(f.overlaps(150, 160, 1000));
        assert!(f.overlaps(50, 150, 1000));
        assert!(f.overlaps(199, 250, 1000));
        assert!(!f.overlaps(200, 250, 1000), "half-open end must not overlap");
        assert!(!f.overlaps(50, 100, 1000), "half-open start must not overlap");
        assert!(!f.overlaps(300, 400, 1000));
        assert!(!f.overlaps(150, 150, 1000), "empty range overlaps nothing");
    }

    /// A feature that crosses the origin covers two disjoint stretches, and an
    /// edit touching either one hits the feature.
    #[test]
    fn origin_spanning_feature_overlaps_both_sides() {
        let f = Feature::new("wrap", FeatureKind::Cds, 950, 1050);
        assert!(f.spans_origin(1000));
        assert!(f.overlaps(970, 980, 1000), "tail segment");
        assert!(f.overlaps(10, 20, 1000), "head segment past the origin");
        assert!(!f.overlaps(500, 600, 1000), "middle is outside the feature");
        // The head segment is [0, 50): position 49 is inside it, 50 is not.
        assert!(f.overlaps(49, 50, 1000), "last base of the head segment");
        assert!(!f.overlaps(50, 51, 1000), "first base past the head segment");
        // The tail segment is [950, 1000): 949 is outside, 950 is inside.
        assert!(!f.overlaps(949, 950, 1000), "last base before the tail segment");
        assert!(f.overlaps(950, 951, 1000), "first base of the tail segment");
    }
}
