//! The nine named editing operations, and how each compiles to a plain edit.
//!
//! PRD section 10-B lists what the wizard offers: point mutation, insertion,
//! substitution, deletion, inversion, domain swap, fusion, repeat copy change
//! and add tag. They all end up as a [`cloning::Edit`] — a span and the bases
//! that replace it — but the *named* operation carries intent that an `Edit`
//! has thrown away, and that intent is what makes a refusal possible.
//!
//! Compare two ways of asking for the same thing. "Replace 1200..1219 with
//! these 19 bases" can always be done; it is a splice. "Make this tandem array
//! seven copies instead of nine" can be impossible — the array may be
//! near-exact, so which two copies to drop changes the answer, and the right
//! response is to refuse and say so. Compiling the named operation here is
//! what lets that refusal exist; if the page computed the replacement bases
//! itself, the engine would only ever see a splice it could carry out.
//!
//! Three rules hold throughout.
//!
//! **An expectation is checked, not trusted.** Every operation may carry the
//! bases the researcher believes are there. When it does, the molecule has to
//! agree. This is the guard against a stale coordinate after a round was moved
//! or an edit was inserted earlier in the lineage, and it is cheap insurance
//! against silently editing the wrong place.
//!
//! **Nothing to change is a refusal.** An inversion of a palindrome, a point
//! mutation to the base already present, a copy change to the count already
//! there: each produces the molecule it started from. Returning an empty edit
//! list would let a round claim to have done something, so these are refused
//! by name.
//!
//! **A frame problem is reported, never fixed.** A tag whose length is not a
//! multiple of three, or inserted off a codon boundary, shifts the frame. The
//! operation compiles — the researcher may want exactly that — but the
//! consequence is attached, and `AddTag` refuses outright when it was told the
//! reading frame and the insertion would break it.

use cloning::Edit;
use dna_core::{orf, Dna, Nuc, Strand};
use repeat_analysis::{analyse, Params, TandemRepeat};

/// Where a tag goes relative to the coding sequence.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum TagPlacement {
    /// Straight after the start codon.
    NTerminal,
    /// Straight before the stop codon.
    CTerminal,
    /// At a position the researcher chose.
    Internal,
}

/// A reading frame the operation must respect, as the researcher identified
/// it. 0-based half-open, plus strand.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Frame {
    pub start: usize,
    pub end: usize,
}

impl Frame {
    /// Whether `position` sits on a codon boundary of this frame.
    pub fn on_codon_boundary(&self, position: usize) -> bool {
        position >= self.start && (position - self.start) % 3 == 0
    }

    pub fn contains(&self, position: usize) -> bool {
        position >= self.start && position < self.end
    }
}

/// A piece of another molecule.
#[derive(Clone, PartialEq, Debug)]
pub struct DonorRegion {
    pub source_id: String,
    pub source: Dna,
    /// 0-based half-open on `source`.
    pub start: usize,
    pub end: usize,
    /// `Minus` takes the reverse complement.
    pub orientation: Strand,
}

impl DonorRegion {
    pub fn bases(&self) -> Option<Vec<Nuc>> {
        let slice = self.source.slice(self.start, self.end.checked_sub(self.start)?)?;
        Some(match self.orientation {
            Strand::Plus => slice,
            Strand::Minus => slice.iter().rev().map(|b| b.complement()).collect(),
        })
    }
}

/// One operation from the wizard's menu.
///
/// Coordinates are 0-based half-open against the molecule the round edits, and
/// may wrap the origin on a circular molecule.
#[derive(Clone, PartialEq, Debug)]
pub enum EditOp {
    PointMutation {
        at: usize,
        /// The base the researcher believes is there.
        expect: Option<Nuc>,
        to: Nuc,
    },
    Insertion {
        /// Inserted before this position.
        at: usize,
        bases: Vec<Nuc>,
    },
    Substitution {
        start: usize,
        end: usize,
        expect: Option<Vec<Nuc>>,
        replacement: Vec<Nuc>,
    },
    Deletion {
        start: usize,
        end: usize,
        expect: Option<Vec<Nuc>>,
    },
    /// Replaces a region with its own reverse complement.
    Inversion {
        start: usize,
        end: usize,
    },
    /// Replaces a region with a piece of another molecule.
    DomainSwap {
        start: usize,
        end: usize,
        expect: Option<Vec<Nuc>>,
        donor: DonorRegion,
    },
    /// Joins a partner sequence in at a point, optionally through a linker.
    Fusion {
        at: usize,
        donor: DonorRegion,
        linker: Vec<Nuc>,
        /// When given, the join must keep this frame.
        frame: Option<Frame>,
    },
    /// Changes how many copies a tandem array has.
    RepeatCopyChange {
        /// A position inside the array, which is how the researcher points at
        /// it in the sequence viewer.
        inside: usize,
        target_copies: usize,
    },
    AddTag {
        /// Ignored for `NTerminal` and `CTerminal`, which are derived from the
        /// frame.
        at: usize,
        tag: Vec<Nuc>,
        placement: TagPlacement,
        linker: Vec<Nuc>,
        /// Required for `NTerminal` and `CTerminal`.
        frame: Option<Frame>,
    },
}

/// Why an operation could not be compiled. Each case names what to fix.
#[derive(Clone, PartialEq, Debug)]
pub enum OpRefusal {
    OutOfRange {
        what: &'static str,
        position: usize,
        length: usize,
    },
    EmptyRegion,
    /// The molecule does not hold what the operation said it would.
    ExpectationFailed {
        position: usize,
        expected: String,
        found: String,
    },
    /// The operation would produce the molecule it started from.
    NothingToChange(String),
    /// The donor region could not be read.
    BadDonor(String),
    /// No tandem array covers the position pointed at.
    NoArrayHere(usize),
    /// The array is there, but which copies to change is not decidable.
    AmbiguousArray {
        position: usize,
        detail: String,
    },
    /// A frame was given and the operation would break it.
    FrameBroken(String),
    /// A frame is required for this operation and none was given.
    FrameRequired(&'static str),
}

impl core::fmt::Display for OpRefusal {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            OpRefusal::OutOfRange { what, position, length } => write!(
                f,
                "{what} at {} is outside a {length} bp molecule",
                position + 1
            ),
            OpRefusal::EmptyRegion => {
                write!(f, "the region is empty, so there is nothing to act on")
            }
            OpRefusal::ExpectationFailed { position, expected, found } => write!(
                f,
                "expected {expected} at {} but the molecule has {found} there; the \
                 coordinate may be left over from an earlier version of the plan",
                position + 1
            ),
            OpRefusal::NothingToChange(detail) => {
                write!(f, "nothing to change: {detail}")
            }
            OpRefusal::BadDonor(detail) => write!(f, "the donor region {detail}"),
            OpRefusal::NoArrayHere(position) => write!(
                f,
                "no tandem array covers {}, so there is no copy count to change",
                position + 1
            ),
            OpRefusal::AmbiguousArray { position, detail } => write!(
                f,
                "the array at {} cannot be changed unambiguously: {detail}",
                position + 1
            ),
            OpRefusal::FrameBroken(detail) => write!(f, "this would break the reading frame: {detail}"),
            OpRefusal::FrameRequired(what) => write!(
                f,
                "{what} needs the reading frame, and guessing which ORF was meant \
                 would be guessing where the protein starts"
            ),
        }
    }
}

/// A compiled operation: the edits, and what they do in words.
#[derive(Clone, PartialEq, Debug)]
pub struct Compiled {
    pub edits: Vec<Edit>,
    /// One line a researcher can check against what they asked for.
    pub description: String,
    /// Consequences worth stating. Never a refusal: these are things the
    /// researcher may well intend.
    pub warnings: Vec<String>,
}

fn text(bases: &[Nuc]) -> String {
    bases.iter().map(|b| b.to_ascii() as char).collect()
}

fn revcomp(bases: &[Nuc]) -> Vec<Nuc> {
    bases.iter().rev().map(|b| b.complement()).collect()
}

/// Reads a region, following the origin on a circular molecule.
fn region(dna: &Dna, start: usize, len: usize) -> Option<Vec<Nuc>> {
    dna.slice(start, len)
}

fn check_expect(
    dna: &Dna,
    start: usize,
    expect: &Option<Vec<Nuc>>,
) -> Result<(), OpRefusal> {
    let Some(expected) = expect else { return Ok(()) };
    let Some(found) = region(dna, start, expected.len()) else {
        return Err(OpRefusal::OutOfRange {
            what: "the region",
            position: start,
            length: dna.len(),
        });
    };
    if found != *expected {
        return Err(OpRefusal::ExpectationFailed {
            position: start,
            expected: text(expected),
            found: text(&found),
        });
    }
    Ok(())
}

/// A region that wraps the origin cannot be expressed as one `Edit`, because an
/// `Edit` is a half-open span with `start <= end`. It is split into the two
/// spans it really covers, which `apply_edits` handles as two non-overlapping
/// edits.
fn spans(dna: &Dna, start: usize, len: usize) -> Result<Vec<(usize, usize)>, OpRefusal> {
    let n = dna.len();
    if n == 0 {
        return Err(OpRefusal::EmptyRegion);
    }
    if len > n {
        return Err(OpRefusal::OutOfRange {
            what: "the region",
            position: start,
            length: n,
        });
    }
    let start = start % n;
    if start + len <= n {
        Ok(vec![(start, start + len)])
    } else if dna.is_circular() {
        // Tail to the origin, then the head.
        Ok(vec![(start, n), (0, start + len - n)])
    } else {
        Err(OpRefusal::OutOfRange {
            what: "the region",
            position: start,
            length: n,
        })
    }
}

/// Builds the edits for replacing a possibly-wrapping region.
///
/// The replacement goes on the first span and the second is deleted, so the
/// bases land in one piece rather than being split across the origin.
fn replace(
    dna: &Dna,
    start: usize,
    len: usize,
    replacement: Vec<Nuc>,
) -> Result<Vec<Edit>, OpRefusal> {
    let parts = spans(dna, start, len)?;
    let mut out = Vec::new();
    for (i, (a, b)) in parts.iter().enumerate() {
        out.push(Edit {
            start: *a,
            end: *b,
            replacement: if i == 0 { replacement.clone() } else { Vec::new() },
        });
    }
    Ok(out)
}

/// Compiles one operation against the molecule it will be applied to.
pub fn compile(op: &EditOp, dna: &Dna) -> Result<Compiled, OpRefusal> {
    let n = dna.len();
    match op {
        EditOp::PointMutation { at, expect, to } => {
            if *at >= n {
                return Err(OpRefusal::OutOfRange {
                    what: "the position",
                    position: *at,
                    length: n,
                });
            }
            let found = dna.get(*at).ok_or(OpRefusal::OutOfRange {
                what: "the position",
                position: *at,
                length: n,
            })?;
            check_expect(dna, *at, &expect.map(|b| vec![b]))?;
            if found == *to {
                return Err(OpRefusal::NothingToChange(format!(
                    "{} is already {} at {}",
                    found.to_ascii() as char,
                    to.to_ascii() as char,
                    at + 1
                )));
            }
            Ok(Compiled {
                edits: vec![Edit {
                    start: *at,
                    end: at + 1,
                    replacement: vec![*to],
                }],
                description: format!(
                    "point mutation {}{}{}",
                    found.to_ascii() as char,
                    at + 1,
                    to.to_ascii() as char
                ),
                warnings: Vec::new(),
            })
        }

        EditOp::Insertion { at, bases } => {
            if bases.is_empty() {
                return Err(OpRefusal::NothingToChange(
                    "an insertion of no bases inserts nothing".into(),
                ));
            }
            if *at > n {
                return Err(OpRefusal::OutOfRange {
                    what: "the insertion point",
                    position: *at,
                    length: n,
                });
            }
            let at = if dna.is_circular() { at % n.max(1) } else { *at };
            Ok(Compiled {
                edits: vec![Edit {
                    start: at,
                    end: at,
                    replacement: bases.clone(),
                }],
                description: format!(
                    "insert {} bp before {}: {}",
                    bases.len(),
                    at + 1,
                    short(&text(bases))
                ),
                warnings: frame_note(bases.len(), "insertion"),
            })
        }

        EditOp::Substitution { start, end, expect, replacement } => {
            let len = end.checked_sub(*start).ok_or(OpRefusal::EmptyRegion)?;
            if len == 0 {
                return Err(OpRefusal::EmptyRegion);
            }
            check_expect(dna, *start, expect)?;
            let before = region(dna, *start, len).ok_or(OpRefusal::OutOfRange {
                what: "the region",
                position: *start,
                length: n,
            })?;
            if before == *replacement {
                return Err(OpRefusal::NothingToChange(format!(
                    "{}-{} already holds that sequence",
                    start + 1,
                    end
                )));
            }
            let delta = replacement.len() as i64 - len as i64;
            Ok(Compiled {
                edits: replace(dna, *start, len, replacement.clone())?,
                description: format!(
                    "substitute {}-{} ({} bp) with {} bp: {}",
                    start + 1,
                    end,
                    len,
                    replacement.len(),
                    short(&text(replacement))
                ),
                warnings: frame_note(delta.unsigned_abs() as usize, "substitution")
                    .into_iter()
                    .filter(|_| delta != 0)
                    .collect(),
            })
        }

        EditOp::Deletion { start, end, expect } => {
            let len = end.checked_sub(*start).ok_or(OpRefusal::EmptyRegion)?;
            if len == 0 {
                return Err(OpRefusal::EmptyRegion);
            }
            if len >= n {
                return Err(OpRefusal::NothingToChange(
                    "deleting the whole molecule leaves nothing to clone".into(),
                ));
            }
            check_expect(dna, *start, expect)?;
            Ok(Compiled {
                edits: replace(dna, *start, len, Vec::new())?,
                description: format!("delete {}-{} ({} bp)", start + 1, end, len),
                warnings: frame_note(len, "deletion"),
            })
        }

        EditOp::Inversion { start, end } => {
            let len = end.checked_sub(*start).ok_or(OpRefusal::EmptyRegion)?;
            if len == 0 {
                return Err(OpRefusal::EmptyRegion);
            }
            let before = region(dna, *start, len).ok_or(OpRefusal::OutOfRange {
                what: "the region",
                position: *start,
                length: n,
            })?;
            let after = revcomp(&before);
            if after == before {
                // A region that is its own reverse complement comes back
                // unchanged. Letting it through would record an edit that did
                // nothing.
                return Err(OpRefusal::NothingToChange(format!(
                    "{}-{} is its own reverse complement, so inverting it changes \
                     no base",
                    start + 1,
                    end
                )));
            }
            Ok(Compiled {
                edits: replace(dna, *start, len, after)?,
                description: format!("invert {}-{} ({} bp)", start + 1, end, len),
                warnings: vec![format!(
                    "an inversion keeps the length but reverses the strand of \
                     everything in {}-{}: any feature inside it, and any reading \
                     frame crossing its ends, changes",
                    start + 1,
                    end
                )],
            })
        }

        EditOp::DomainSwap { start, end, expect, donor } => {
            let len = end.checked_sub(*start).ok_or(OpRefusal::EmptyRegion)?;
            if len == 0 {
                return Err(OpRefusal::EmptyRegion);
            }
            check_expect(dna, *start, expect)?;
            let bases = donor.bases().ok_or_else(|| {
                OpRefusal::BadDonor(format!(
                    "{}-{} is outside '{}', which is {} bp",
                    donor.start + 1,
                    donor.end,
                    donor.source_id,
                    donor.source.len()
                ))
            })?;
            if bases.is_empty() {
                return Err(OpRefusal::BadDonor("is empty".into()));
            }
            let before = region(dna, *start, len).ok_or(OpRefusal::OutOfRange {
                what: "the region",
                position: *start,
                length: n,
            })?;
            if before == bases {
                return Err(OpRefusal::NothingToChange(format!(
                    "the donor already matches {}-{} base for base",
                    start + 1,
                    end
                )));
            }
            let delta = bases.len() as i64 - len as i64;
            let mut warnings = Vec::new();
            if delta != 0 {
                warnings.extend(frame_note(delta.unsigned_abs() as usize, "swap"));
            }
            if donor.orientation == Strand::Minus {
                warnings.push(
                    "the donor is taken reverse-complemented, so check the \
                     orientation is the one intended"
                        .into(),
                );
            }
            Ok(Compiled {
                edits: replace(dna, *start, len, bases.clone())?,
                description: format!(
                    "swap {}-{} ({} bp) for {} {}-{} ({} bp{})",
                    start + 1,
                    end,
                    len,
                    donor.source_id,
                    donor.start + 1,
                    donor.end,
                    bases.len(),
                    if donor.orientation == Strand::Minus {
                        ", reverse complemented"
                    } else {
                        ""
                    }
                ),
                warnings,
            })
        }

        EditOp::Fusion { at, donor, linker, frame } => {
            if *at > n {
                return Err(OpRefusal::OutOfRange {
                    what: "the fusion point",
                    position: *at,
                    length: n,
                });
            }
            let bases = donor.bases().ok_or_else(|| {
                OpRefusal::BadDonor(format!(
                    "{}-{} is outside '{}', which is {} bp",
                    donor.start + 1,
                    donor.end,
                    donor.source_id,
                    donor.source.len()
                ))
            })?;
            if bases.is_empty() {
                return Err(OpRefusal::BadDonor("is empty".into()));
            }
            let mut payload = linker.clone();
            payload.extend_from_slice(&bases);

            let mut warnings = Vec::new();
            if let Some(f) = frame {
                // A fusion that is meant to stay in frame has to land on a
                // codon boundary and add a multiple of three. Both are refused
                // rather than warned about, because the researcher said the
                // frame matters by supplying it.
                if !f.on_codon_boundary(*at) {
                    return Err(OpRefusal::FrameBroken(format!(
                        "position {} is {} base(s) into a codon of the frame \
                         starting at {}",
                        at + 1,
                        (at.saturating_sub(f.start)) % 3,
                        f.start + 1
                    )));
                }
                if !orf::is_in_frame(payload.len()) {
                    return Err(OpRefusal::FrameBroken(format!(
                        "{} bp of linker plus partner is not a multiple of three",
                        payload.len()
                    )));
                }
                if dna_has_stop(&payload) {
                    warnings.push(
                        "the fused sequence contains an in-frame stop codon, which \
                         ends the protein there"
                            .into(),
                    );
                }
            } else {
                warnings.extend(frame_note(payload.len(), "fusion"));
            }

            let at = if dna.is_circular() { at % n.max(1) } else { *at };
            Ok(Compiled {
                edits: vec![Edit {
                    start: at,
                    end: at,
                    replacement: payload.clone(),
                }],
                description: format!(
                    "fuse {} {}-{} at {}{} ({} bp added)",
                    donor.source_id,
                    donor.start + 1,
                    donor.end,
                    at + 1,
                    if linker.is_empty() {
                        String::new()
                    } else {
                        format!(" through a {} bp linker", linker.len())
                    },
                    payload.len()
                ),
                warnings,
            })
        }

        EditOp::RepeatCopyChange { inside, target_copies } => {
            compile_copy_change(dna, *inside, *target_copies)
        }

        EditOp::AddTag { at, tag, placement, linker, frame } => {
            if tag.is_empty() {
                return Err(OpRefusal::NothingToChange("the tag is empty".into()));
            }
            let f = match (placement, frame) {
                (TagPlacement::Internal, f) => *f,
                (_, Some(f)) => Some(*f),
                (TagPlacement::NTerminal, None) => {
                    return Err(OpRefusal::FrameRequired("an N-terminal tag"))
                }
                (TagPlacement::CTerminal, None) => {
                    return Err(OpRefusal::FrameRequired("a C-terminal tag"))
                }
            };

            // N- and C-terminal positions are derived from the frame, not
            // taken from the caller: the whole point of naming the placement
            // is that the engine works out where that is.
            let position = match (placement, f) {
                (TagPlacement::NTerminal, Some(f)) => f.start + 3,
                (TagPlacement::CTerminal, Some(f)) => f.end.saturating_sub(3),
                _ => *at,
            };
            if position > n {
                return Err(OpRefusal::OutOfRange {
                    what: "the tag position",
                    position,
                    length: n,
                });
            }

            let mut payload = linker.clone();
            payload.extend_from_slice(tag);

            let mut warnings = Vec::new();
            if let Some(f) = f {
                if !f.on_codon_boundary(position) {
                    return Err(OpRefusal::FrameBroken(format!(
                        "position {} is not on a codon boundary of the frame \
                         starting at {}",
                        position + 1,
                        f.start + 1
                    )));
                }
                if !orf::is_in_frame(payload.len()) {
                    return Err(OpRefusal::FrameBroken(format!(
                        "{} bp of linker plus tag is not a multiple of three, so \
                         everything after it reads in a shifted frame",
                        payload.len()
                    )));
                }
                if dna_has_stop(&payload) {
                    return Err(OpRefusal::FrameBroken(
                        "the tag contains an in-frame stop codon, which would end \
                         the protein at the tag"
                            .into(),
                    ));
                }
                if !f.contains(position) && *placement == TagPlacement::Internal {
                    warnings.push(format!(
                        "position {} is outside the frame {}-{}, so the tag is not \
                         part of that protein",
                        position + 1,
                        f.start + 1,
                        f.end
                    ));
                }
            } else {
                warnings.extend(frame_note(payload.len(), "tag"));
                warnings.push(
                    "no reading frame was given, so whether the tag is in frame was \
                     not checked"
                        .into(),
                );
            }

            Ok(Compiled {
                edits: vec![Edit {
                    start: position,
                    end: position,
                    replacement: payload.clone(),
                }],
                description: format!(
                    "add a {} bp {} tag at {}{}",
                    tag.len(),
                    match placement {
                        TagPlacement::NTerminal => "N-terminal",
                        TagPlacement::CTerminal => "C-terminal",
                        TagPlacement::Internal => "internal",
                    },
                    position + 1,
                    if linker.is_empty() {
                        String::new()
                    } else {
                        format!(" through a {} bp linker", linker.len())
                    }
                ),
                warnings,
            })
        }
    }
}

/// Changing a tandem array's copy count.
///
/// This is the operation that most needs the engine rather than the page. The
/// array has to be found, its period established, and the copies counted
/// before an edit can be written — and if the copies are not identical, there
/// is no single right answer about which ones to drop.
fn compile_copy_change(
    dna: &Dna,
    inside: usize,
    target_copies: usize,
) -> Result<Compiled, OpRefusal> {
    let n = dna.len();
    if inside >= n {
        return Err(OpRefusal::OutOfRange {
            what: "the position",
            position: inside,
            length: n,
        });
    }
    let report = analyse(dna, &Params::default());
    // The smallest array covering the position: the fundamental motif is the
    // unit a researcher counts.
    let array: Option<&TandemRepeat> = report
        .tandems
        .iter()
        .filter(|t| t.region.overlaps(n, inside, 1))
        .min_by_key(|t| t.motif_len);
    let Some(array) = array else {
        return Err(OpRefusal::NoArrayHere(inside));
    };

    if !array.exact {
        return Err(OpRefusal::AmbiguousArray {
            position: inside,
            detail: format!(
                "its {} copies are not identical ({} position(s) differ), so which \
                 copies to add or remove changes the result. Give the edit as an \
                 explicit substitution instead.",
                array.whole_copies(),
                array.variant_positions.len()
            ),
        });
    }

    let current = array.whole_copies();
    let period = array.motif_len;
    if period == 0 {
        return Err(OpRefusal::NoArrayHere(inside));
    }
    if current < 2 {
        return Err(OpRefusal::NoArrayHere(inside));
    }
    if target_copies == current {
        return Err(OpRefusal::NothingToChange(format!(
            "the array at {} already has {current} copies",
            array.region.start + 1
        )));
    }
    if target_copies == 0 {
        // Removing every copy is a deletion, and should be asked for as one:
        // it also deletes the array this operation is named after.
        return Err(OpRefusal::AmbiguousArray {
            position: inside,
            detail: "removing every copy is a deletion of the whole array; ask for \
                     it as a deletion so the span is explicit"
                .into(),
        });
    }

    let motif = region(dna, array.region.start, period).ok_or(OpRefusal::OutOfRange {
        what: "the array",
        position: array.region.start,
        length: n,
    })?;

    // The reported array is the *maximal* periodic stretch, so its length is
    // not necessarily a whole number of copies: a 9-copy 19 bp array comes
    // back as 173 bp when the two bases after it happen to continue the
    // period. That partial tail is real periodicity and is left alone; the
    // copy count is the whole copies, which is what a researcher counts.
    //
    // Both edits are made at the array's start, which works because periodic
    // sequence is rotation-invariant: removing one period's worth of bases
    // from anywhere inside the array, or inserting one copy anywhere inside
    // it, gives the same molecule either way. Doing both at one end keeps the
    // arithmetic checkable.
    let partial = array.region.len - current * period;
    let description = format!(
        "change the {period} bp array at {} from {current} to {target_copies} copies",
        array.region.start + 1
    );
    let mut warnings = vec![format!(
        "the array becomes {} bp instead of {} bp; a gel cannot tell {} copies from \
         {} without a size marker that resolves {} bp",
        target_copies * period + partial,
        array.region.len,
        target_copies,
        current,
        period
    )];
    if partial > 0 {
        warnings.push(format!(
            "the {partial} bp after the last whole copy also continues the period \
             and is left unchanged"
        ));
    }

    if target_copies > current {
        let added = target_copies - current;
        let mut payload = Vec::with_capacity(added * period);
        for _ in 0..added {
            payload.extend_from_slice(&motif);
        }
        let at = array.region.start;
        Ok(Compiled {
            edits: vec![Edit {
                start: at,
                end: at,
                replacement: payload,
            }],
            description,
            warnings,
        })
    } else {
        let removed = current - target_copies;
        Ok(Compiled {
            edits: replace(dna, array.region.start, removed * period, Vec::new())?,
            description,
            warnings,
        })
    }
}

fn dna_has_stop(bases: &[Nuc]) -> bool {
    orf::has_premature_stop(bases)
}

/// Notes a length change that shifts the reading frame. A warning, not a
/// refusal: a frameshift may be exactly what was wanted, and whether it
/// matters depends on an ORF the operation was not told about.
fn frame_note(delta: usize, what: &str) -> Vec<String> {
    if delta == 0 || delta % 3 == 0 {
        Vec::new()
    } else {
        vec![format!(
            "the {what} changes the length by {delta} bp, which is not a multiple of \
             three: any reading frame it falls inside shifts from here on"
        )]
    }
}

fn short(sequence: &str) -> String {
    if sequence.len() <= 42 {
        sequence.to_string()
    } else {
        format!(
            "{}...{} ({} bp)",
            &sequence[..20],
            &sequence[sequence.len() - 18..],
            sequence.len()
        )
    }
}

/// A one-line name for the operation, for a round summary.
pub fn op_kind(op: &EditOp) -> &'static str {
    match op {
        EditOp::PointMutation { .. } => "POINT_MUTATION",
        EditOp::Insertion { .. } => "INSERTION",
        EditOp::Substitution { .. } => "SUBSTITUTION",
        EditOp::Deletion { .. } => "DELETION",
        EditOp::Inversion { .. } => "INVERSION",
        EditOp::DomainSwap { .. } => "DOMAIN_SWAP",
        EditOp::Fusion { .. } => "FUSION",
        EditOp::RepeatCopyChange { .. } => "REPEAT_COPY_CHANGE",
        EditOp::AddTag { .. } => "ADD_TAG",
    }
}

/// Every operation the wizard offers, so the UI need not hard-code the list.
pub const OP_KINDS: [&str; 9] = [
    "POINT_MUTATION",
    "INSERTION",
    "SUBSTITUTION",
    "DELETION",
    "INVERSION",
    "DOMAIN_SWAP",
    "FUSION",
    "REPEAT_COPY_CHANGE",
    "ADD_TAG",
];

#[cfg(test)]
mod tests {
    use super::*;
    use cloning::apply_edits;
    use dna_core::Topology;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            let mut x = self.0;
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            self.0 = x;
            x
        }
        fn dna(&mut self, n: usize) -> String {
            (0..n)
                .map(|_| "ACGT".as_bytes()[(self.next() % 4) as usize] as char)
                .collect()
        }
    }

    fn plasmid(seed: u64, n: usize) -> Dna {
        Dna::parse(&Rng(seed).dna(n), Topology::Circular).unwrap()
    }

    fn linear(text: &str) -> Dna {
        Dna::parse(text, Topology::Linear).unwrap()
    }

    fn bases(text: &str) -> Vec<Nuc> {
        linear(text).bases().to_vec()
    }

    fn different(dna: &Dna, at: usize) -> Nuc {
        if dna.get(at) == Some(Nuc::A) {
            Nuc::C
        } else {
            Nuc::A
        }
    }

    /// Compiles and applies, which is the only way to check an operation did
    /// what it said: a description is not evidence.
    fn apply(op: &EditOp, dna: &Dna) -> Result<(Dna, Compiled), OpRefusal> {
        let compiled = compile(op, dna)?;
        let product = apply_edits(dna, &compiled.edits).expect("the edits should apply");
        Ok((product, compiled))
    }

    // ------------------------------------------------- point mutation ----

    #[test]
    fn a_point_mutation_changes_one_base_and_nothing_else() {
        let dna = plasmid(0x01, 1200);
        let to = different(&dna, 600);
        let (product, c) = apply(
            &EditOp::PointMutation { at: 600, expect: None, to },
            &dna,
        )
        .unwrap();
        assert_eq!(product.len(), 1200);
        assert_eq!(product.get(600), Some(to));
        let differing = product
            .bases()
            .iter()
            .zip(dna.bases().iter())
            .filter(|(a, b)| a != b)
            .count();
        assert_eq!(differing, 1, "exactly one base changed");
        assert!(c.description.contains("point mutation"));
    }

    /// Mutating a base to what it already is produces the molecule it started
    /// from, so the round would claim work it did not do.
    #[test]
    fn a_point_mutation_to_the_same_base_is_refused() {
        let dna = plasmid(0x02, 600);
        let here = dna.get(300).unwrap();
        let err = compile(
            &EditOp::PointMutation { at: 300, expect: None, to: here },
            &dna,
        )
        .unwrap_err();
        assert!(matches!(err, OpRefusal::NothingToChange(_)), "{err:?}");
        assert!(err.to_string().contains("already"));
    }

    #[test]
    fn a_wrong_expectation_is_refused_with_both_sequences() {
        let dna = plasmid(0x03, 600);
        let here = dna.get(300).unwrap();
        let wrong = if here == Nuc::A { Nuc::C } else { Nuc::A };
        let err = compile(
            &EditOp::PointMutation {
                at: 300,
                expect: Some(wrong),
                to: different(&dna, 300),
            },
            &dna,
        )
        .unwrap_err();
        match err {
            OpRefusal::ExpectationFailed { position, expected, found } => {
                assert_eq!(position, 300);
                assert_eq!(expected, (wrong.to_ascii() as char).to_string());
                assert_eq!(found, (here.to_ascii() as char).to_string());
            }
            other => panic!("expected an expectation failure, got {other:?}"),
        }
    }

    // ------------------------------------------------------- insertion ----

    #[test]
    fn an_insertion_adds_bases_without_removing_any() {
        let dna = plasmid(0x11, 1000);
        let payload = bases("ACGTACGTAC");
        let (product, c) = apply(
            &EditOp::Insertion { at: 500, bases: payload.clone() },
            &dna,
        )
        .unwrap();
        assert_eq!(product.len(), 1010);
        assert_eq!(product.slice(500, 10).unwrap(), payload);
        assert_eq!(product.slice(0, 500).unwrap(), dna.slice(0, 500).unwrap());
        assert_eq!(product.slice(510, 490).unwrap(), dna.slice(500, 490).unwrap());
        // 10 bp is not a multiple of three, so the frame note is attached.
        assert!(
            c.warnings.iter().any(|w| w.contains("not a multiple of")),
            "{:?}",
            c.warnings
        );
    }

    #[test]
    fn an_insertion_of_nothing_is_refused() {
        let dna = plasmid(0x12, 600);
        let err = compile(&EditOp::Insertion { at: 100, bases: Vec::new() }, &dna).unwrap_err();
        assert!(matches!(err, OpRefusal::NothingToChange(_)), "{err:?}");
    }

    #[test]
    fn an_in_frame_insertion_carries_no_frame_warning() {
        let dna = plasmid(0x13, 600);
        let (_, c) = apply(
            &EditOp::Insertion { at: 300, bases: bases("ACGTACGTACGT") },
            &dna,
        )
        .unwrap();
        assert!(
            !c.warnings.iter().any(|w| w.contains("multiple of three")),
            "12 bp is in frame: {:?}",
            c.warnings
        );
    }

    // ---------------------------------------------- substitution, deletion ----

    #[test]
    fn a_substitution_of_a_different_length_reports_the_frame_shift() {
        let dna = plasmid(0x21, 1200);
        // 20 bp replaced by 6 is a net -14, which is not a multiple of three.
        // A net change of -15 would be in frame and correctly carry no
        // warning, so the fixture has to actually shift the frame.
        let (product, c) = apply(
            &EditOp::Substitution {
                start: 600,
                end: 620,
                expect: None,
                replacement: bases("TTTTTT"),
            },
            &dna,
        )
        .unwrap();
        assert_eq!(product.len(), 1200 - 20 + 6);
        assert_eq!(product.slice(600, 6).unwrap(), bases("TTTTTT"));
        assert!(c.warnings.iter().any(|w| w.contains("14 bp")), "{:?}", c.warnings);

        // And a net change that is a multiple of three carries none.
        let (_, c) = apply(
            &EditOp::Substitution {
                start: 600,
                end: 620,
                expect: None,
                replacement: bases("TTTTT"),
            },
            &dna,
        )
        .unwrap();
        assert!(
            !c.warnings.iter().any(|w| w.contains("multiple of three")),
            "a net -15 is in frame: {:?}",
            c.warnings
        );
    }

    #[test]
    fn substituting_the_same_sequence_is_refused() {
        let dna = plasmid(0x22, 600);
        let here = dna.slice(200, 10).unwrap();
        let err = compile(
            &EditOp::Substitution {
                start: 200,
                end: 210,
                expect: None,
                replacement: here,
            },
            &dna,
        )
        .unwrap_err();
        assert!(err.to_string().contains("already holds that sequence"), "{err}");
    }

    #[test]
    fn a_deletion_removes_the_span_and_an_empty_one_is_refused() {
        let dna = plasmid(0x23, 1200);
        let (product, c) = apply(
            &EditOp::Deletion { start: 300, end: 330, expect: None },
            &dna,
        )
        .unwrap();
        assert_eq!(product.len(), 1170);
        assert_eq!(product.slice(300, 10).unwrap(), dna.slice(330, 10).unwrap());
        // 30 bp is in frame, so no shift warning.
        assert!(!c.warnings.iter().any(|w| w.contains("multiple of three")));

        assert_eq!(
            compile(&EditOp::Deletion { start: 100, end: 100, expect: None }, &dna),
            Err(OpRefusal::EmptyRegion)
        );
    }

    #[test]
    fn deleting_the_whole_molecule_is_refused() {
        let dna = plasmid(0x24, 600);
        let err = compile(
            &EditOp::Deletion { start: 0, end: 600, expect: None },
            &dna,
        )
        .unwrap_err();
        assert!(err.to_string().contains("nothing to clone"), "{err}");
    }

    // ------------------------------------------------------- inversion ----

    #[test]
    fn an_inversion_replaces_a_region_with_its_reverse_complement() {
        let dna = plasmid(0x31, 1200);
        let before = dna.slice(400, 60).unwrap();
        let (product, c) = apply(&EditOp::Inversion { start: 400, end: 460 }, &dna).unwrap();
        assert_eq!(product.len(), 1200, "an inversion keeps the length");
        let after = product.slice(400, 60).unwrap();
        let expected: Vec<Nuc> = before.iter().rev().map(|b| b.complement()).collect();
        assert_eq!(after, expected);
        // Inverting twice returns the original.
        let (twice, _) = apply(&EditOp::Inversion { start: 400, end: 460 }, &product).unwrap();
        assert_eq!(twice.to_string_upper(), dna.to_string_upper());
        assert!(c.warnings.iter().any(|w| w.contains("reverses the strand")));
    }

    /// A palindrome is its own reverse complement, so inverting it changes
    /// nothing. Letting it through would record an edit that did nothing.
    #[test]
    fn inverting_a_palindrome_is_refused() {
        // GAATTC is its own reverse complement.
        let dna = Dna::parse(
            &format!("{}GAATTC{}", Rng(0x32).dna(300), Rng(0x33).dna(300)),
            Topology::Circular,
        )
        .unwrap();
        let err = compile(&EditOp::Inversion { start: 300, end: 306 }, &dna).unwrap_err();
        assert!(
            err.to_string().contains("its own reverse complement"),
            "{err}"
        );
    }

    // ------------------------------------------------------ domain swap ----

    #[test]
    fn a_domain_swap_takes_the_donor_region_in_the_chosen_orientation() {
        let dna = plasmid(0x41, 1200);
        let donor_dna = plasmid(0x42, 800);
        let donor = DonorRegion {
            source_id: "pDonor".into(),
            source: donor_dna.clone(),
            start: 100,
            end: 220,
            orientation: Strand::Plus,
        };
        let (product, c) = apply(
            &EditOp::DomainSwap {
                start: 500,
                end: 560,
                expect: None,
                donor: donor.clone(),
            },
            &dna,
        )
        .unwrap();
        assert_eq!(product.len(), 1200 - 60 + 120);
        assert_eq!(product.slice(500, 120).unwrap(), donor_dna.slice(100, 120).unwrap());
        assert!(c.description.contains("pDonor"));

        // Flipped, the region goes in reverse-complemented and says so.
        let flipped = DonorRegion { orientation: Strand::Minus, ..donor };
        let (product, c) = apply(
            &EditOp::DomainSwap {
                start: 500,
                end: 560,
                expect: None,
                donor: flipped,
            },
            &dna,
        )
        .unwrap();
        let expected: Vec<Nuc> = donor_dna
            .slice(100, 120)
            .unwrap()
            .iter()
            .rev()
            .map(|b| b.complement())
            .collect();
        assert_eq!(product.slice(500, 120).unwrap(), expected);
        assert!(c.warnings.iter().any(|w| w.contains("reverse-complemented")));
        assert!(c.description.contains("reverse complemented"));
    }

    #[test]
    fn a_donor_region_outside_its_molecule_is_refused_by_name() {
        let dna = plasmid(0x43, 600);
        let err = compile(
            &EditOp::DomainSwap {
                start: 100,
                end: 160,
                expect: None,
                donor: DonorRegion {
                    source_id: "pTiny".into(),
                    source: plasmid(0x44, 200),
                    start: 150,
                    end: 400,
                    orientation: Strand::Plus,
                },
            },
            &dna,
        )
        .unwrap_err();
        let text = err.to_string();
        assert!(text.contains("pTiny"), "{text}");
        assert!(text.contains("200 bp"), "{text}");
    }

    // ----------------------------------------------------------- fusion ----

    /// A fusion told to keep the frame must land on a codon boundary and add a
    /// multiple of three. Both are refusals, because supplying the frame is
    /// how the researcher said it matters.
    #[test]
    fn an_in_frame_fusion_is_enforced_when_a_frame_is_given() {
        let dna = plasmid(0x51, 1200);
        let partner = DonorRegion {
            source_id: "partner".into(),
            source: linear("ATGGCAGCAGCAGCAGCAGCA"), // 21 bp, no stop
            start: 3,
            end: 21,
            orientation: Strand::Plus,
        };
        let frame = Frame { start: 300, end: 900 };

        // 300 + 3k is a boundary; 18 bp of partner is in frame.
        let (product, _) = apply(
            &EditOp::Fusion {
                at: 600,
                donor: partner.clone(),
                linker: Vec::new(),
                frame: Some(frame),
            },
            &dna,
        )
        .unwrap();
        assert_eq!(product.len(), 1218);

        // One base off the boundary.
        let err = compile(
            &EditOp::Fusion {
                at: 601,
                donor: partner.clone(),
                linker: Vec::new(),
                frame: Some(frame),
            },
            &dna,
        )
        .unwrap_err();
        assert!(err.to_string().contains("into a codon"), "{err}");

        // A linker that breaks the multiple of three.
        let err = compile(
            &EditOp::Fusion {
                at: 600,
                donor: partner.clone(),
                linker: bases("AC"),
                frame: Some(frame),
            },
            &dna,
        )
        .unwrap_err();
        assert!(err.to_string().contains("multiple of three"), "{err}");

        // Without a frame it is a warning, not a refusal: the researcher may
        // want a shift.
        let (_, c) = apply(
            &EditOp::Fusion {
                at: 601,
                donor: partner,
                linker: bases("AC"),
                frame: None,
            },
            &dna,
        )
        .unwrap();
        assert!(c.warnings.iter().any(|w| w.contains("multiple of")), "{:?}", c.warnings);
    }

    #[test]
    fn a_stop_codon_in_a_fused_partner_is_reported() {
        let dna = plasmid(0x52, 1200);
        let partner = DonorRegion {
            source_id: "partner".into(),
            source: linear("GCATAAGCAGCA"), // TAA in frame from 3
            start: 3,
            end: 12,
            orientation: Strand::Plus,
        };
        let (_, c) = apply(
            &EditOp::Fusion {
                at: 600,
                donor: partner,
                linker: Vec::new(),
                frame: Some(Frame { start: 300, end: 900 }),
            },
            &dna,
        )
        .unwrap();
        assert!(
            c.warnings.iter().any(|w| w.contains("stop codon")),
            "{:?}",
            c.warnings
        );
    }

    // --------------------------------------------------------- add tag ----

    /// The placement is the point: N- and C-terminal positions are worked out
    /// from the frame rather than taken from the caller.
    #[test]
    fn terminal_tag_positions_are_derived_from_the_frame() {
        let dna = plasmid(0x61, 1200);
        let frame = Frame { start: 300, end: 900 };
        let tag = bases("CATCATCATCATCATCAT"); // 6x His, 18 bp, no stop

        let (_, c) = apply(
            &EditOp::AddTag {
                at: 0, // ignored
                tag: tag.clone(),
                placement: TagPlacement::NTerminal,
                linker: Vec::new(),
                frame: Some(frame),
            },
            &dna,
        )
        .unwrap();
        // Straight after the start codon: 300 + 3, shown 1-based.
        assert!(c.description.contains("at 304"), "{}", c.description);
        assert!(c.description.contains("N-terminal"));

        let (_, c) = apply(
            &EditOp::AddTag {
                at: 0,
                tag: tag.clone(),
                placement: TagPlacement::CTerminal,
                linker: Vec::new(),
                frame: Some(frame),
            },
            &dna,
        )
        .unwrap();
        // Straight before the stop codon: 900 - 3, shown 1-based.
        assert!(c.description.contains("at 898"), "{}", c.description);
    }

    #[test]
    fn a_terminal_tag_without_a_frame_is_refused() {
        let dna = plasmid(0x62, 600);
        for placement in [TagPlacement::NTerminal, TagPlacement::CTerminal] {
            let err = compile(
                &EditOp::AddTag {
                    at: 100,
                    tag: bases("CATCATCATCATCATCAT"),
                    placement,
                    linker: Vec::new(),
                    frame: None,
                },
                &dna,
            )
            .unwrap_err();
            assert!(matches!(err, OpRefusal::FrameRequired(_)), "{err:?}");
            assert!(err.to_string().contains("where the protein starts"), "{err}");
        }
    }

    /// A tag that would shift the frame is refused when the frame was given,
    /// because a tag is not something anyone wants out of frame.
    #[test]
    fn an_out_of_frame_tag_is_refused_when_the_frame_is_known() {
        let dna = plasmid(0x63, 1200);
        let frame = Frame { start: 300, end: 900 };

        let err = compile(
            &EditOp::AddTag {
                at: 600,
                tag: bases("CATCATCATCATCATCATCA"), // 20 bp
                placement: TagPlacement::Internal,
                linker: Vec::new(),
                frame: Some(frame),
            },
            &dna,
        )
        .unwrap_err();
        assert!(err.to_string().contains("shifted frame"), "{err}");

        // A stop inside the tag ends the protein at the tag, which is never
        // what a tag is for.
        let err = compile(
            &EditOp::AddTag {
                at: 600,
                tag: bases("CATTAACAT"),
                placement: TagPlacement::Internal,
                linker: Vec::new(),
                frame: Some(frame),
            },
            &dna,
        )
        .unwrap_err();
        assert!(err.to_string().contains("stop codon"), "{err}");

        // Off a codon boundary.
        let err = compile(
            &EditOp::AddTag {
                at: 601,
                tag: bases("CATCATCAT"),
                placement: TagPlacement::Internal,
                linker: Vec::new(),
                frame: Some(frame),
            },
            &dna,
        )
        .unwrap_err();
        assert!(err.to_string().contains("codon boundary"), "{err}");
    }

    /// Without a frame the tag still goes in, and the response says the frame
    /// was not checked rather than implying it was fine.
    #[test]
    fn an_internal_tag_without_a_frame_says_the_frame_was_not_checked() {
        let dna = plasmid(0x64, 600);
        let (product, c) = apply(
            &EditOp::AddTag {
                at: 200,
                tag: bases("CATCATCATCATCATCAT"),
                placement: TagPlacement::Internal,
                linker: Vec::new(),
                frame: None,
            },
            &dna,
        )
        .unwrap();
        assert_eq!(product.len(), 618);
        assert!(
            c.warnings.iter().any(|w| w.contains("was not checked")),
            "{:?}",
            c.warnings
        );
    }

    #[test]
    fn a_tag_with_a_linker_counts_both_towards_the_frame() {
        let dna = plasmid(0x65, 1200);
        let frame = Frame { start: 300, end: 900 };
        // 2 bp linker + 18 bp tag = 20 bp, out of frame.
        assert!(compile(
            &EditOp::AddTag {
                at: 600,
                tag: bases("CATCATCATCATCATCAT"),
                placement: TagPlacement::Internal,
                linker: bases("AC"),
                frame: Some(frame),
            },
            &dna,
        )
        .is_err());
        // 3 bp linker + 18 bp tag = 21 bp, in frame.
        let (_, c) = apply(
            &EditOp::AddTag {
                at: 600,
                tag: bases("CATCATCATCATCATCAT"),
                placement: TagPlacement::Internal,
                linker: bases("GGA"),
                frame: Some(frame),
            },
            &dna,
        )
        .unwrap();
        assert!(c.description.contains("3 bp linker"), "{}", c.description);
    }

    // ----------------------------------------------- repeat copy change ----

    fn array_plasmid(seed: u64, motif: &str, copies: usize) -> Dna {
        Dna::parse(
            &format!(
                "{}{}{}",
                Rng(seed).dna(400),
                motif.repeat(copies),
                Rng(seed ^ 0xff).dna(400)
            ),
            Topology::Circular,
        )
        .unwrap()
    }

    /// The operation the page could not do for itself: find the array, count
    /// its copies, and write the edit that changes the count.
    #[test]
    fn a_repeat_copy_change_adds_and_removes_whole_copies() {
        let motif = "TCCCTATCAGTGATAGAGA"; // 19 bp
        let dna = array_plasmid(0x71, motif, 9);

        // Down to seven.
        let (product, c) = apply(
            &EditOp::RepeatCopyChange { inside: 440, target_copies: 7 },
            &dna,
        )
        .unwrap();
        assert_eq!(product.len(), dna.len() - 2 * motif.len());
        assert!(c.description.contains("from 9 to 7 copies"), "{}", c.description);
        // The array that remains is exactly seven copies.
        let seven = product.slice(400, 7 * motif.len()).unwrap();
        let text: String = seven.iter().map(|b| b.to_ascii() as char).collect();
        assert_eq!(text, motif.repeat(7));

        // Up to twelve.
        let (product, c) = apply(
            &EditOp::RepeatCopyChange { inside: 440, target_copies: 12 },
            &dna,
        )
        .unwrap();
        assert_eq!(product.len(), dna.len() + 3 * motif.len());
        let twelve = product.slice(400, 12 * motif.len()).unwrap();
        let text: String = twelve.iter().map(|b| b.to_ascii() as char).collect();
        assert_eq!(text, motif.repeat(12));
        assert!(c.warnings.iter().any(|w| w.contains("gel cannot tell")), "{:?}", c.warnings);
    }

    #[test]
    fn a_copy_change_to_the_count_already_there_is_refused() {
        let motif = "TCCCTATCAGTGATAGAGA";
        let dna = array_plasmid(0x72, motif, 9);
        let err = compile(
            &EditOp::RepeatCopyChange { inside: 440, target_copies: 9 },
            &dna,
        )
        .unwrap_err();
        assert!(err.to_string().contains("already has 9 copies"), "{err}");
    }

    /// A near-exact array has no single right answer about which copies to
    /// drop, so it is refused with the alternative named.
    #[test]
    fn a_near_exact_array_is_refused_as_ambiguous() {
        let motif = "TCCCTATCAGTGATAGAGA";
        let mut array = motif.repeat(9);
        // Change one base in the fifth copy.
        let spoil = 4 * motif.len() + 7;
        array.replace_range(spoil..spoil + 1, "G");
        let dna = Dna::parse(
            &format!("{}{}{}", Rng(0x73).dna(400), array, Rng(0x74).dna(400)),
            Topology::Circular,
        )
        .unwrap();

        let err = compile(
            &EditOp::RepeatCopyChange { inside: 440, target_copies: 7 },
            &dna,
        )
        .unwrap_err();
        match &err {
            OpRefusal::AmbiguousArray { detail, .. } => {
                assert!(detail.contains("not identical"), "{detail}");
                assert!(
                    detail.contains("explicit substitution"),
                    "the refusal must name the way round it: {detail}"
                );
            }
            other => panic!("expected ambiguity, got {other:?}"),
        }
    }

    #[test]
    fn a_copy_change_where_there_is_no_array_is_refused() {
        let dna = plasmid(0x75, 1200);
        let err = compile(
            &EditOp::RepeatCopyChange { inside: 600, target_copies: 3 },
            &dna,
        )
        .unwrap_err();
        assert!(matches!(err, OpRefusal::NoArrayHere(_)), "{err:?}");
        assert!(err.to_string().contains("no copy count to change"));
    }

    #[test]
    fn removing_every_copy_is_asked_for_as_a_deletion() {
        let motif = "TCCCTATCAGTGATAGAGA";
        let dna = array_plasmid(0x76, motif, 9);
        let err = compile(
            &EditOp::RepeatCopyChange { inside: 440, target_copies: 0 },
            &dna,
        )
        .unwrap_err();
        assert!(err.to_string().contains("ask for it as a deletion"), "{err}");
    }

    // ------------------------------------------------- circular origin ----

    /// A region crossing the origin cannot be one half-open span, so it is
    /// split into the two it really covers. PRD 10-B step 2 requires the
    /// wizard to handle origin crossing rather than refuse it.
    #[test]
    fn a_region_crossing_the_origin_is_edited_as_two_spans() {
        let dna = plasmid(0x81, 1000);
        // 20 bases starting at 990 cover 990..1000 and 0..10.
        let parts = spans(&dna, 990, 20).unwrap();
        assert_eq!(parts, vec![(990, 1000), (0, 10)]);

        // An end past the length is a wrap on a circle, which is how
        // `Dna::slice` and GenBank's join(990..1000,1..10) both read it.
        let (product, c) = apply(
            &EditOp::Deletion { start: 990, end: 1010, expect: None },
            &dna,
        )
        .unwrap();
        assert_eq!(product.len(), 980, "{}", c.description);
        // What is left is the middle, unchanged.
        assert_eq!(product.slice(0, 980).unwrap(), dna.slice(10, 980).unwrap());

        // A substitution of the same wrapping region puts the replacement in
        // one piece rather than splitting it across the origin.
        let edits = replace(&dna, 990, 20, bases("TTTTT")).unwrap();
        assert_eq!(edits.len(), 2, "two spans: {edits:?}");
        let product = apply_edits(&dna, &edits).unwrap();
        assert_eq!(product.len(), 1000 - 20 + 5);
        let text = product.to_string_upper();
        assert!(text.contains("TTTTT"), "the replacement stays in one piece");
    }

    #[test]
    fn a_wrapping_region_on_a_linear_molecule_is_out_of_range() {
        let dna = linear(&Rng(0x82).dna(500));
        assert!(matches!(
            spans(&dna, 490, 20),
            Err(OpRefusal::OutOfRange { .. })
        ));
    }

    // ------------------------------------------------------- the menu ----

    /// The wizard's menu is the PRD's list, and `op_kind` must name every
    /// variant: a new operation without an entry would show up as nothing.
    #[test]
    fn every_operation_has_a_kind_and_the_menu_lists_them_all() {
        let dna = plasmid(0x91, 600);
        let donor = DonorRegion {
            source_id: "d".into(),
            source: plasmid(0x92, 400),
            start: 10,
            end: 40,
            orientation: Strand::Plus,
        };
        let all = vec![
            EditOp::PointMutation { at: 1, expect: None, to: Nuc::A },
            EditOp::Insertion { at: 1, bases: bases("A") },
            EditOp::Substitution { start: 1, end: 2, expect: None, replacement: bases("A") },
            EditOp::Deletion { start: 1, end: 2, expect: None },
            EditOp::Inversion { start: 1, end: 2 },
            EditOp::DomainSwap { start: 1, end: 2, expect: None, donor: donor.clone() },
            EditOp::Fusion { at: 1, donor, linker: Vec::new(), frame: None },
            EditOp::RepeatCopyChange { inside: 1, target_copies: 2 },
            EditOp::AddTag {
                at: 1,
                tag: bases("CAT"),
                placement: TagPlacement::Internal,
                linker: Vec::new(),
                frame: None,
            },
        ];
        assert_eq!(all.len(), OP_KINDS.len());
        let kinds: Vec<&str> = all.iter().map(op_kind).collect();
        assert_eq!(kinds, OP_KINDS.to_vec());
        // And every one is at least reachable on a real molecule.
        for op in &all {
            let _ = compile(op, &dna);
        }
    }
}
