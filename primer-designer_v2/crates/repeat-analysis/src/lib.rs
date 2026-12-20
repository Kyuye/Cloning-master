//! Repeat annotation: the map that tells the rest of the engine where a primer
//! or a junction cannot be trusted to be unique.
//!
//! PRD section 7 asks for exact and near-exact tandem repeats, low-complexity
//! runs, reverse and inverted repeats, and for each one its motif length, copy
//! count, variant positions, unique flanks and entropy. This crate produces
//! that annotation and nothing else: it does not pick primers, and it does not
//! decide whether a design passes. It answers *where the sequence repeats
//! itself*, so the parts that do decide can refuse rather than guess.
//!
//! Two design points are worth stating because they are easy to get wrong.
//!
//! **Repeats are found, not assumed.** Every repeat here comes from comparing
//! the sequence against itself. Nothing is inferred from a feature name: a
//! region annotated "TRE repeat" that does not actually repeat gets no entry,
//! and an unannotated duplicated domain does.
//!
//! **Finding a repeat is never a pass and never a block by itself.** The report
//! is evidence. A primer whose core sits inside a repeat is a specificity
//! question that `specificity` and Gate 1 answer with binding sites; this crate
//! only says the core is in a repeat, and where the nearest unique flank is so
//! the search has somewhere to move to. PRD 7.6 is explicit that an
//! indistinguishable position inside a repeat must surface as
//! `AMBIGUOUS_TARGET_POSITION` rather than be dressed up as a pass, so
//! [`RepeatReport::position_is_ambiguous`] exists to be asked, not to be
//! quietly ignored.
//!
//! Coordinates are 0-based half-open, like the rest of the engine. On a
//! circular molecule a region may wrap past the origin, which is why a region
//! is a start plus a length rather than a start and an end: `start + len` can
//! exceed the sequence length, and `Region::positions` is the way to ask which
//! bases it actually covers.

#![forbid(unsafe_code)]

use dna_core::{Dna, Nuc, Strand};
use std::collections::{HashMap, HashSet};

/// Thresholds. Every one of these is a judgement about what is worth
/// reporting, so they are parameters rather than constants buried in the code.
#[derive(Clone, Copy, PartialEq, Debug)]
pub struct Params {
    /// Longest tandem period searched. A motif longer than this is still found
    /// as a dispersed repeat pair; it just is not labelled tandem.
    pub max_motif_len: usize,
    /// Shortest tandem array reported, in bases.
    pub min_tandem_len: usize,
    /// Fraction of matching positions a near-exact tandem array must keep.
    pub tandem_min_identity: f64,
    /// Shortest single-base run reported.
    pub min_homopolymer: usize,
    /// Seed and minimum length for a dispersed or inverted repeat. 15 is the
    /// short end of the 15-30 nt overlap range PRD 7.4 names as the
    /// misassembly risk, so a repeat that could capture a junction overlap is
    /// inside the search rather than just past its edge.
    pub min_repeat_pair_len: usize,
    /// Shortest arm of an inverted repeat reported. Lower than the dispersed
    /// minimum because a short hairpin arm still costs a primer its Tm.
    pub min_inverted_arm: usize,
    /// Window length used to judge uniqueness when looking for a flank.
    pub unique_window: usize,
    /// A seed occurring more often than this is recorded as a high-multiplicity
    /// motif instead of being expanded into every pair. Without the cap a
    /// 40-copy array would produce 780 pairs that all say the same thing.
    pub max_seed_occurrences: usize,
    /// Total pairs the search will hold before stopping and marking the report
    /// truncated.
    ///
    /// The per-seed cap above is not enough on its own: a tandem array has
    /// many *distinct* seeds, each under the cap, and together they produced
    /// tens of thousands of pairs. `keep_maximal` compares every pair with
    /// every other, so the pair count is the term that has to be bounded.
    pub max_pairs: usize,
}

impl Default for Params {
    fn default() -> Params {
        Params {
            max_motif_len: 60,
            min_tandem_len: 12,
            tandem_min_identity: 0.90,
            min_homopolymer: 6,
            min_repeat_pair_len: 15,
            min_inverted_arm: 10,
            unique_window: 20,
            max_seed_occurrences: 48,
            max_pairs: 4096,
        }
    }
}

/// A stretch of sequence. On a circular molecule `start + len` may exceed the
/// sequence length, meaning the region wraps the origin.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct Region {
    pub start: usize,
    pub len: usize,
}

impl Region {
    pub fn new(start: usize, len: usize) -> Region {
        Region { start, len }
    }

    /// 1-based inclusive end, for display. Wraps on a circular molecule.
    pub fn display_end(&self, n: usize) -> usize {
        if self.len == 0 || n == 0 {
            return self.start;
        }
        (self.start + self.len - 1) % n + 1
    }

    pub fn wraps(&self, n: usize) -> bool {
        self.start + self.len > n
    }

    /// Every base index this region covers, normalised into `0..n`.
    pub fn positions(&self, n: usize) -> impl Iterator<Item = usize> + '_ {
        let start = self.start;
        (0..self.len).map(move |i| (start + i) % n.max(1))
    }

    /// Fraction of this region's bases that lie inside `other`, 0 to 1.
    ///
    /// Used instead of "do they touch at all" wherever one finding is meant to
    /// subsume another: two arrays that abut share a base without either
    /// describing the other, and dropping the second would lose a real repeat.
    pub fn covered_by(&self, n: usize, other: &Region) -> f64 {
        if self.len == 0 || n == 0 {
            return 0.0;
        }
        let theirs: HashSet<usize> = other.positions(n).collect();
        let inside = self.positions(n).filter(|p| theirs.contains(p)).count();
        inside as f64 / self.len as f64
    }

    /// Whether this region shares a base with `start..start+len`.
    pub fn overlaps(&self, n: usize, start: usize, len: usize) -> bool {
        if self.len == 0 || len == 0 || n == 0 {
            return false;
        }
        // Interval arithmetic, not a set of positions.
        //
        // This used to build a `HashSet` of every base in the region per call.
        // It is called from `keep_maximal`, which compares every surviving
        // pair against every other, so on a 41-copy tandem array -- thirty
        // thousand pairs over fifteen hundred bases -- it turned into hundreds
        // of millions of hash inserts and the analysis took minutes.
        //
        // Two arcs of a circle overlap when either one's start lies inside the
        // other, which is two modular subtractions.
        let mine = self.start % n;
        let theirs = start % n;
        let forward = (theirs + n - mine) % n;
        let backward = (mine + n - theirs) % n;
        forward < self.len || backward < len
    }
}

/// A run of one base. Counted separately from tandem repeats because a
/// homopolymer misbehaves differently: it slips in polymerase rather than
/// recombining, and it is the one repeat a Sanger read reports unreliably.
#[derive(Clone, PartialEq, Debug)]
pub struct Homopolymer {
    pub region: Region,
    pub base: char,
    pub run: usize,
}

/// A tandem array: the same motif repeated head to tail.
#[derive(Clone, PartialEq, Debug)]
pub struct TandemRepeat {
    pub region: Region,
    /// Period, in bases.
    pub motif_len: usize,
    /// The first copy, as text.
    pub motif: String,
    /// Length divided by period. Fractional when the array ends mid-motif.
    pub copies: f64,
    /// Positions, absolute and normalised, where a base differs from the base
    /// one period earlier. Empty for an exact array.
    pub variant_positions: Vec<usize>,
    /// Shannon entropy of the base composition, 0 to 2 bits. Low values mark
    /// the low-complexity stretches PRD 7.1 asks to be annotated.
    pub entropy_bits: f64,
    pub exact: bool,
}

impl TandemRepeat {
    /// Whole copies present. The number a researcher counts on a gel.
    pub fn whole_copies(&self) -> usize {
        self.region.len / self.motif_len.max(1)
    }
}

/// Two copies of the same sequence in two places.
///
/// `Plus` means a direct repeat: the same text twice. `Minus` means an
/// inverted repeat: one arm is the reverse complement of the other, which is
/// the hairpin and cruciform case.
#[derive(Clone, PartialEq, Debug)]
pub struct RepeatPair {
    pub first: Region,
    pub second: Region,
    pub len: usize,
    pub orientation: Strand,
    /// For an inverted pair, the bases between the two arms. `None` for a
    /// direct pair, where separation is not a loop.
    pub loop_len: Option<usize>,
}

impl RepeatPair {
    pub fn is_direct(&self) -> bool {
        self.orientation == Strand::Plus
    }

    /// An inverted pair with no bases between the arms: a true palindrome.
    pub fn is_palindrome(&self) -> bool {
        self.orientation == Strand::Minus && self.loop_len == Some(0)
    }
}

/// A seed that occurs too often to enumerate as pairs. Reported rather than
/// dropped, because "this 15-mer appears 40 times" is exactly the warning a
/// junction overlap needs.
#[derive(Clone, PartialEq, Debug)]
pub struct HighMultiplicity {
    pub motif: String,
    pub occurrences: usize,
    /// Where it occurs, normalised and sorted.
    pub positions: Vec<usize>,
}

#[derive(Clone, PartialEq, Debug)]
pub struct RepeatReport {
    /// Length of the molecule analysed.
    pub length: usize,
    pub circular: bool,
    pub params: Params,
    pub homopolymers: Vec<Homopolymer>,
    pub tandems: Vec<TandemRepeat>,
    /// Direct repeat pairs: the same sequence in two places, same orientation.
    ///
    /// Pairs whose two copies both lie inside one reported tandem array are
    /// **left out**, because the array entry describes them with its period
    /// and copy count. So this is "exact pairs not already explained by an
    /// array", not "every exact pair". A caller that wants every exact pair --
    /// one measuring exact duplication rather than drawing a repeat map --
    /// should set `max_motif_len` to 1, which switches the tandem scan off and
    /// so leaves nothing to subsume against.
    pub direct: Vec<RepeatPair>,
    /// Inverted repeat pairs, including palindromes.
    pub inverted: Vec<RepeatPair>,
    pub high_multiplicity: Vec<HighMultiplicity>,
    /// True when the search was cut short, so the report is a lower bound on
    /// what is there. A truncated report must never be read as "no repeats".
    pub truncated: bool,
}

impl RepeatReport {
    pub fn is_clean(&self) -> bool {
        !self.truncated
            && self.tandems.is_empty()
            && self.direct.is_empty()
            && self.inverted.is_empty()
            && self.high_multiplicity.is_empty()
            && self.homopolymers.is_empty()
    }

    /// Every repeat region covering `start..start+len`, as short descriptions.
    /// Empty means the span is in unique sequence as far as this search saw.
    pub fn hits_for(&self, start: usize, len: usize) -> Vec<String> {
        let n = self.length;
        let mut out = Vec::new();
        for h in &self.homopolymers {
            if h.region.overlaps(n, start, len) {
                out.push(format!(
                    "{}x{} homopolymer at {}",
                    h.base,
                    h.run,
                    h.region.start + 1
                ));
            }
        }
        for t in &self.tandems {
            if t.region.overlaps(n, start, len) {
                out.push(format!(
                    "{:.1} copies of a {} bp motif at {}{}",
                    t.copies,
                    t.motif_len,
                    t.region.start + 1,
                    if t.exact { "" } else { " (near-exact)" }
                ));
            }
        }
        for p in self.direct.iter().chain(self.inverted.iter()) {
            let label = if p.is_direct() { "direct" } else { "inverted" };
            if p.first.overlaps(n, start, len) {
                out.push(format!(
                    "{} {} bp {} repeat, other copy at {}",
                    p.len,
                    label,
                    if p.is_direct() { "copy of a" } else { "arm of an" },
                    p.second.start + 1
                ));
            } else if p.second.overlaps(n, start, len) {
                out.push(format!(
                    "{} {} bp {} repeat, other copy at {}",
                    p.len,
                    label,
                    if p.is_direct() { "copy of a" } else { "arm of an" },
                    p.first.start + 1
                ));
            }
        }
        for m in &self.high_multiplicity {
            if m.positions
                .iter()
                .any(|&p| Region::new(p, m.motif.len()).overlaps(n, start, len))
            {
                out.push(format!(
                    "a {} bp motif occurring {} times",
                    m.motif.len(),
                    m.occurrences
                ));
            }
        }
        out
    }

    /// Whether an edit aimed at this position could equally well have been
    /// aimed somewhere else, because the surrounding sequence repeats.
    ///
    /// PRD 7.6: when this is true the answer is `AMBIGUOUS_TARGET_POSITION`.
    /// It is deliberately a question with a plain boolean answer so that a
    /// caller cannot read it as a grade and round it up.
    pub fn position_is_ambiguous(&self, start: usize, len: usize) -> bool {
        let n = self.length;
        self.tandems
            .iter()
            .any(|t| t.region.overlaps(n, start, len) && t.copies >= 2.0)
            || self
                .direct
                .iter()
                .any(|p| p.first.overlaps(n, start, len) || p.second.overlaps(n, start, len))
            || self.high_multiplicity.iter().any(|m| {
                m.positions
                    .iter()
                    .any(|&p| Region::new(p, m.motif.len()).overlaps(n, start, len))
            })
    }
}

// ------------------------------------------------------------- analysis ----

/// Packs a window of definite bases into two bits each. `None` when the window
/// contains an ambiguity code, because a repeat built on N would be a repeat
/// of nothing.
fn pack(bases: &[Nuc]) -> Option<u64> {
    if bases.len() > 31 {
        return None;
    }
    let mut key = 1u64; // leading 1 keeps windows of different length distinct
    for b in bases {
        let code = match *b {
            Nuc::A => 0,
            Nuc::C => 1,
            Nuc::G => 2,
            Nuc::T => 3,
            _ => return None,
        };
        key = (key << 2) | code;
    }
    Some(key)
}

fn revcomp(bases: &[Nuc]) -> Vec<Nuc> {
    bases.iter().rev().map(|b| b.complement()).collect()
}

/// Shannon entropy of the base composition, in bits per base.
pub fn entropy_bits(bases: &[Nuc]) -> f64 {
    if bases.is_empty() {
        return 0.0;
    }
    let mut counts = [0usize; 4];
    let mut total = 0usize;
    for b in bases {
        let i = match *b {
            Nuc::A => 0,
            Nuc::C => 1,
            Nuc::G => 2,
            Nuc::T => 3,
            _ => continue,
        };
        counts[i] += 1;
        total += 1;
    }
    if total == 0 {
        return 0.0;
    }
    let mut h = 0.0;
    for c in counts {
        if c > 0 {
            let p = c as f64 / total as f64;
            h -= p * p.log2();
        }
    }
    h
}

/// The buffer the searches run on: doubled for a circular molecule so a repeat
/// spanning the origin is found like any other.
fn working_buffer(dna: &Dna) -> Vec<Nuc> {
    let bases = dna.bases();
    if dna.is_circular() {
        let mut v = Vec::with_capacity(bases.len() * 2);
        v.extend_from_slice(bases);
        v.extend_from_slice(bases);
        v
    } else {
        bases.to_vec()
    }
}

fn text(bases: &[Nuc]) -> String {
    bases.iter().map(|b| b.to_ascii() as char).collect()
}

fn find_homopolymers(dna: &Dna, p: &Params) -> Vec<Homopolymer> {
    let n = dna.len();
    if n == 0 {
        return Vec::new();
    }
    let buf = working_buffer(dna);
    let limit = if dna.is_circular() { 2 * n } else { n };
    let mut out: Vec<Homopolymer> = Vec::new();
    let mut i = 0;
    while i < limit {
        let base = buf[i];
        if !base.is_definite() {
            i += 1;
            continue;
        }
        let mut j = i + 1;
        while j < limit && buf[j] == base {
            j += 1;
        }
        let run = j - i;
        // On a circular molecule the run may be the whole molecule, in which
        // case the doubled buffer would report twice its true length.
        let run = run.min(n);
        if run >= p.min_homopolymer && i < n {
            out.push(Homopolymer {
                region: Region::new(i % n, run),
                base: base.to_ascii() as char,
                run,
            });
        }
        i = j;
    }
    // A wrapping run is found twice on the doubled buffer, once from each copy.
    out.sort_by_key(|h| (h.region.start, h.region.len));
    out.dedup_by_key(|h| h.region.start);
    out
}

/// Match and mismatch weights for the tandem scan.
///
/// An overall identity threshold alone is not enough, and getting this wrong
/// is how a 9-copy array is reported as 10. Over a 171 bp array a 90% budget
/// permits 17 mismatches, which is more than enough for the run to continue
/// past the end of the array and drift through the random flank, picking up a
/// chance match every fourth base. So the scan is scored instead: each
/// matching position earns +1 and each mismatch costs -3, and the array is the
/// maximal-scoring segment. The two regimes then separate cleanly -- a 90%
/// array drifts upward at +0.6 per base, while random sequence drifts downward
/// at -2 per base -- so the segment ends where the array ends.
const MATCH_SCORE: i64 = 1;
const MISMATCH_SCORE: i64 = -3;

/// Near-exact tandem arrays, one period at a time.
///
/// For a period `p` the test is whether a base matches the base `p` earlier.
/// A run of such matches is a tandem array; a few mismatches inside it are the
/// "repeated-unit with one-base changes" case of PRD section D, so the run is
/// allowed to carry them as long as the scored segment stays positive. The
/// mismatch positions are reported rather than smoothed over, because they are
/// what distinguishes one copy from another and therefore what a primer would
/// have to anchor on.
fn find_tandems(dna: &Dna, p: &Params) -> Vec<TandemRepeat> {
    let n = dna.len();
    if n < 2 {
        return Vec::new();
    }
    let buf = working_buffer(dna);
    let m = buf.len();
    let mut candidates: Vec<TandemRepeat> = Vec::new();
    let max_period = p.max_motif_len.min(n / 2).max(1);

    // Period 1 is a homopolymer, which find_homopolymers already reports with
    // its base and run length. Searching it here as well would list the same
    // stretch twice under two names and double it in every count.
    for period in 2..=max_period {
        if period >= m {
            break;
        }
        let mut i = 0usize;
        while i + period < m {
            if buf[i] != buf[i + period] || !buf[i].is_definite() {
                i += 1;
                continue;
            }
            // Walk forward taking the maximal-scoring segment, which ends on a
            // match by construction: a trailing mismatch can only lower the
            // score, so it is never part of the best segment.
            let mut k = i;
            let mut score = 0i64;
            let mut best = 0i64;
            let mut last_match = i;
            while k + period < m {
                let matched = buf[k] == buf[k + period] && buf[k].is_definite();
                score += if matched { MATCH_SCORE } else { MISMATCH_SCORE };
                if score > best {
                    best = score;
                    last_match = k;
                }
                if score < 0 {
                    break;
                }
                k += 1;
            }
            let array_len = (last_match + 1 - i + period).min(n);
            // The score keeps the segment local; the identity threshold is the
            // stated contract, so it is checked on the segment that came out.
            let matches = (i..=last_match)
                .filter(|&x| buf[x] == buf[x + period] && buf[x].is_definite())
                .count();
            let identity = matches as f64 / (last_match + 1 - i) as f64;
            if identity >= p.tandem_min_identity
                && array_len >= p.min_tandem_len
                && array_len >= 2 * period
                && i < n
            {
                let variants: Vec<usize> = (i..=last_match)
                    .filter(|&x| buf[x] != buf[x + period] || !buf[x].is_definite())
                    .map(|x| (x + period) % n)
                    .collect();
                let region = Region::new(i % n, array_len);
                let slice: Vec<Nuc> = region.positions(n).map(|x| dna.bases()[x]).collect();
                // A stretch of one base is a homopolymer, and
                // find_homopolymers reports it with its base and run length.
                // It also matches at every period, so without this it would
                // arrive here once per period that happens to score.
                if slice.iter().all(|b| *b == slice[0]) {
                    i = last_match + 1;
                    continue;
                }
                candidates.push(TandemRepeat {
                    region,
                    motif_len: period,
                    motif: text(&slice[..period.min(slice.len())]),
                    copies: array_len as f64 / period as f64,
                    exact: variants.is_empty(),
                    variant_positions: variants,
                    entropy_bits: entropy_bits(&slice),
                });
            }
            i = last_match + 1;
        }
    }

    // A period-2 array is also a period-4 and a period-6 array, and a run of
    // one base satisfies *every* period at once. Keep the shortest period that
    // explains a region: that is the fundamental motif, and the one a
    // researcher would name.
    //
    // The test is real coverage rather than divisibility. Divisibility looks
    // like the right rule and is not: a run of A is a period-2, 3, 5 and 7
    // array of itself, and 3 is not a multiple of 2, so each one survived and
    // the same fourteen bases were reported four times under four names.
    candidates.sort_by(|a, b| {
        a.motif_len
            .cmp(&b.motif_len)
            .then(a.region.start.cmp(&b.region.start))
    });
    let mut kept: Vec<TandemRepeat> = Vec::new();
    for c in candidates {
        let explained = kept
            .iter()
            .any(|k| c.region.covered_by(n, &k.region) >= 0.9);
        if !explained {
            kept.push(c);
        }
    }
    kept.sort_by_key(|t| (t.region.start, t.motif_len));
    kept
}

/// Maximal exact repeat pairs, direct and inverted, from a seed index.
///
/// A seed of `min_repeat_pair_len` is indexed at every position; a second
/// position carrying the same seed (or its reverse complement) is a candidate
/// pair, which is then extended outward until the bases stop agreeing. Random
/// sequence produces almost no 15-mer collisions, so the candidate list is
/// short unless the molecule really does repeat.
fn find_pairs(dna: &Dna, p: &Params) -> (Vec<RepeatPair>, Vec<RepeatPair>, Vec<HighMultiplicity>, bool) {
    let n = dna.len();
    let k = p.min_repeat_pair_len.max(4);
    let arm = p.min_inverted_arm.max(4).min(k);
    if n < k {
        return (Vec::new(), Vec::new(), Vec::new(), false);
    }
    let buf = working_buffer(dna);
    let m = buf.len();

    // Index the seed at every position of the working buffer. The inverted
    // search needs a shorter seed than the direct one, so both are indexed:
    // using the long seed for both would miss a 10 bp hairpin arm entirely.
    let mut direct_index: HashMap<u64, Vec<usize>> = HashMap::new();
    let mut arm_index: HashMap<u64, Vec<usize>> = HashMap::new();
    for i in 0..=m.saturating_sub(k) {
        if let Some(key) = pack(&buf[i..i + k]) {
            direct_index.entry(key).or_default().push(i);
        }
    }
    for i in 0..=m.saturating_sub(arm) {
        if let Some(key) = pack(&buf[i..i + arm]) {
            arm_index.entry(key).or_default().push(i);
        }
    }

    let mut direct = Vec::new();
    let mut inverted = Vec::new();
    let mut high = Vec::new();
    let mut seen: HashSet<(usize, usize, usize, bool)> = HashSet::new();
    let mut truncated = false;

    // --- direct pairs ---
    //
    // The seed buckets are visited in key order, not in whatever order the
    // hash map happens to hold them. That is not cosmetic: `keep_maximal`
    // drops a pair that an already-kept pair of equal length covers, so with
    // two overlapping equal-length pairs *which one survives* would otherwise
    // depend on iteration order. `RandomState` is seeded per process on a
    // native build, so the same molecule could then produce two different
    // reports in two runs, and this engine's results have to be a function of
    // its input and nothing else.
    let mut buckets: Vec<(&u64, &Vec<usize>)> = direct_index.iter().collect();
    buckets.sort_unstable_by_key(|(key, _)| **key);
    for (_, positions) in buckets {
        // On a doubled buffer every seed appears at least twice by
        // construction, so only the copies starting inside the first turn
        // count as occurrences of a repeat.
        let real: Vec<usize> = positions.iter().copied().filter(|&x| x < n).collect();
        if real.len() < 2 {
            // Still worth checking: a seed at one position inside the first
            // turn may pair with a wrapped copy further along.
            if real.len() == 1 && positions.len() > if dna.is_circular() { 2 } else { 1 } {
                // fall through to the pairing loop below
            } else {
                continue;
            }
        }
        if real.len() > p.max_seed_occurrences {
            let start = real[0];
            high.push(HighMultiplicity {
                motif: text(&buf[start..start + k]),
                occurrences: real.len(),
                positions: real,
            });
            truncated = true;
            continue;
        }
        for (ai, &a) in positions.iter().enumerate() {
            if a >= n {
                continue;
            }
            for &b in positions.iter().skip(ai + 1) {
                if b % n == a % n {
                    continue;
                }
                if direct.len() >= p.max_pairs {
                    truncated = true;
                    break;
                }
                if let Some(pair) = extend_direct(&buf, m, n, a, b, k, dna.is_circular()) {
                    let key = (pair.first.start, pair.second.start, pair.len, true);
                    if seen.insert(key) {
                        direct.push(pair);
                    }
                }
            }
        }
    }

    // --- inverted pairs ---
    for i in 0..=m.saturating_sub(arm) {
        if i >= n {
            break;
        }
        let Some(key) = pack(&revcomp(&buf[i..i + arm])) else {
            continue;
        };
        let Some(positions) = arm_index.get(&key) else {
            continue;
        };
        if positions.len() > p.max_seed_occurrences {
            truncated = true;
            continue;
        }
        for &j in positions {
            if j < i {
                continue;
            }
            if let Some(pair) = extend_inverted(&buf, m, n, i, j, arm, dna.is_circular()) {
                if pair.len < arm {
                    continue;
                }
                let key = (pair.first.start, pair.second.start, pair.len, false);
                if seen.insert(key) {
                    inverted.push(pair);
                }
                if inverted.len() >= p.max_pairs {
                    truncated = true;
                    break;
                }
            }
        }
    }

    // Drop a pair that is wholly inside another pair of the same geometry: the
    // seed index finds the same maximal repeat from every seed it contains.
    direct = keep_maximal(direct, n);
    inverted = keep_maximal(inverted, n);
    direct.sort_by_key(|p| (p.first.start, p.second.start, p.len));
    inverted.sort_by_key(|p| (p.first.start, p.second.start, p.len));
    high.sort_by(|a, b| b.occurrences.cmp(&a.occurrences));
    (direct, inverted, high, truncated)
}

/// The longest a pair of copies can be without overlapping each other.
///
/// On a circular molecule this is not `b - a`. The searches run on a doubled
/// buffer so that a repeat spanning the origin is found like any other, and
/// that means a pair can be formed between buffer position `p` and buffer
/// position `q + n` -- the same two bases of the molecule, but separated by
/// the long way round the circle. Measuring the gap in buffer space then lets
/// the two copies grow straight through one another: a 19 bp period inside a
/// 172 bp array came out as a 153 bp "repeat" of itself.
///
/// So the separation is the circular distance, and a copy may be no longer
/// than the shorter arc between the two starts.
fn max_pair_len(n: usize, circular: bool, a: usize, b: usize) -> usize {
    if !circular {
        return b.saturating_sub(a);
    }
    if n == 0 {
        return 0;
    }
    let d = (b % n + n - a % n) % n;
    d.min(n - d)
}

fn extend_direct(
    buf: &[Nuc],
    m: usize,
    n: usize,
    a: usize,
    b: usize,
    seed: usize,
    circular: bool,
) -> Option<RepeatPair> {
    let (a, b) = if a <= b { (a, b) } else { (b, a) };
    let mut start_a = a;
    let mut start_b = b;
    let mut len = seed;
    // The two copies must not overlap, or "repeat" would mean the same bases
    // counted twice; an overlapping pair is a tandem array, which
    // find_tandems reports with its period.
    let gap = max_pair_len(n, circular, a, b);
    if gap < seed {
        return None;
    }
    while start_a + len < m
        && start_b + len < m
        && len < gap
        && len < n
        && buf[start_a + len] == buf[start_b + len]
        && buf[start_a + len].is_definite()
    {
        len += 1;
    }
    while start_a > 0
        && start_b > 0
        && len < gap
        && len < n
        && buf[start_a - 1] == buf[start_b - 1]
        && buf[start_a - 1].is_definite()
    {
        start_a -= 1;
        start_b -= 1;
        len += 1;
    }
    if len < seed {
        return None;
    }
    let (first, second) = canonical(start_a % n, start_b % n, len);
    Some(RepeatPair {
        first,
        second,
        len,
        orientation: Strand::Plus,
        loop_len: None,
    })
}

fn extend_inverted(
    buf: &[Nuc],
    m: usize,
    n: usize,
    a: usize,
    b: usize,
    seed: usize,
    circular: bool,
) -> Option<RepeatPair> {
    // Invariant: buf[a..a+len] == revcomp(buf[b..b+len]), with a <= b.
    let mut start_a = a;
    let mut start_b = b;
    let mut len = seed;
    if start_a + len > start_b {
        // The arms already overlap at the seed: a self-overlapping palindrome,
        // which is reported by tandem/homopolymer analysis instead.
        return None;
    }
    // The same circular trap as in extend_direct: two arms far apart in the
    // doubled buffer may be adjacent on the molecule.
    let room = max_pair_len(n, circular, a, b);
    if room < seed {
        return None;
    }
    // Inward: the left arm grows right as the right arm grows left, closing
    // the loop between them.
    while start_a + len < start_b
        && start_b > 0
        && len < room
        && buf[start_a + len].is_definite()
        && buf[start_a + len] == buf[start_b - 1].complement()
    {
        start_b -= 1;
        len += 1;
    }
    // Outward: the left arm grows left as the right arm grows right.
    while start_a > 0
        && start_b + len < m
        && len < room
        && buf[start_a - 1].is_definite()
        && buf[start_a - 1] == buf[start_b + len].complement()
    {
        start_a -= 1;
        len += 1;
    }
    if len < seed {
        return None;
    }
    let loop_len = start_b.saturating_sub(start_a + len);
    let (first, second) = canonical(start_a % n, start_b % n, len);
    Some(RepeatPair {
        first,
        second,
        len,
        orientation: Strand::Minus,
        loop_len: Some(loop_len),
    })
}

fn canonical(a: usize, b: usize, len: usize) -> (Region, Region) {
    if a <= b {
        (Region::new(a, len), Region::new(b, len))
    } else {
        (Region::new(b, len), Region::new(a, len))
    }
}

/// Removes pairs contained in a longer pair with the same offset between the
/// two copies: those are the same repeat seen from a shorter seed.
fn keep_maximal(mut pairs: Vec<RepeatPair>, n: usize) -> Vec<RepeatPair> {
    pairs.sort_by(|a, b| b.len.cmp(&a.len));
    let mut kept: Vec<RepeatPair> = Vec::new();
    for p in pairs {
        let contained = kept.iter().any(|k| {
            k.len >= p.len
                && k.orientation == p.orientation
                && k.first.overlaps(n, p.first.start, p.first.len)
                && k.second.overlaps(n, p.second.start, p.second.len)
        });
        if !contained {
            kept.push(p);
        }
    }
    kept
}

/// Annotates a molecule.
pub fn analyse(dna: &Dna, p: &Params) -> RepeatReport {
    let (mut direct, inverted, high_multiplicity, truncated) = find_pairs(dna, p);
    let n = dna.len();
    let homopolymers = find_homopolymers(dna, p);
    let tandems = find_tandems(dna, p);

    // A tandem array of period P contains a pair of copies at every multiple
    // of P, so a 9-copy array produced seven "direct repeats" that all said
    // the same thing and buried the one finding that mattered -- a duplicated
    // 240 bp domain elsewhere in the plasmid. A pair whose two copies both lie
    // inside one array is that array, and the array entry carries its period
    // and copy count, which is strictly more information.
    //
    // Nothing is lost for junction safety: `hits_for` reports the array for
    // any position inside it, so an overlap placed there is still flagged.
    direct.retain(|pair| {
        !tandems.iter().any(|t| {
            pair.first.covered_by(n, &t.region) >= 0.9
                && pair.second.covered_by(n, &t.region) >= 0.9
        })
    });

    RepeatReport {
        length: n,
        circular: dna.is_circular(),
        params: *p,
        homopolymers,
        tandems,
        direct,
        inverted,
        high_multiplicity,
        truncated,
    }
}

// --------------------------------------------------------- unique flanks ----

/// How far from a repeat a primer has to move to reach unique sequence.
#[derive(Clone, PartialEq, Debug)]
pub struct UniqueFlank {
    /// Start of a window of `window` bases that occurs nowhere else, on either
    /// strand. 0-based.
    pub start: usize,
    pub window: usize,
    /// Bases between the region asked about and this window.
    pub distance: usize,
    pub strand_searched: Strand,
}

/// Counts every window of length `window`, both strands, so a window can be
/// asked whether it is unique in the molecule.
pub struct UniquenessIndex {
    counts: HashMap<u64, usize>,
    window: usize,
    length: usize,
    circular: bool,
    buf: Vec<Nuc>,
}

impl UniquenessIndex {
    pub fn build(dna: &Dna, window: usize) -> UniquenessIndex {
        let buf = working_buffer(dna);
        let n = dna.len();
        let mut counts: HashMap<u64, usize> = HashMap::new();
        let limit = if dna.is_circular() { n } else { n.saturating_sub(window) + 1 };
        for i in 0..limit {
            if i + window > buf.len() {
                break;
            }
            let w = &buf[i..i + window];
            // A window and its reverse complement are the same binding site
            // seen from the two strands, so both are counted. A primer that is
            // unique on the plus strand but has a second match on the minus
            // strand is not unique.
            if let Some(key) = pack(w) {
                *counts.entry(key).or_insert(0) += 1;
            }
            if let Some(key) = pack(&revcomp(w)) {
                *counts.entry(key).or_insert(0) += 1;
            }
        }
        UniquenessIndex {
            counts,
            window,
            length: n,
            circular: dna.is_circular(),
            buf,
        }
    }

    pub fn window(&self) -> usize {
        self.window
    }

    /// Whether the window starting at `start` occurs exactly once in the
    /// molecule, counting both strands. `None` when the window runs off the
    /// end of a linear molecule or contains an ambiguity code.
    pub fn is_unique_at(&self, start: usize) -> Option<bool> {
        let n = self.length;
        if n == 0 {
            return None;
        }
        if !self.circular && start + self.window > n {
            return None;
        }
        let i = start % n;
        if i + self.window > self.buf.len() {
            return None;
        }
        let key = pack(&self.buf[i..i + self.window])?;
        // A window counted once as itself and once as its own reverse
        // complement -- a palindrome -- is still a single site.
        let rc = pack(&revcomp(&self.buf[i..i + self.window]));
        let count = *self.counts.get(&key).unwrap_or(&0);
        let self_palindromic = rc == Some(key);
        Some(if self_palindromic { count <= 2 } else { count <= 1 })
    }

    /// The nearest unique window outside `region`, searching outward in both
    /// directions and returning whichever is closer.
    ///
    /// This is what PRD section 6 means by moving a primer's binding site to
    /// the unique flank: the answer is a coordinate the primer search can be
    /// restricted to, not advice.
    pub fn nearest_unique_flank(&self, region: Region, max_distance: usize) -> Option<UniqueFlank> {
        let n = self.length;
        if n == 0 {
            return None;
        }
        let after = region.start + region.len;
        for d in 0..=max_distance {
            // Downstream: a window starting d bases after the region ends.
            let right = after + d;
            let right_fits = self.circular || right + self.window <= n;
            if right_fits && self.is_unique_at(right % n) == Some(true) {
                return Some(UniqueFlank {
                    start: right % n,
                    window: self.window,
                    distance: d,
                    strand_searched: Strand::Plus,
                });
            }
            // Upstream: a window *ending* d bases before the region starts, so
            // its start is that much further back again.
            let back = self.window + d;
            let left = if self.circular {
                // Adding a multiple of n keeps the subtraction in range
                // whatever the distance asked for.
                Some((region.start + n * (back / n + 1) - back) % n)
            } else {
                region.start.checked_sub(back)
            };
            if let Some(left) = left {
                if self.is_unique_at(left) == Some(true) {
                    return Some(UniqueFlank {
                        start: left,
                        window: self.window,
                        distance: d,
                        strand_searched: Strand::Minus,
                    });
                }
            }
        }
        None
    }
}

// ------------------------------------------------------- misassembly map ----

/// A place a junction overlap could anneal other than where it was meant to.
#[derive(Clone, PartialEq, Debug)]
pub struct MisassemblyEdge {
    pub start: usize,
    pub strand: Strand,
    /// How many of the overlap's bases matched. Equal to the overlap length for
    /// an exact alternative site.
    pub matched: usize,
    pub exact: bool,
}

/// Where else a junction overlap matches.
///
/// PRD 7.4 asks for a homology graph over junction overlaps, and for the
/// unintended deletions, duplications and reorderings that a 15-30 nt repeat
/// can produce to be recorded as virtual products. This is the edge-finding
/// half: every site on either strand where the overlap would also find its
/// partner. Gate 2 owns the products; this owns the map, and it finds its
/// sites with its own search rather than calling the one Gate 2 uses, so a
/// shared bug cannot hide an edge from both.
pub fn misassembly_edges(
    overlap: &[Nuc],
    molecule: &Dna,
    intended_start: Option<usize>,
    max_mismatches: usize,
) -> Vec<MisassemblyEdge> {
    let n = molecule.len();
    if overlap.is_empty() || n == 0 {
        return Vec::new();
    }
    let buf = working_buffer(molecule);
    let limit = if molecule.is_circular() {
        n
    } else {
        n.saturating_sub(overlap.len()) + 1
    };
    let rc = revcomp(overlap);
    let mut out = Vec::new();
    for i in 0..limit {
        if i + overlap.len() > buf.len() {
            break;
        }
        for (strand, probe) in [(Strand::Plus, overlap), (Strand::Minus, &rc[..])] {
            let mut mismatches = 0usize;
            for t in 0..probe.len() {
                if !buf[i + t].could_equal(probe[t]) {
                    mismatches += 1;
                    if mismatches > max_mismatches {
                        break;
                    }
                }
            }
            if mismatches > max_mismatches {
                continue;
            }
            if strand == Strand::Plus && intended_start == Some(i % n) {
                continue; // the junction's own site
            }
            out.push(MisassemblyEdge {
                start: i % n,
                strand,
                matched: probe.len() - mismatches,
                exact: mismatches == 0,
            });
        }
    }
    out.sort_by_key(|e| (e.start, e.strand));
    out.dedup();
    out
}

#[cfg(test)]
mod tests {
    use super::*;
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

    fn linear(text: &str) -> Dna {
        Dna::parse(text, Topology::Linear).unwrap()
    }

    fn circular(text: &str) -> Dna {
        Dna::parse(text, Topology::Circular).unwrap()
    }

    fn bases(text: &str) -> Vec<Nuc> {
        linear(text).bases().to_vec()
    }

    // ------------------------------------------------- random is clean ----

    /// The whole report is worthless if random sequence looks repetitive, so
    /// this is the first thing to establish.
    #[test]
    fn random_sequence_has_no_long_repeats() {
        let p = Params::default();
        for seed in [0x11u64, 0x22, 0x33, 0x44] {
            let dna = linear(&Rng(seed).dna(4000));
            let r = analyse(&dna, &p);
            assert!(
                r.direct.is_empty(),
                "seed {seed:#x}: random sequence should carry no 15 bp direct repeat, got {:?}",
                r.direct
            );
            assert!(
                r.high_multiplicity.is_empty(),
                "seed {seed:#x}: no motif should recur often"
            );
            // A long tandem array in random sequence would be a bug; short
            // accidental dinucleotide runs are real and may appear.
            for t in &r.tandems {
                assert!(
                    t.region.len < 30,
                    "seed {seed:#x}: unexpected {} bp tandem array {:?}",
                    t.region.len,
                    t
                );
            }
        }
    }

    // ----------------------------------------------------- homopolymers ----

    #[test]
    fn a_homopolymer_run_is_found_with_its_length() {
        let dna = linear(&format!("{}{}{}", Rng(1).dna(60), "A".repeat(11), Rng(2).dna(60)));
        let r = analyse(&dna, &Params::default());
        let run = r
            .homopolymers
            .iter()
            .find(|h| h.run >= 11)
            .expect("the 11 A run should be found");
        assert_eq!(run.base, 'A');
        assert_eq!(run.run, 11);
        assert_eq!(run.region.start, 60);
    }

    #[test]
    fn a_run_shorter_than_the_threshold_is_not_reported() {
        let dna = linear(&format!("{}AAAA{}", Rng(3).dna(40), Rng(4).dna(40)));
        let r = analyse(&dna, &Params::default());
        assert!(r.homopolymers.iter().all(|h| h.run < 6));
    }

    /// A run across the origin of a plasmid is one run, not two.
    #[test]
    fn a_homopolymer_across_the_origin_is_one_run() {
        // Five T at the end and five at the start: ten in a circle.
        let dna = circular(&format!("TTTTT{}TTTTT", Rng(5).dna(80)));
        let r = analyse(&dna, &Params::default());
        let found = r
            .homopolymers
            .iter()
            .find(|h| h.run >= 10)
            .expect("a wrapping run should be found");
        assert_eq!(found.run, 10);
        assert_eq!(found.base, 'T');
        assert!(found.region.wraps(dna.len()), "it should be marked as wrapping");
    }

    // ---------------------------------------------------------- tandems ----

    /// The TRE/UAS case of PRD T19: a short motif repeated many times.
    #[test]
    fn a_tandem_array_reports_its_motif_and_copy_count() {
        let motif = "TCCCTATCAGTGATAGAGA"; // 19 bp, a tetO-like unit
        let array = motif.repeat(9);
        let dna = linear(&format!("{}{}{}", Rng(6).dna(200), array, Rng(7).dna(200)));
        let r = analyse(&dna, &Params::default());

        let t = r
            .tandems
            .iter()
            .find(|t| t.motif_len == motif.len())
            .unwrap_or_else(|| panic!("the 19 bp array should be found; got {:?}", r.tandems));
        assert_eq!(t.whole_copies(), 9, "nine copies were planted");
        assert!(t.exact, "the array is exact");
        assert!(t.variant_positions.is_empty());
        assert_eq!(t.region.start, 200);
        // The array boundary is where the periodicity stops, and the first
        // base of the random flank continues it here by chance, giving 172
        // rather than 171. That is the correct maximal answer, so the bound is
        // checked rather than the fixture's luck.
        assert!(
            (array.len()..array.len() + motif.len()).contains(&t.region.len),
            "expected about {} bp, got {}",
            array.len(),
            t.region.len
        );
        assert_eq!(t.motif, motif);
    }

    /// PRD section D: near-perfect repeats with one-base changes. The variant
    /// position is the only thing distinguishing the copies, so losing it
    /// would be losing the answer.
    #[test]
    fn a_near_exact_array_reports_where_the_copies_differ() {
        let motif = "GGAGGCTCAAGTACCGTAC"; // 19 bp
        let mut array = motif.repeat(8);
        // Change one base in the fifth copy.
        let spoil = 4 * motif.len() + 7;
        array.replace_range(spoil..spoil + 1, "T");
        let dna = linear(&format!("{}{}{}", Rng(8).dna(150), array, Rng(9).dna(150)));
        let r = analyse(&dna, &Params::default());

        let t = r
            .tandems
            .iter()
            .find(|t| t.motif_len == motif.len() && t.region.len > 100)
            .unwrap_or_else(|| panic!("the near-exact array should be found; got {:?}", r.tandems));
        assert!(!t.exact, "one changed base makes it near-exact, not exact");
        assert!(
            t.variant_positions.contains(&(150 + spoil)),
            "the changed base at {} should be listed, got {:?}",
            150 + spoil,
            t.variant_positions
        );
    }

    /// PRD T20: a copy count one less than expected must be visible as a
    /// different count, not smoothed into the same annotation.
    #[test]
    fn one_copy_fewer_is_a_different_copy_count() {
        let motif = "CTAGGCATTGACCTAGTTC";
        let flank_a = Rng(10).dna(120);
        let flank_b = Rng(11).dna(120);
        let make = |copies: usize| {
            let dna = linear(&format!("{}{}{}", flank_a, motif.repeat(copies), flank_b));
            let r = analyse(&dna, &Params::default());
            r.tandems
                .iter()
                .find(|t| t.motif_len == motif.len())
                .map(|t| t.whole_copies())
                .unwrap_or(0)
        };
        assert_eq!(make(9), 9);
        assert_eq!(make(8), 8);
    }

    /// A dinucleotide array must be reported with period 2, not period 4 or 6.
    #[test]
    fn the_fundamental_period_is_reported_not_a_multiple_of_it() {
        let dna = linear(&format!("{}{}{}", Rng(12).dna(80), "AT".repeat(20), Rng(13).dna(80)));
        let r = analyse(&dna, &Params::default());
        let arrays: Vec<&TandemRepeat> =
            r.tandems.iter().filter(|t| t.region.len >= 40).collect();
        assert_eq!(arrays.len(), 1, "one array, not one per multiple: {arrays:?}");
        assert_eq!(arrays[0].motif_len, 2);
        assert_eq!(arrays[0].motif, "AT");
    }

    /// A GS linker is low complexity, which is what the entropy column is for.
    #[test]
    fn a_low_complexity_stretch_has_low_entropy() {
        let gs = "GGCGGAGGCGGATCT".repeat(8); // Gly-Gly-Gly-Gly-Ser
        let dna = linear(&format!("{}{}{}", Rng(14).dna(100), gs, Rng(15).dna(100)));
        let r = analyse(&dna, &Params::default());
        let t = r
            .tandems
            .iter()
            .max_by_key(|t| t.region.len)
            .expect("the linker should be found");
        assert!(
            t.entropy_bits < 1.8,
            "a GS linker should read as low complexity, got {:.2} bits",
            t.entropy_bits
        );
        // Random sequence, by contrast, is near the 2-bit maximum.
        assert!(entropy_bits(&bases(&Rng(16).dna(400))) > 1.95);
    }

    // ------------------------------------------------------------ pairs ----

    /// PRD T18: two copies of an identical domain in one molecule.
    #[test]
    fn two_copies_of_a_domain_are_found_as_a_direct_pair() {
        let domain = Rng(17).dna(300);
        let dna = linear(&format!(
            "{}{}{}{}{}",
            Rng(18).dna(200),
            domain,
            Rng(19).dna(400),
            domain,
            Rng(20).dna(200)
        ));
        let r = analyse(&dna, &Params::default());
        let pair = r
            .direct
            .iter()
            .find(|p| p.len >= 300)
            .unwrap_or_else(|| panic!("the duplicated domain should be found; got {:?}", r.direct));
        assert_eq!(pair.len, 300, "the maximal exact match is the domain itself");
        assert_eq!(pair.first.start, 200);
        assert_eq!(pair.second.start, 200 + 300 + 400);
        assert!(pair.is_direct());
    }

    /// PRD T21: a 15 bp exact repeat elsewhere is the junction-capture risk,
    /// and 15 bp is the bottom of the range, so it must not fall through.
    #[test]
    fn a_fifteen_base_repeat_elsewhere_is_found() {
        let motif = "GGACTTCAGTACCGA"; // 15 bp
        let dna = linear(&format!(
            "{}{}{}{}{}",
            Rng(21).dna(300),
            motif,
            Rng(22).dna(500),
            motif,
            Rng(23).dna(300)
        ));
        let r = analyse(&dna, &Params::default());
        assert!(
            r.direct.iter().any(|p| p.len >= 15),
            "a 15 bp repeat is exactly the size that captures a junction: {:?}",
            r.direct
        );
    }

    #[test]
    fn an_inverted_repeat_is_found_and_marked_inverted() {
        let arm = "GGCATTACGTCAGCTAAC"; // 18 bp
        let rc: String = linear(arm).reverse_complement().to_string_upper();
        let dna = linear(&format!(
            "{}{}{}{}{}",
            Rng(24).dna(200),
            arm,
            Rng(25).dna(60),
            rc,
            Rng(26).dna(200)
        ));
        let r = analyse(&dna, &Params::default());
        let pair = r
            .inverted
            .iter()
            .find(|p| p.len >= 18)
            .unwrap_or_else(|| panic!("the inverted repeat should be found; got {:?}", r.inverted));
        assert_eq!(pair.orientation, Strand::Minus);
        // The planted arm is 18 bp, but the reported repeat is the *maximal*
        // one: whether the flanking bases happen to complement each other is
        // chance, and with this fixture one pair does, giving 19 bp and a loop
        // of 58. Pinning 18 exactly would be asserting the fixture's luck, so
        // what is checked is that the planted arm is covered and the loop is
        // still a loop.
        assert!(pair.len >= 18, "at least the planted arm: {pair:?}");
        assert!(
            pair.first.start <= 200 && pair.first.start + pair.len >= 218,
            "the reported arm must cover the planted one: {pair:?}"
        );
        let loop_len = pair.loop_len.expect("an inverted pair has a loop");
        assert!(
            (54..=60).contains(&loop_len),
            "the 60 bp between the arms is the loop, less any inward extension: {pair:?}"
        );
        assert!(!pair.is_palindrome(), "60 bases apart is a hairpin, not a palindrome");
        // And it is not mistaken for a direct repeat.
        assert!(r.direct.iter().all(|p| p.len < 18));
    }

    #[test]
    fn a_palindrome_has_no_loop() {
        let arm = "GGCATTACGTCAGCTAAC";
        let rc: String = linear(arm).reverse_complement().to_string_upper();
        let dna = linear(&format!("{}{}{}{}", Rng(27).dna(200), arm, rc, Rng(28).dna(200)));
        let r = analyse(&dna, &Params::default());
        let pair = r
            .inverted
            .iter()
            .find(|p| p.len >= 18)
            .expect("the palindrome should be found");
        assert!(pair.is_palindrome(), "arms touch, so loop is 0: {pair:?}");
    }

    /// A repeat spanning the origin of a plasmid is the case a linear search
    /// silently misses.
    #[test]
    fn a_direct_repeat_across_the_origin_is_found() {
        let motif = Rng(29).dna(40);
        // One copy straddles the origin: its second half opens the sequence
        // and its first half closes it. Random sequence separates the two
        // copies, because two *adjacent* copies are a tandem array and are
        // reported as one -- correctly, but that is the other test.
        let dna = circular(&format!(
            "{}{}{}{}{}",
            &motif[20..],
            Rng(30).dna(500),
            motif,
            Rng(31).dna(300),
            &motif[..20]
        ));
        let n = dna.len();
        let r = analyse(&dna, &Params::default());
        let pair = r
            .direct
            .iter()
            .find(|p| p.len >= 40)
            .unwrap_or_else(|| {
                panic!("the wrapping copy should pair with the internal one: {:?}", r.direct)
            });
        assert!(
            pair.first.wraps(n) || pair.second.wraps(n),
            "one of the copies should be marked as wrapping: {pair:?}"
        );
        // A search that ignored the origin would see only 20 bp of each copy,
        // so the point is that the whole 40 bp motif is found. It comes out
        // slightly longer here because the flanking bases happen to agree,
        // which is the correct maximal answer.
        assert!(
            pair.len >= 40,
            "the whole motif, not just the part before the origin: {pair:?}"
        );
    }

    /// The two copies of a pair must never overlap each other.
    ///
    /// This is the invariant the circular case broke. The searches run on a
    /// doubled buffer, so a pair could be formed between position `p` and
    /// position `q + n`: the same two bases, but separated by the long way
    /// round the circle, which let the non-overlap cap be measured against the
    /// wrong distance. A 19 bp period inside a 172 bp tandem array came out as
    /// a 153 bp "direct repeat" of itself, overlapping eight times over.
    #[test]
    fn the_two_copies_of_a_pair_never_overlap() {
        let motif = "TCCCTATCAGTGATAGAGA"; // 19 bp
        let domain = Rng(0x71).dna(240);
        // The fixture that produced the wrong answer: a circular molecule
        // carrying both a tandem array and a duplicated domain.
        let dna = circular(&format!(
            "{}{}{}{}{}{}{}",
            Rng(0x72).dna(300),
            motif.repeat(9),
            Rng(0x73).dna(200),
            domain,
            Rng(0x74).dna(300),
            domain,
            Rng(0x75).dna(400)
        ));
        let n = dna.len();
        let r = analyse(&dna, &Params::default());

        for p in r.direct.iter().chain(r.inverted.iter()) {
            assert!(
                !p.first.overlaps(n, p.second.start, p.second.len),
                "the copies of {p:?} overlap on a {n} bp circle"
            );
            // And a copy can never be longer than the shorter arc between the
            // two starts, which is the same statement arithmetically.
            let d = (p.second.start + n - p.first.start) % n;
            assert!(
                p.len <= d.min(n - d),
                "{p:?} is longer than the {} bp arc that separates the copies",
                d.min(n - d)
            );
        }

        // The duplicated domain is still found at its full length: the fix
        // must not have tightened the cap into losing real repeats.
        assert!(
            r.direct.iter().any(|p| p.len == 240),
            "the 240 bp duplicated domain should still be found: {:?}",
            r.direct
        );
        // And the array is reported as a tandem array with its true period.
        let array = r
            .tandems
            .iter()
            .find(|t| t.motif_len == 19)
            .expect("the array should be found");
        assert_eq!(array.whole_copies(), 9);
    }

    /// A homopolymer is reported once, as a homopolymer, not also as a
    /// period-1 tandem array under a second name.
    #[test]
    fn a_homopolymer_is_not_also_reported_as_a_tandem_array() {
        let dna = linear(&format!("{}{}{}", Rng(0x76).dna(200), "A".repeat(14), Rng(0x77).dna(200)));
        let r = analyse(&dna, &Params::default());
        assert!(
            r.homopolymers.iter().any(|h| h.run >= 14),
            "it is a homopolymer: {:?}",
            r.homopolymers
        );
        assert!(
            r.tandems.iter().all(|t| t.motif_len >= 2),
            "and not a period-1 tandem array as well: {:?}",
            r.tandems
        );
    }

    /// Many copies must not become a quadratic list of pairs, but must not
    /// vanish either: the report says it is truncated and names the motif.
    #[test]
    fn a_very_high_copy_array_is_summarised_rather_than_expanded() {
        let motif = "GGATCCTTAGCATGC"; // 15 bp
        let p = Params {
            max_seed_occurrences: 10,
            ..Params::default()
        };
        let dna = linear(&format!("{}{}", Rng(31).dna(100), motif.repeat(40)));
        let r = analyse(&dna, &p);
        assert!(r.truncated, "a truncated search must say so");
        let m = r
            .high_multiplicity
            .iter()
            .find(|m| m.motif == motif)
            .unwrap_or_else(|| panic!("the motif should be named; got {:?}", r.high_multiplicity));
        assert!(m.occurrences >= 39);
        assert!(
            !r.is_clean(),
            "a truncated report must never read as no repeats"
        );
    }

    // ------------------------------------------------------- the queries ----

    #[test]
    fn a_primer_inside_a_repeat_is_reported_as_ambiguous() {
        let motif = "TCCCTATCAGTGATAGAGA";
        let array = motif.repeat(9);
        let dna = linear(&format!("{}{}{}", Rng(32).dna(200), array, Rng(33).dna(200)));
        let r = analyse(&dna, &Params::default());

        // A core sitting in the middle of the array.
        let inside = 200 + 3 * motif.len();
        assert!(r.position_is_ambiguous(inside, 20));
        assert!(!r.hits_for(inside, 20).is_empty());

        // One in the unique flank, well clear of it.
        let outside = 60;
        assert!(
            !r.position_is_ambiguous(outside, 20),
            "unique flank should not be ambiguous: {:?}",
            r.hits_for(outside, 20)
        );
        assert!(r.hits_for(outside, 20).is_empty());
    }

    /// An inverted repeat is a structure problem, not a position-ambiguity
    /// problem: a primer in one arm still binds one place on its own strand.
    /// Treating it as ambiguous would block designs for no reason.
    #[test]
    fn an_inverted_repeat_alone_does_not_make_a_position_ambiguous() {
        let arm = "GGCATTACGTCAGCTAAC";
        let rc: String = linear(arm).reverse_complement().to_string_upper();
        let dna = linear(&format!(
            "{}{}{}{}{}",
            Rng(34).dna(200),
            arm,
            Rng(35).dna(60),
            rc,
            Rng(36).dna(200)
        ));
        let r = analyse(&dna, &Params::default());
        assert!(!r.inverted.is_empty(), "the repeat is there");
        assert!(
            !r.position_is_ambiguous(200, 18),
            "but a position in one arm is still uniquely addressable"
        );
        // It is still reported, so the primer search can see it.
        assert!(!r.hits_for(200, 18).is_empty());
    }

    // ------------------------------------------------- unique flank map ----

    #[test]
    fn the_nearest_unique_flank_is_found_outside_the_array() {
        let motif = "TCCCTATCAGTGATAGAGA";
        let array = motif.repeat(9);
        let dna = linear(&format!("{}{}{}", Rng(37).dna(300), array, Rng(38).dna(300)));
        let index = UniquenessIndex::build(&dna, 20);
        let region = Region::new(300, array.len());

        let flank = index
            .nearest_unique_flank(region, 200)
            .expect("both flanks are random, so one is unique");
        assert!(
            index.is_unique_at(flank.start) == Some(true),
            "the returned window must actually be unique"
        );
        assert!(
            !region.overlaps(dna.len(), flank.start, flank.window),
            "the flank must lie outside the array, got {flank:?}"
        );
        assert!(flank.distance <= 2, "a random flank is unique immediately: {flank:?}");
    }

    #[test]
    fn a_window_inside_a_repeat_is_not_unique() {
        let motif = "TCCCTATCAGTGATAGAGA";
        let dna = linear(&format!("{}{}{}", Rng(39).dna(300), motif.repeat(9), Rng(40).dna(300)));
        let index = UniquenessIndex::build(&dna, 20);
        assert_eq!(index.is_unique_at(300 + 2 * motif.len()), Some(false));
        assert_eq!(index.is_unique_at(100), Some(true));
    }

    /// A window with no unique neighbour within range must return None rather
    /// than the least-bad guess.
    #[test]
    fn no_unique_flank_within_range_returns_nothing() {
        let motif = "GGATCCTTAGCATGCTTAA";
        let dna = linear(&motif.repeat(40));
        let index = UniquenessIndex::build(&dna, 20);
        let region = Region::new(100, 200);
        assert_eq!(index.nearest_unique_flank(region, 300), None);
    }

    /// On a plasmid the flank search may have to cross the origin, which is
    /// the one case where the arithmetic can underflow.
    #[test]
    fn a_unique_flank_is_found_across_the_origin() {
        let motif = "TCCCTATCAGTGATAGAGA";
        // The array starts at base 5, so the only nearby upstream flank is on
        // the other side of the origin.
        let dna = circular(&format!("{}{}{}", Rng(58).dna(5), motif.repeat(9), Rng(59).dna(400)));
        let index = UniquenessIndex::build(&dna, 20);
        let region = Region::new(5, motif.len() * 9);
        let flank = index
            .nearest_unique_flank(region, 100)
            .expect("the downstream flank is random, so one exists");
        assert_eq!(index.is_unique_at(flank.start), Some(true));
        assert!(!region.overlaps(dna.len(), flank.start, flank.window));

        // And a window that wraps the origin can be judged at all.
        assert!(index.is_unique_at(dna.len() - 10).is_some());
    }

    /// The same molecule must give the same report every time.
    ///
    /// The pair search indexes seeds in a `HashMap`, and `RandomState` gives
    /// each map a different hash seed even inside one process, so an
    /// order-dependent search can come out differently on a second call. That
    /// is why `find_pairs` visits its buckets in key order.
    ///
    /// Honest limitation: this test was checked against the unsorted version
    /// and still passed, so it does not currently reach the one place order
    /// could matter -- two equal-length overlapping pairs competing to survive
    /// `keep_maximal`. Constructing a molecule that produces such a pair was
    /// not achieved; seeds inside one array all extend to the same maximal
    /// pair and dedupe to it. The sort is kept because order-independence
    /// should be structural rather than a property of the fixtures that happen
    /// to have been tried, and this test still guards reproducibility itself.
    #[test]
    fn the_report_is_reproducible() {
        let motif = "GGATCCTTAGCATGCTTAACG";
        let dna = circular(&format!(
            "{}{}{}{}{}",
            Rng(0x61).dna(300),
            motif.repeat(4),
            Rng(0x62).dna(200),
            motif.repeat(3),
            Rng(0x63).dna(300)
        ));
        let p = Params::default();
        let first = analyse(&dna, &p);
        assert!(!first.direct.is_empty(), "the fixture must be repeat-dense");
        for round in 1..8 {
            assert_eq!(
                analyse(&dna, &p),
                first,
                "call {round} differed from the first"
            );
        }

        // And the same for the uniqueness index it feeds.
        let a = UniquenessIndex::build(&dna, 20);
        let b = UniquenessIndex::build(&dna, 20);
        for pos in (0..dna.len()).step_by(37) {
            assert_eq!(a.is_unique_at(pos), b.is_unique_at(pos), "position {pos}");
        }
    }

    /// The pair search is seeded rather than all-against-all, and this is the
    /// test that would catch it turning quadratic: a 20 kb plasmid is the top
    /// of the range PRD section 11 names, and it must stay quick.
    #[test]
    fn a_twenty_kilobase_plasmid_analyses_without_blowing_up() {
        let dna = circular(&Rng(60).dna(20_000));
        let r = analyse(&dna, &Params::default());
        assert_eq!(r.length, 20_000);
        assert!(!r.truncated);
        assert!(
            r.direct.is_empty(),
            "random sequence of this length still carries no 15 bp repeat: {:?}",
            r.direct
        );
        // The index over the same molecule is what the primer search consults.
        let index = UniquenessIndex::build(&dna, 20);
        assert_eq!(index.is_unique_at(10_000), Some(true));
    }

    /// A highly repetitive molecule must analyse quickly.
    ///
    /// The 20 kb test above is *random*, which produces almost no pairs, so it
    /// said nothing about the case that actually mattered. A 41-copy tandem
    /// array of a 36 bp unit has many distinct seeds, each under the
    /// per-seed cap, and together they produced tens of thousands of pairs;
    /// `keep_maximal` compares every pair with every other, and `overlaps`
    /// built a hash set of positions per comparison. The analysis took
    /// minutes. Both are fixed, and this is the test that holds them fixed.
    #[test]
    fn a_highly_repetitive_molecule_analyses_quickly() {
        let unit = "GCAGCAGCGGCTAGCAGTTCCTCGACAACGACTACC"; // 36 bp
        let dna = linear(&unit.repeat(41)); // 1,476 bp, every 15-mer 41 times
        let started = std::time::Instant::now();
        let r = analyse(&dna, &Params::default());
        let elapsed = started.elapsed();

        assert!(
            elapsed.as_millis() < 4000,
            "a 1.5 kb 41-copy array took {elapsed:?} in a debug build; it used to \
             take minutes, and anything near that makes the browser unusable"
        );
        // It still finds the array, and says the pair search was cut short.
        let array = r
            .tandems
            .iter()
            .find(|x| x.motif_len == unit.len())
            .unwrap_or_else(|| panic!("the array should be found: {:?}", r.tandems));
        assert_eq!(array.whole_copies(), 41);
        assert!(!r.is_clean());

        // And the same molecule inside a plasmid, where the origin is in play.
        let circular_dna = circular(&format!("{}{}", Rng(0x64).dna(400), unit.repeat(41)));
        let started = std::time::Instant::now();
        let r = analyse(&circular_dna, &Params::default());
        assert!(
            started.elapsed().as_millis() < 4000,
            "circular took {:?}",
            started.elapsed()
        );
        assert!(r.tandems.iter().any(|x| x.motif_len == unit.len()));
    }

    /// The pair cap bounds the work, and a capped report says it is a lower
    /// bound rather than reading as complete.
    #[test]
    fn the_pair_cap_is_honoured_and_declared() {
        let unit = "GCAGCAGCGGCTAGCAGTTCCTCGACAACGACTACC";
        let dna = linear(&unit.repeat(41));
        let p = Params {
            max_pairs: 64,
            max_seed_occurrences: 4096,
            ..Params::default()
        };
        let r = analyse(&dna, &p);
        assert!(r.direct.len() <= 64, "{} pairs", r.direct.len());
        assert!(r.truncated, "a capped search must say so");
        assert!(!r.is_clean());
    }

    #[test]
    fn region_overlap_is_correct_including_across_the_origin() {
        let n = 100;
        // Plain, non-wrapping cases.
        assert!(Region::new(10, 10).overlaps(n, 15, 10));
        assert!(Region::new(10, 10).overlaps(n, 5, 10));
        assert!(Region::new(10, 10).overlaps(n, 19, 1));
        assert!(!Region::new(10, 10).overlaps(n, 20, 10));
        assert!(!Region::new(20, 10).overlaps(n, 10, 10));
        // Touching but not overlapping, at both ends.
        assert!(!Region::new(10, 10).overlaps(n, 0, 10));

        // A region that wraps the origin overlaps things at both ends.
        let wrapping = Region::new(95, 10); // 95..100 and 0..5
        assert!(wrapping.overlaps(n, 97, 2));
        assert!(wrapping.overlaps(n, 0, 2));
        assert!(wrapping.overlaps(n, 4, 1));
        assert!(!wrapping.overlaps(n, 50, 10));
        assert!(!wrapping.overlaps(n, 5, 10));

        // And symmetry: overlap is a relation, so it cannot depend on which
        // side is asked.
        for (a, la, b, lb) in [
            (10usize, 10usize, 15usize, 10usize),
            (95, 10, 2, 5),
            (0, 1, 99, 2),
            (30, 5, 40, 5),
        ] {
            assert_eq!(
                Region::new(a, la).overlaps(n, b, lb),
                Region::new(b, lb).overlaps(n, a, la),
                "{a}+{la} vs {b}+{lb}"
            );
        }

        // Zero-length never overlaps.
        assert!(!Region::new(10, 0).overlaps(n, 10, 5));
        assert!(!Region::new(10, 5).overlaps(n, 10, 0));
    }

    #[test]
    fn uniqueness_counts_both_strands() {
        // A 20 bp window and its reverse complement elsewhere: unique on the
        // plus strand, not unique as a binding site.
        let w = "GGCATTACGTCAGCTAACGT"; // 20 bp
        let rc: String = linear(w).reverse_complement().to_string_upper();
        let dna = linear(&format!("{}{}{}{}{}", Rng(41).dna(200), w, Rng(42).dna(300), rc, Rng(43).dna(200)));
        let index = UniquenessIndex::build(&dna, 20);
        assert_eq!(
            index.is_unique_at(200),
            Some(false),
            "a reverse-complement copy is a second binding site"
        );
    }

    // ------------------------------------------------------ misassembly ----

    #[test]
    fn a_junction_overlap_that_matches_elsewhere_produces_an_edge() {
        let overlap = "GGACTTCAGTACCGACTTA"; // 19 bp
        let dna = circular(&format!(
            "{}{}{}{}{}",
            Rng(44).dna(300),
            overlap,
            Rng(45).dna(400),
            overlap,
            Rng(46).dna(300)
        ));
        let edges = misassembly_edges(&bases(overlap), &dna, Some(300), 0);
        let exact: Vec<&MisassemblyEdge> = edges.iter().filter(|e| e.exact).collect();
        assert_eq!(
            exact.len(),
            1,
            "the intended site is excluded, the other copy is not: {edges:?}"
        );
        assert_eq!(exact[0].start, 300 + overlap.len() + 400);
        assert_eq!(exact[0].strand, Strand::Plus);
    }

    #[test]
    fn an_overlap_unique_to_its_junction_has_no_edges() {
        let overlap = "GGACTTCAGTACCGACTTA";
        let dna = circular(&format!("{}{}{}", Rng(47).dna(400), overlap, Rng(48).dna(400)));
        let edges = misassembly_edges(&bases(overlap), &dna, Some(400), 0);
        assert!(edges.is_empty(), "nowhere else to go: {edges:?}");
    }

    /// The reverse-complement site matters: it is how an insert goes in
    /// backwards.
    #[test]
    fn a_reverse_complement_site_is_an_edge_too() {
        let overlap = "GGACTTCAGTACCGACTTA";
        let rc: String = linear(overlap).reverse_complement().to_string_upper();
        let dna = circular(&format!("{}{}{}{}{}", Rng(49).dna(300), overlap, Rng(50).dna(400), rc, Rng(51).dna(300)));
        let edges = misassembly_edges(&bases(overlap), &dna, Some(300), 0);
        let minus: Vec<&MisassemblyEdge> =
            edges.iter().filter(|e| e.strand == Strand::Minus && e.exact).collect();
        assert_eq!(minus.len(), 1, "the flipped site should appear: {edges:?}");
        assert_eq!(minus[0].start, 300 + overlap.len() + 400);
    }

    /// A one-base-different site is a real risk at an assembly junction, so a
    /// mismatch budget finds it, and it is marked as not exact.
    #[test]
    fn a_near_match_site_is_found_when_mismatches_are_allowed() {
        let overlap = "GGACTTCAGTACCGACTTA";
        let mut spoiled = overlap.to_string();
        spoiled.replace_range(9..10, "G");
        assert_ne!(spoiled, overlap);
        let dna = circular(&format!(
            "{}{}{}{}{}",
            Rng(52).dna(300),
            overlap,
            Rng(53).dna(400),
            spoiled,
            Rng(54).dna(300)
        ));
        let strict = misassembly_edges(&bases(overlap), &dna, Some(300), 0);
        assert!(
            strict.iter().all(|e| !e.exact),
            "there is no second exact site: {strict:?}"
        );
        let lenient = misassembly_edges(&bases(overlap), &dna, Some(300), 1);
        let near = lenient
            .iter()
            .find(|e| e.start == 300 + overlap.len() + 400)
            .expect("the one-base-different site should be found with a budget of 1");
        assert!(!near.exact);
        assert_eq!(near.matched, overlap.len() - 1);
    }

    /// An overlap wrapping the origin is still the same overlap.
    #[test]
    fn an_edge_across_the_origin_is_found() {
        let overlap = "GGACTTCAGTACCGACTTA";
        let dna = circular(&format!(
            "{}{}{}{}",
            &overlap[10..],
            Rng(55).dna(600),
            overlap,
            &overlap[..10]
        ));
        let edges = misassembly_edges(&bases(overlap), &dna, None, 0);
        assert_eq!(
            edges.iter().filter(|e| e.exact && e.strand == Strand::Plus).count(),
            2,
            "both the internal copy and the wrapping one: {edges:?}"
        );
    }

    // ------------------------------------------------------- edge cases ----

    #[test]
    fn an_empty_or_tiny_molecule_is_handled() {
        // `Dna::parse` rejects an empty string, so the empty case is built
        // directly: the analyser still has to cope with it, because a caller
        // may hold an empty molecule without having parsed one.
        let empty = Dna::new(Vec::new(), Topology::Linear);
        let r = analyse(&empty, &Params::default());
        assert_eq!(r.length, 0);
        assert!(r.is_clean());
        assert!(!r.position_is_ambiguous(0, 0));
        assert!(UniquenessIndex::build(&empty, 20).is_unique_at(0).is_none());
        assert!(misassembly_edges(&bases("ACGT"), &empty, None, 0).is_empty());

        for text in ["A", "ACGT", "ACGTACGTACGT"] {
            let dna = linear(text);
            let r = analyse(&dna, &Params::default());
            assert_eq!(r.length, text.len());
            assert!(r.direct.is_empty() && r.inverted.is_empty());
        }
    }

    /// A stretch of N must not register as a repeat of itself.
    #[test]
    fn ambiguity_codes_do_not_create_repeats() {
        let dna = linear(&format!("{}{}{}", Rng(56).dna(100), "N".repeat(60), Rng(57).dna(100)));
        let r = analyse(&dna, &Params::default());
        assert!(
            r.homopolymers.iter().all(|h| h.base != 'N'),
            "N is not a base to run: {:?}",
            r.homopolymers
        );
        assert!(
            r.tandems.iter().all(|t| !t.region.overlaps(dna.len(), 100, 60)),
            "a run of N is not a tandem repeat: {:?}",
            r.tandems
        );
        assert!(r.direct.is_empty());
    }
}


#[cfg(test)]
mod subsumption_tests {
    use super::*;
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

    fn circular(text: &str) -> Dna {
        Dna::parse(text, Topology::Circular).unwrap()
    }

    fn linear(text: &str) -> Dna {
        Dna::parse(text, Topology::Linear).unwrap()
    }

    /// One array is one finding.
    ///
    /// A tandem array of period P contains a pair of copies at P, 2P, 3P and
    /// so on, so a 9-copy array produced seven separate "direct repeat"
    /// entries that all described the same array and buried the finding that
    /// mattered: a duplicated 240 bp domain elsewhere in the plasmid.
    #[test]
    fn a_tandem_array_is_one_finding_not_one_per_period_multiple() {
        let motif = "TCCCTATCAGTGATAGAGA"; // 19 bp
        let domain = Rng(0x91).dna(240);
        let dna = circular(&format!(
            "{}{}{}{}{}{}{}",
            Rng(0x92).dna(300),
            motif.repeat(9),
            Rng(0x93).dna(200),
            domain,
            Rng(0x94).dna(300),
            domain,
            Rng(0x95).dna(400)
        ));
        let r = analyse(&dna, &Params::default());

        let arrays: Vec<&TandemRepeat> =
            r.tandems.iter().filter(|t| t.motif_len == 19).collect();
        assert_eq!(arrays.len(), 1, "one array, not one per multiple: {arrays:?}");
        assert_eq!(arrays[0].whole_copies(), 9);

        // The duplicated domain is the only direct pair left, and it is now
        // the first thing a reader sees rather than the eighth.
        assert_eq!(
            r.direct.len(),
            1,
            "only the duplicated domain should remain: {:?}",
            r.direct
        );
        assert_eq!(r.direct[0].len, 240);

        // The array still answers for junction safety, which is what the
        // dropped pairs were carrying.
        let inside = 300 + 3 * motif.len();
        assert!(!r.hits_for(inside, 20).is_empty());
        assert!(r.position_is_ambiguous(inside, 20));
    }

    /// A run of one base matches at every period, so it has to be reported
    /// once, as a homopolymer, and not again as a period-2, 3, 5 and 7 array.
    #[test]
    fn a_single_base_run_is_reported_once() {
        let dna = circular(&format!(
            "{}{}{}",
            Rng(0x96).dna(300),
            "A".repeat(14),
            Rng(0x97).dna(300)
        ));
        let r = analyse(&dna, &Params::default());

        let runs: Vec<&Homopolymer> = r.homopolymers.iter().filter(|h| h.run >= 14).collect();
        assert_eq!(runs.len(), 1, "{runs:?}");
        assert_eq!(runs[0].base, 'A');

        let n = dna.len();
        let overlapping: Vec<&TandemRepeat> = r
            .tandems
            .iter()
            .filter(|t| t.region.overlaps(n, 300, 14))
            .collect();
        assert!(
            overlapping.is_empty(),
            "the run must not appear as a tandem array as well: {overlapping:?}"
        );
    }

    /// The dedup must not swallow a genuinely different array that merely
    /// touches another. This is why coverage replaced divisibility rather than
    /// being dropped altogether.
    #[test]
    fn two_adjacent_but_different_arrays_are_both_kept() {
        let a = "AT".repeat(20); // period 2, 40 bp
        let b = "GGCTA".repeat(10); // period 5, 50 bp
        let dna = linear(&format!("{}{}{}{}", Rng(0x98).dna(200), a, b, Rng(0x99).dna(200)));
        let r = analyse(&dna, &Params::default());

        assert!(
            r.tandems.iter().any(|t| t.motif_len == 2 && t.region.len >= 40),
            "the AT array should survive: {:?}",
            r.tandems
        );
        assert!(
            r.tandems.iter().any(|t| t.motif_len == 5 && t.region.len >= 50),
            "and so should the GGCTA array next to it: {:?}",
            r.tandems
        );
    }

    /// A duplicated domain inside an array is still its own finding: the
    /// subsumption rule must require *both* copies to be in one array.
    #[test]
    fn a_pair_with_only_one_copy_inside_an_array_is_kept() {
        let motif = "TCCCTATCAGTGATAGAGA";
        let array = motif.repeat(9);
        // A 60 bp segment that appears both inside the array region and far
        // away from it.
        let shared = format!("{}{}", &array[0..30], Rng(0x9A).dna(30));
        let dna = linear(&format!(
            "{}{}{}{}{}",
            Rng(0x9B).dna(300),
            array,
            Rng(0x9C).dna(300),
            shared,
            Rng(0x9D).dna(300)
        ));
        let r = analyse(&dna, &Params::default());
        assert!(
            r.direct.iter().any(|p| p.len >= 30),
            "a copy shared between the array and elsewhere must still be \
             reported: {:?}",
            r.direct
        );
    }
}
