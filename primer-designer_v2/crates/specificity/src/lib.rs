//! Primer binding-site search and exhaustive PCR product enumeration.
//!
//! This crate exists to satisfy one rule from PRD sections 6 and 7: competing
//! products are **never hidden**. A primer pair with a single intended amplicon
//! may still produce shorter or longer off-target bands, and in a repeat-rich
//! plasmid it usually does. Everything found is reported with its risk
//! attributes so the caller can rank, warn or block, rather than being filtered
//! down to a single answer here.
//!
//! ## Coordinate convention
//!
//! All coordinates are 0-based half-open **plus-strand** positions.
//!
//! A hit records the footprint the primer covers on the plus strand, plus which
//! strand the primer anneals to:
//!
//! - [`Strand::Plus`] means the primer acts as a **forward** primer. Its core
//!   equals the plus-strand text, its 3' end sits at `end - 1`, and synthesis
//!   runs toward increasing coordinates.
//! - [`Strand::Minus`] means it acts as a **reverse** primer. Its core is the
//!   reverse complement of the plus-strand text, its 3' end sits at `start`,
//!   and synthesis runs toward decreasing coordinates.
//!
//! So a forward hit `F` and a reverse hit `R` amplify `[F.start, R.end)` when
//! their 3' ends face each other. On a circular template the same pair also
//! amplifies the complementary arc the other way around the molecule; inverse
//! PCR is exactly that product, so both are enumerated.

#![forbid(unsafe_code)]

use dna_core::{Dna, Nuc, Strand, Topology};

/// How permissive the binding search is.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub struct SearchParams {
    /// Maximum total mismatches anywhere in the core.
    pub max_mismatches: usize,
    /// Number of 3'-terminal bases that must match exactly.
    ///
    /// A mismatch within a few bases of the 3' end usually prevents extension
    /// outright, so sites failing this are not productive priming sites and
    /// are excluded rather than reported as low-risk noise.
    pub require_three_prime_exact: usize,
}

impl Default for SearchParams {
    fn default() -> SearchParams {
        SearchParams {
            max_mismatches: 3,
            require_three_prime_exact: 5,
        }
    }
}

impl SearchParams {
    /// Only perfect matches. Used for the intended-binding model, which PRD
    /// section 9 requires to be exact: a primer whose own target site needs a
    /// mismatch to be explained is a hard fail, not a warning.
    pub fn exact() -> SearchParams {
        SearchParams {
            max_mismatches: 0,
            require_three_prime_exact: 0,
        }
    }
}

/// One place a primer core can anneal.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Hit {
    /// Plus-strand footprint start, 0-based.
    pub start: usize,
    /// Plus-strand footprint end, half-open. For a circular template this may
    /// exceed the molecule length, meaning the site crosses the origin.
    pub end: usize,
    /// Which role the primer plays here; see the module-level convention.
    pub strand: Strand,
    pub mismatches: usize,
    /// Length of the exactly-matching run at the primer's 3' end.
    pub three_prime_exact: usize,
    /// Positions where template or primer ambiguity made the comparison
    /// inconclusive. A hit with any of these is not an exact match even when
    /// `mismatches` is zero.
    pub ambiguous: usize,
}

impl Hit {
    pub fn len(&self) -> usize {
        self.end - self.start
    }

    pub fn is_empty(&self) -> bool {
        self.start == self.end
    }

    pub fn spans_origin(&self, template_len: usize) -> bool {
        self.end > template_len
    }

    /// A perfect, unambiguous match.
    pub fn is_exact(&self) -> bool {
        self.mismatches == 0 && self.ambiguous == 0
    }

    /// Plus-strand position of the base at the primer's 3' end, from which
    /// extension proceeds.
    pub fn three_prime_position(&self, template_len: usize) -> usize {
        match self.strand {
            Strand::Plus => {
                let p = self.end - 1;
                if template_len > 0 {
                    p % template_len
                } else {
                    p
                }
            }
            Strand::Minus => self.start,
        }
    }
}

/// Finds every site where `core` can anneal, on both strands.
///
/// `core` is the 3' template-binding region given 5'->3'; a 5' tail must be
/// stripped by the caller, since a tail does not anneal in cycle 1.
///
/// The scan is exhaustive rather than seed-indexed. At the sizes this tool
/// handles (PRD T36 allows a 100 kb plasmid) a direct comparison is a few
/// million base checks, which is far cheaper than the risk of a heuristic
/// index silently missing a site.
pub fn find_hits(core: &[Nuc], template: &Dna, p: &SearchParams) -> Vec<Hit> {
    let mut hits = Vec::new();
    if core.is_empty() || template.is_empty() {
        return hits;
    }
    let n = template.len();
    let m = core.len();
    if m > n {
        return hits;
    }

    // Reverse-strand search uses the primer's complement read in reverse, so
    // one scan direction serves both strands.
    let rev_core: Vec<Nuc> = core.iter().rev().map(|b| b.complement()).collect();

    // A linear template cannot host a site that runs off its end.
    let last_start = match template.topology() {
        Topology::Circular => n - 1,
        Topology::Linear => n - m,
    };

    for start in 0..=last_start {
        let Some(window) = template.slice(start, m) else {
            continue;
        };
        // Forward orientation: the core matches the plus strand as written, and
        // its 3' end is the last base of the window.
        if let Some((mismatches, ambiguous, tp_exact)) = score(core, &window, true, p) {
            hits.push(Hit {
                start,
                end: start + m,
                strand: Strand::Plus,
                mismatches,
                three_prime_exact: tp_exact,
                ambiguous,
            });
        }
        // Reverse orientation: the core is the reverse complement of the
        // window, so its 3' end lines up with the window's first base.
        if let Some((mismatches, ambiguous, tp_exact)) = score(&rev_core, &window, false, p) {
            hits.push(Hit {
                start,
                end: start + m,
                strand: Strand::Minus,
                mismatches,
                three_prime_exact: tp_exact,
                ambiguous,
            });
        }
    }
    hits
}

/// Compares an oriented core against a template window.
///
/// `three_prime_at_end` says where the primer's 3' terminus lies within the
/// window: at the last position for a forward primer, at the first for a
/// reverse one. Returns `None` when the site fails the search parameters.
fn score(
    oriented: &[Nuc],
    window: &[Nuc],
    three_prime_at_end: bool,
    p: &SearchParams,
) -> Option<(usize, usize, usize)> {
    debug_assert_eq!(oriented.len(), window.len());
    let m = oriented.len();
    let mut mismatches = 0;
    let mut ambiguous = 0;

    for i in 0..m {
        let (a, b) = (oriented[i], window[i]);
        if a.is_definite() && b.is_definite() {
            if a != b {
                mismatches += 1;
                if mismatches > p.max_mismatches {
                    return None;
                }
            }
        } else if a.could_equal(b) {
            // Compatible but not provably identical: not a mismatch, but this
            // site cannot be called exact.
            ambiguous += 1;
        } else {
            mismatches += 1;
            if mismatches > p.max_mismatches {
                return None;
            }
        }
    }

    // Exact run measured inward from the primer's 3' terminus.
    let mut tp_exact = 0;
    for k in 0..m {
        let i = if three_prime_at_end { m - 1 - k } else { k };
        let (a, b) = (oriented[i], window[i]);
        if a.is_definite() && b.is_definite() && a == b {
            tp_exact += 1;
        } else {
            break;
        }
    }
    if tp_exact < p.require_three_prime_exact {
        return None;
    }

    Some((mismatches, ambiguous, tp_exact))
}

/// A PCR product that a primer pair could generate.
#[derive(Clone, PartialEq, Eq, Debug)]
pub struct Product {
    /// Plus-strand start of the amplicon, 0-based.
    pub start: usize,
    /// Amplicon length in bp, counting only template-derived bases. A 5' tail
    /// adds to the observed product from cycle 2 onward and is added by the
    /// caller, which knows each primer's tail.
    pub template_bp: usize,
    /// Index into the forward-hit list this product used.
    pub forward_hit: usize,
    /// Index into the reverse-hit list this product used.
    pub reverse_hit: usize,
    /// True when the amplicon runs through the origin of a circular template.
    pub spans_origin: bool,
    pub forward_mismatches: usize,
    pub reverse_mismatches: usize,
}

impl Product {
    /// Total mismatches across both primers. Zero means both primers bind
    /// their sites perfectly, which is the most likely product to appear.
    pub fn total_mismatches(&self) -> usize {
        self.forward_mismatches + self.reverse_mismatches
    }
}

/// Enumerates every amplicon the given hits could produce.
///
/// Pass the same hit list as both arguments to find products a single primer
/// makes with itself, which is a real failure mode when a primer has sites on
/// both strands.
///
/// Each (forward, reverse) pair yields **at most one** product. A forward
/// primer extends only toward increasing coordinates and a reverse primer only
/// toward decreasing ones; neither can choose a direction. So the amplicon is
/// the single arc running rightward from the forward primer's 5' end to the
/// reverse primer's 5' end:
///
/// - On a **linear** template that arc exists only when the forward site lies
///   upstream of the reverse site. A divergent pair makes nothing.
/// - On a **circular** template the arc always exists, wrapping the origin when
///   the pair is divergent. That wrap product is precisely inverse PCR.
///
/// A pair whose footprints overlap has no well-defined amplicon and is skipped,
/// so the result never contains a product shorter than its own two primers.
pub fn enumerate_products(
    forward: &[Hit],
    reverse: &[Hit],
    template: &Dna,
    max_bp: usize,
) -> Vec<Product> {
    let n = template.len();
    let circular = template.topology() == Topology::Circular;
    let mut out = Vec::new();
    if n == 0 {
        return out;
    }

    for (fi, f) in forward.iter().enumerate() {
        if f.strand != Strand::Plus {
            continue;
        }
        for (ri, r) in reverse.iter().enumerate() {
            if r.strand != Strand::Minus {
                continue;
            }
            // Amplicon runs from the forward primer's 5' base to the reverse
            // primer's 5' base, inclusive of both footprints.
            let bp = if circular {
                let f5 = f.start % n;
                let r5 = (r.end - 1) % n;
                (r5 + n - f5) % n + 1
            } else {
                if r.end <= f.start {
                    // Divergent on a linear template: nothing to amplify.
                    continue;
                }
                r.end - f.start
            };

            // The amplicon must contain both primer footprints end to end. A
            // shorter span means the sites overlap and the primers have passed
            // each other, which is not a productive geometry.
            if bp < f.len() + r.len() || bp > max_bp {
                continue;
            }

            out.push(Product {
                start: f.start % n,
                template_bp: bp,
                forward_hit: fi,
                reverse_hit: ri,
                spans_origin: f.start % n + bp > n,
                forward_mismatches: f.mismatches,
                reverse_mismatches: r.mismatches,
            });
        }
    }
    out.sort_by_key(|p| (p.template_bp, p.start, p.forward_hit, p.reverse_hit));
    out
}

/// Splits a hit list into the forward and reverse subsets, which is what
/// [`enumerate_products`] consumes.
pub fn split_by_strand(hits: &[Hit]) -> (Vec<Hit>, Vec<Hit>) {
    let fwd = hits.iter().filter(|h| h.strand == Strand::Plus).cloned().collect();
    let rev = hits.iter().filter(|h| h.strand == Strand::Minus).cloned().collect();
    (fwd, rev)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lin(s: &str) -> Dna {
        Dna::parse(s, Topology::Linear).unwrap()
    }

    fn circ(s: &str) -> Dna {
        Dna::parse(s, Topology::Circular).unwrap()
    }

    fn core(s: &str) -> Vec<Nuc> {
        lin(s).bases().to_vec()
    }

    /// A unique site is found once, on the correct strand, with the expected
    /// footprint.
    #[test]
    fn finds_a_unique_forward_site() {
        //            0         1         2
        //            0123456789012345678901234
        let t = lin("TTTTTATGCGTACGTTGACCTTTTT");
        let hits = find_hits(&core("ATGCGTACGT"), &t, &SearchParams::exact());
        assert_eq!(hits.len(), 1, "{hits:?}");
        let h = &hits[0];
        assert_eq!((h.start, h.end), (5, 15));
        assert_eq!(h.strand, Strand::Plus);
        assert!(h.is_exact());
        assert_eq!(h.three_prime_exact, 10);
        // Forward primer extends from the last base of its footprint.
        assert_eq!(h.three_prime_position(t.len()), 14);
    }

    /// The reverse complement of a site is found as a reverse primer over the
    /// same plus-strand footprint, with its 3' end at the footprint start.
    #[test]
    fn finds_the_reverse_complement_site_as_a_minus_hit() {
        let t = lin("TTTTTATGCGTACGTTGACCTTTTT");
        let rc = core("ACGTACGCAT"); // revcomp of ATGCGTACGT
        let hits = find_hits(&rc, &t, &SearchParams::exact());
        assert_eq!(hits.len(), 1, "{hits:?}");
        let h = &hits[0];
        assert_eq!((h.start, h.end), (5, 15));
        assert_eq!(h.strand, Strand::Minus);
        assert!(h.is_exact());
        // Reverse primer extends leftward from the footprint start.
        assert_eq!(h.three_prime_position(t.len()), 5);
    }

    /// T18: two copies of an identical region must both be reported. Silently
    /// returning the first is the failure mode this crate exists to prevent.
    #[test]
    fn reports_every_copy_of_a_repeated_site() {
        let unit = "ATGCGTACGT";
        let t = lin(&format!("AAAA{unit}CCCC{unit}GGGG{unit}TTTT"));
        let hits = find_hits(&core(unit), &t, &SearchParams::exact());
        let starts: Vec<usize> = hits.iter().map(|h| h.start).collect();
        assert_eq!(starts, vec![4, 18, 32], "all three copies: {hits:?}");
        assert!(hits.iter().all(|h| h.strand == Strand::Plus && h.is_exact()));
    }

    /// A site crossing the origin of a circular plasmid is a real binding site
    /// and must be found; on a linear molecule the same text is not a site.
    #[test]
    fn finds_origin_crossing_site_only_when_circular() {
        // The last 5 and first 5 bases together spell the primer.
        let t = circ("CGTACGTTTTTTTTTTATGCG");
        let hits = find_hits(&core("ATGCGCGTACGT"), &t, &SearchParams::exact());
        assert_eq!(hits.len(), 1, "{hits:?}");
        let h = &hits[0];
        assert_eq!(h.start, 16);
        assert!(h.spans_origin(t.len()), "{h:?}");
        assert_eq!(h.end, 28);

        let linear = lin("CGTACGTTTTTTTTTTATGCG");
        assert!(
            find_hits(&core("ATGCGCGTACGT"), &linear, &SearchParams::exact()).is_empty(),
            "a linear molecule has no site across its ends"
        );
    }

    /// Mismatches are counted, and a site is rejected once it exceeds the
    /// allowance.
    #[test]
    fn counts_mismatches_and_enforces_the_allowance() {
        let t = lin("TTTTTATGCGTACGTTGACCTTTTT");
        // One substitution in the middle of the core.
        let one_off = core("ATGCGAACGT");
        let p1 = SearchParams { max_mismatches: 1, require_three_prime_exact: 0 };
        let hits = find_hits(&one_off, &t, &p1);
        assert_eq!(hits.len(), 1);
        assert_eq!(hits[0].mismatches, 1);
        assert!(!hits[0].is_exact());

        let p0 = SearchParams { max_mismatches: 0, require_three_prime_exact: 0 };
        assert!(find_hits(&one_off, &t, &p0).is_empty(), "exact search must reject it");
    }

    /// A mismatch at the 3' terminus blocks extension, so such a site is not a
    /// productive priming site and must be filtered out, while the same
    /// mismatch further 5' is kept and reported.
    #[test]
    fn three_prime_mismatch_disqualifies_a_site() {
        let t = lin("TTTTTATGCGTACGTTGACCTTTTT");
        let p = SearchParams { max_mismatches: 2, require_three_prime_exact: 5 };

        // Last base wrong: ATGCGTACG|A instead of ...T
        assert!(
            find_hits(&core("ATGCGTACGA"), &t, &p).is_empty(),
            "3'-terminal mismatch must disqualify"
        );
        // Fourth base from the 3' end wrong: inside the required-exact window.
        assert!(find_hits(&core("ATGCGTCCGT"), &t, &p).is_empty());
        // Mismatch at the 5' end: tolerated, and the 3' exact run is reported.
        let hits = find_hits(&core("CTGCGTACGT"), &t, &p);
        assert_eq!(hits.len(), 1, "{hits:?}");
        assert_eq!(hits[0].mismatches, 1);
        assert_eq!(hits[0].three_prime_exact, 9);
    }

    /// T33: an ambiguous base is neither a match nor a mismatch. It must mark
    /// the hit inexact so nothing downstream treats it as a verified site.
    #[test]
    fn ambiguity_is_tracked_separately_from_mismatches() {
        let t = lin("TTTTTATGCNTACGTTGACCTTTTT");
        let hits = find_hits(&core("ATGCGTACGT"), &t, &SearchParams::exact());
        assert_eq!(hits.len(), 1, "N is compatible with G: {hits:?}");
        let h = &hits[0];
        assert_eq!(h.mismatches, 0);
        assert_eq!(h.ambiguous, 1);
        assert!(!h.is_exact(), "an ambiguous position cannot be an exact match");
    }

    /// The basic amplicon: forward at low coordinates, reverse at high ones.
    #[test]
    fn enumerates_the_intended_amplicon() {
        let t = lin("AAAAAGGTTCCAAGCTTTTTTTTTTTTTTTGGATCCAAGTGCTTTTT");
        let fwd = find_hits(&core("GGTTCCAAGC"), &t, &SearchParams::exact());
        let rev_core: Vec<Nuc> = core("GGATCCAAGTGC")
            .iter()
            .rev()
            .map(|b| b.complement())
            .collect();
        let rev = find_hits(&rev_core, &t, &SearchParams::exact());
        assert_eq!(fwd.len(), 1);
        assert_eq!(rev.len(), 1);
        assert_eq!(fwd[0].strand, Strand::Plus);
        assert_eq!(rev[0].strand, Strand::Minus);

        let products = enumerate_products(&fwd, &rev, &t, 10_000);
        assert_eq!(products.len(), 1, "{products:?}");
        let p = &products[0];
        // Amplicon spans from the forward footprint start to the reverse
        // footprint end, inclusive of both primer sites.
        assert_eq!(p.start, fwd[0].start);
        assert_eq!(p.template_bp, rev[0].end - fwd[0].start);
        assert_eq!(p.total_mismatches(), 0);
        assert!(!p.spans_origin);
    }

    /// Primers pointing away from each other make nothing. A tool that
    /// reported a product here would invent a band that cannot exist.
    #[test]
    fn divergent_primers_make_no_linear_product() {
        let t = lin("AAAAAGGATCCAAGTGCTTTTTTTTTTGGTTCCAAGCTTTTT");
        // Reverse site placed before the forward site.
        let rev_core: Vec<Nuc> = core("GGATCCAAGTGC")
            .iter()
            .rev()
            .map(|b| b.complement())
            .collect();
        let rev = find_hits(&rev_core, &t, &SearchParams::exact());
        let fwd = find_hits(&core("GGTTCCAAGC"), &t, &SearchParams::exact());
        assert_eq!(fwd.len(), 1);
        assert_eq!(rev.len(), 1);
        assert!(rev[0].end <= fwd[0].start, "reverse site is upstream");

        let products = enumerate_products(&fwd, &rev, &t, 10_000);
        assert!(products.is_empty(), "no linear product possible: {products:?}");
    }

    /// On a circular template the same divergent pair *does* amplify, going the
    /// other way around. This is inverse PCR, and missing it would make the
    /// whole Inverse PCR mode impossible.
    #[test]
    fn divergent_primers_amplify_around_a_circular_template() {
        let s = "AAAAAGGATCCAAGTGCTTTTTTTTTTGGTTCCAAGCTTTTT";
        let t = circ(s);
        let rev_core: Vec<Nuc> = core("GGATCCAAGTGC")
            .iter()
            .rev()
            .map(|b| b.complement())
            .collect();
        let rev = find_hits(&rev_core, &t, &SearchParams::exact());
        let fwd = find_hits(&core("GGTTCCAAGC"), &t, &SearchParams::exact());

        let products = enumerate_products(&fwd, &rev, &t, 10_000);
        assert_eq!(products.len(), 1, "exactly the wrap-around product: {products:?}");
        let p = &products[0];
        assert!(p.spans_origin);
        // Running from the forward footprint, through the origin, to the
        // reverse footprint end.
        let expected = t.len() + rev[0].end - fwd[0].start;
        assert_eq!(p.template_bp, expected, "{p:?}");
    }

    /// A convergent pair on a circular template gives the same single product
    /// as on a linear one. The primers cannot reach around the other way,
    /// because a forward primer only ever extends toward higher coordinates.
    #[test]
    fn convergent_pair_on_a_plasmid_gives_one_product_like_the_linear_case() {
        let s = "AAAAAGGTTCCAAGCTTTTTTTTTTTTTTTGGATCCAAGTGCTTTTT";
        let rev_core: Vec<Nuc> = core("GGATCCAAGTGC")
            .iter()
            .rev()
            .map(|b| b.complement())
            .collect();

        let t = circ(s);
        let fwd = find_hits(&core("GGTTCCAAGC"), &t, &SearchParams::exact());
        let rev = find_hits(&rev_core, &t, &SearchParams::exact());
        let products = enumerate_products(&fwd, &rev, &t, 10_000);
        assert_eq!(products.len(), 1, "one arc only: {products:?}");
        assert_eq!(products[0].template_bp, rev[0].end - fwd[0].start);
        assert!(!products[0].spans_origin);

        // Identical result on the linear molecule.
        let lt = lin(s);
        let lf = find_hits(&core("GGTTCCAAGC"), &lt, &SearchParams::exact());
        let lr = find_hits(&rev_core, &lt, &SearchParams::exact());
        let lproducts = enumerate_products(&lf, &lr, &lt, 10_000);
        assert_eq!(lproducts.len(), 1);
        assert_eq!(lproducts[0].template_bp, products[0].template_bp);
    }

    /// The two orderings of one divergent pair are complementary arcs of the
    /// plasmid: treating the pair the other way round covers the rest of the
    /// molecule. Together they account for the whole circle plus the two
    /// footprints, which are shared by both arcs.
    #[test]
    fn the_two_orientations_of_a_divergent_pair_partition_the_plasmid() {
        let a = "GGTTCCAAGC";
        let b = "GGATCCAAGTGC";
        let t = circ(&format!("AAAAA{b}TTTTTTTTTT{a}TTTTT"));
        let b_rev: Vec<Nuc> = core(b).iter().rev().map(|x| x.complement()).collect();
        let a_rev: Vec<Nuc> = core(a).iter().rev().map(|x| x.complement()).collect();

        // a forward, b reverse: wraps the origin.
        let p1 = enumerate_products(
            &find_hits(&core(a), &t, &SearchParams::exact()),
            &find_hits(&b_rev, &t, &SearchParams::exact()),
            &t,
            10_000,
        );
        // b forward, a reverse: covers the remaining arc.
        let p2 = enumerate_products(
            &find_hits(&core(b), &t, &SearchParams::exact()),
            &find_hits(&a_rev, &t, &SearchParams::exact()),
            &t,
            10_000,
        );
        assert_eq!(p1.len(), 1, "{p1:?}");
        assert_eq!(p2.len(), 1, "{p2:?}");
        assert!(p1[0].spans_origin, "{:?}", p1[0]);
        assert!(!p2[0].spans_origin, "{:?}", p2[0]);
        // The arcs overlap exactly on the two primer footprints.
        let overlap = a.len() + b.len();
        assert_eq!(
            p1[0].template_bp + p2[0].template_bp,
            t.len() + overlap,
            "arcs must tile the plasmid, sharing both footprints"
        );
    }

    /// T17: a repeated binding site turns one intended amplicon into several
    /// competing bands, and every one must be enumerated.
    #[test]
    fn repeated_sites_produce_multiple_competing_amplicons() {
        let f = "GGTTCCAAGC";
        let r = "GGATCCAAGTGC";
        // Forward site twice, reverse site once.
        let t = lin(&format!("AA{f}TTTTT{f}TTTTT{r}AA"));
        let fwd = find_hits(&core(f), &t, &SearchParams::exact());
        let rev_core: Vec<Nuc> = core(r).iter().rev().map(|b| b.complement()).collect();
        let rev = find_hits(&rev_core, &t, &SearchParams::exact());
        assert_eq!(fwd.len(), 2, "both forward sites: {fwd:?}");
        assert_eq!(rev.len(), 1);

        let products = enumerate_products(&fwd, &rev, &t, 10_000);
        assert_eq!(products.len(), 2, "two competing bands: {products:?}");
        // Distinct sizes, so they would resolve as separate gel bands.
        assert_ne!(products[0].template_bp, products[1].template_bp);
        assert!(products[0].template_bp < products[1].template_bp, "sorted by size");
    }

    /// A single primer with sites on both strands amplifies by itself.
    #[test]
    fn one_primer_can_amplify_against_itself() {
        let unit = "GGTTCCAAGCAT";
        let rc: String = unit
            .chars()
            .rev()
            .map(|c| match c {
                'A' => 'T',
                'T' => 'A',
                'G' => 'C',
                'C' => 'G',
                x => x,
            })
            .collect();
        let t = lin(&format!("AA{unit}TTTTTTTTTT{rc}AA"));
        let hits = find_hits(&core(unit), &t, &SearchParams::exact());
        let (fwd, rev) = split_by_strand(&hits);
        assert_eq!(fwd.len(), 1, "{hits:?}");
        assert_eq!(rev.len(), 1, "{hits:?}");

        let products = enumerate_products(&fwd, &rev, &t, 10_000);
        assert_eq!(products.len(), 1, "self-amplification: {products:?}");
    }

    #[test]
    fn products_longer_than_the_cap_are_excluded() {
        let t = lin("AAAAAGGTTCCAAGCTTTTTTTTTTTTTTTGGATCCAAGTGCTTTTT");
        let fwd = find_hits(&core("GGTTCCAAGC"), &t, &SearchParams::exact());
        let rev_core: Vec<Nuc> = core("GGATCCAAGTGC")
            .iter()
            .rev()
            .map(|b| b.complement())
            .collect();
        let rev = find_hits(&rev_core, &t, &SearchParams::exact());
        assert_eq!(enumerate_products(&fwd, &rev, &t, 10).len(), 0);
        assert_eq!(enumerate_products(&fwd, &rev, &t, 10_000).len(), 1);
    }

    /// Deterministic xorshift PRNG. The randomised tests below must be
    /// reproducible, so no system entropy is used.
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

        fn below(&mut self, n: usize) -> usize {
            (self.next() % n as u64) as usize
        }

        fn dna(&mut self, len: usize) -> String {
            (0..len).map(|_| "ACGT".as_bytes()[self.below(4)] as char).collect()
        }
    }

    /// Independent brute-force site finder, used as a test oracle. Written as
    /// directly as possible so that a bug in `find_hits` is unlikely to be
    /// mirrored here.
    fn brute_force_exact_sites(core: &[Nuc], t: &Dna) -> Vec<(usize, Strand)> {
        let n = t.len();
        let m = core.len();
        let rc: Vec<Nuc> = core.iter().rev().map(|b| b.complement()).collect();
        let limit = match t.topology() {
            Topology::Circular => n,
            Topology::Linear => n.saturating_sub(m) + 1,
        };
        let mut out = Vec::new();
        for start in 0..limit {
            let Some(w) = t.slice(start, m) else { continue };
            if w == core {
                out.push((start, Strand::Plus));
            }
            if w == rc {
                out.push((start, Strand::Minus));
            }
        }
        out.sort();
        out
    }

    /// `find_hits` must agree exactly with the brute-force oracle over many
    /// random templates: no missed site, no invented one.
    #[test]
    fn exact_search_agrees_with_a_brute_force_oracle() {
        let mut rng = Rng(0x5EED_1234_ABCD_0001);
        for case in 0..400 {
            let n = 30 + rng.below(120);
            let text = rng.dna(n);
            let circular = case % 2 == 0;
            let t = if circular { circ(&text) } else { lin(&text) };

            // Mix of planted sites (taken from the template) and random probes
            // that mostly will not be present.
            let m = 6 + rng.below(10);
            let probe = if case % 3 == 0 {
                let at = rng.below(n);
                let slice = t.slice(at, m).unwrap_or_default();
                if slice.len() == m {
                    slice
                } else {
                    core(&rng.dna(m))
                }
            } else {
                core(&rng.dna(m))
            };
            if probe.len() != m {
                continue;
            }

            let mut got: Vec<(usize, Strand)> = find_hits(&probe, &t, &SearchParams::exact())
                .iter()
                .map(|h| (h.start, h.strand))
                .collect();
            got.sort();
            let want = brute_force_exact_sites(&probe, &t);
            assert_eq!(got, want, "case {case} (circular={circular}) text len {n}");
        }
    }

    /// Rotating a circular template must move every site by the same offset and
    /// change nothing else. This is the property most likely to be broken by an
    /// off-by-one in origin handling.
    #[test]
    fn circular_sites_are_invariant_under_rotation() {
        let mut rng = Rng(0xA11CE_0000_0007);
        for _ in 0..200 {
            let n = 40 + rng.below(80);
            let t = circ(&rng.dna(n));
            let m = 8 + rng.below(8);
            let at = rng.below(n);
            let Some(probe) = t.slice(at, m) else { continue };

            let base: Vec<usize> = find_hits(&probe, &t, &SearchParams::exact())
                .iter()
                .filter(|h| h.strand == Strand::Plus)
                .map(|h| h.start)
                .collect();
            assert!(base.contains(&at), "planted site at {at} not found");

            let k = rng.below(n);
            let rotated = t.rotated(k);
            let moved: Vec<usize> = find_hits(&probe, &rotated, &SearchParams::exact())
                .iter()
                .filter(|h| h.strand == Strand::Plus)
                .map(|h| h.start)
                .collect();

            // Rotating by k shifts every site to (start - k) mod n.
            let mut expected: Vec<usize> = base.iter().map(|s| (s + n - k) % n).collect();
            expected.sort();
            let mut moved_sorted = moved.clone();
            moved_sorted.sort();
            assert_eq!(moved_sorted, expected, "rotation by {k} on length {n}");
        }
    }

    /// Whatever products are reported, each one must genuinely contain its two
    /// primer footprints and have a length consistent with the template's
    /// topology. This guards the modular arithmetic in `enumerate_products`.
    #[test]
    fn every_reported_product_is_geometrically_consistent() {
        let mut rng = Rng(0xBEEF_0000_1111_2222);
        for case in 0..300 {
            let n = 60 + rng.below(140);
            let text = rng.dna(n);
            let circular = case % 2 == 0;
            let t = if circular { circ(&text) } else { lin(&text) };
            let m = 8 + rng.below(6);
            let Some(fcore) = t.slice(rng.below(n), m) else { continue };
            let Some(rsite) = t.slice(rng.below(n), m) else { continue };
            let rcore: Vec<Nuc> = rsite.iter().rev().map(|b| b.complement()).collect();

            let fwd = find_hits(&fcore, &t, &SearchParams::exact());
            let rev = find_hits(&rcore, &t, &SearchParams::exact());
            let (fwd, _) = split_by_strand(&fwd);
            let (_, rev) = split_by_strand(&rev);

            for p in enumerate_products(&fwd, &rev, &t, usize::MAX) {
                let f = &fwd[p.forward_hit];
                let r = &rev[p.reverse_hit];
                assert!(
                    p.template_bp >= f.len() + r.len(),
                    "product shorter than its primers: {p:?}"
                );
                if circular {
                    assert!(p.template_bp <= n, "arc longer than the plasmid: {p:?}");
                } else {
                    assert_eq!(p.template_bp, r.end - f.start, "{p:?}");
                    assert!(p.start + p.template_bp <= n, "{p:?}");
                    assert!(!p.spans_origin, "a linear product cannot wrap: {p:?}");
                }
            }
        }
    }

    #[test]
    fn degenerate_inputs_are_handled_without_panicking() {
        let t = lin("ATGC");
        assert!(find_hits(&[], &t, &SearchParams::exact()).is_empty());
        assert!(
            find_hits(&core("ATGCATGCATGC"), &t, &SearchParams::exact()).is_empty(),
            "core longer than template"
        );
        let empty: Vec<Hit> = Vec::new();
        assert!(enumerate_products(&empty, &empty, &t, 1000).is_empty());
    }
}
