//! Layer 2B: Global circular two-strand specificity, 3'-off-target screening,
//! and O(N) k-mer-indexed 5'-tail off-site plasmid repeat collision scanner.

#![forbid(unsafe_code)]

use std::collections::HashMap;

use crate::base::{revcomp, Base, Orientation, Topology};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct OffTargetHit {
    pub strand: Orientation,
    pub pos: usize,
    pub mismatches_in_window: usize,
}

#[derive(Clone, Debug)]
pub struct SpecificityReport {
    pub hits_3p_8mer: usize,
    pub hits_3p_10mer: usize,
    pub off_targets: Vec<OffTargetHit>,
    pub max_offsite_tail_repeat_bp: usize,
    pub offsite_repeat_pos: Option<(Orientation, usize)>,
}

/// Pre-indexed circular/linear template (both strands doubled once) for O(1)-amortized
/// k-mer lookup and zero-allocation sliding window comparisons.
pub struct TemplateIndex {
    pub n: usize,
    pub topology: Topology,
    pub plus2: Vec<Base>,
    pub minus2: Vec<Base>,
    /// Maps 8-mer packed u16 (2 bits/base) -> list of `(Orientation, raw_index)` on `plus2`/`minus2`.
    k8_index: HashMap<u16, Vec<(Orientation, usize)>>,
    /// Maps 3-mer packed u8 -> list of `(Orientation, raw_index)` for fast 3'-anchored off-target scan.
    k3_index: [Vec<(Orientation, usize)>; 64],
}

#[inline]
fn pack_kmer(slice: &[Base]) -> Option<u32> {
    let mut v = 0u32;
    for &b in slice {
        let d = b.definite_index()? as u32;
        v = (v << 2) | d;
    }
    Some(v)
}

impl TemplateIndex {
    pub fn new(template: &[Base], topology: Topology) -> Self {
        let n = template.len();
        let rtemplate = revcomp(template);
        let mut plus2 = Vec::with_capacity(n * 2);
        plus2.extend_from_slice(template);
        plus2.extend_from_slice(template);
        let mut minus2 = Vec::with_capacity(n * 2);
        minus2.extend_from_slice(&rtemplate);
        minus2.extend_from_slice(&rtemplate);

        let mut k8_index: HashMap<u16, Vec<(Orientation, usize)>> = HashMap::with_capacity(n * 2);
        let mut k3_index: [Vec<(Orientation, usize)>; 64] = std::array::from_fn(|_| Vec::new());

        if n >= 3 {
            let lim3 = if topology == Topology::Circular {
                n
            } else {
                n - 2
            };
            for i in 0..lim3 {
                if let Some(p) = pack_kmer(&plus2[i..i + 3]) {
                    k3_index[p as usize].push((Orientation::Plus, i));
                }
                if let Some(m) = pack_kmer(&minus2[i..i + 3]) {
                    k3_index[m as usize].push((Orientation::Minus, i));
                }
            }
        }
        if n >= 8 {
            let lim8 = if topology == Topology::Circular {
                n
            } else {
                n - 7
            };
            for i in 0..lim8 {
                if let Some(p) = pack_kmer(&plus2[i..i + 8]) {
                    k8_index
                        .entry(p as u16)
                        .or_default()
                        .push((Orientation::Plus, i));
                }
                if let Some(m) = pack_kmer(&minus2[i..i + 8]) {
                    k8_index
                        .entry(m as u16)
                        .or_default()
                        .push((Orientation::Minus, i));
                }
            }
        }

        Self {
            n,
            topology,
            plus2,
            minus2,
            k8_index,
            k3_index,
        }
    }

    pub fn count_exact_kmer(&self, pat: &[Base]) -> usize {
        let k = pat.len();
        if k < 8 || self.n < k {
            return 0;
        }
        let Some(key) = pack_kmer(&pat[..8]) else {
            return 0;
        };
        let Some(hits) = self.k8_index.get(&(key as u16)) else {
            return 0;
        };
        let mut count = 0usize;
        for &(orient, idx) in hits {
            if self.topology == Topology::Linear && idx + k > self.n {
                continue;
            }
            let buf = match orient {
                Orientation::Plus => &self.plus2,
                Orientation::Minus => &self.minus2,
            };
            if &buf[idx..idx + k] == pat {
                count += 1;
            }
        }
        count
    }

    /// Scans 3'-anchored off-target hits: exact 3'-terminal 3-mer AND ≤3 mismatches in last 14 bp.
    pub fn scan_core_offtargets(
        &self,
        core3: &[Base],
        intended_strand: Orientation,
        intended_core_start: usize,
    ) -> (usize, usize, Vec<OffTargetHit>) {
        let hits_8 = if core3.len() >= 8 {
            self.count_exact_kmer(&core3[core3.len() - 8..])
        } else {
            0
        };
        let hits_10 = if core3.len() >= 10 {
            self.count_exact_kmer(&core3[core3.len() - 10..])
        } else {
            0
        };

        let mut off_targets = Vec::new();
        let win = core3.len().min(14);
        if win < 3 || self.n < win {
            return (hits_8, hits_10, off_targets);
        }
        let suf = &core3[core3.len() - win..];
        let Some(k3) = pack_kmer(&suf[win - 3..]) else {
            return (hits_8, hits_10, off_targets);
        };

        let back = win - 3;
        for &(orient, idx3) in &self.k3_index[k3 as usize] {
            if self.topology == Topology::Linear && idx3 < back {
                continue;
            }
            let start = (idx3 + self.n - back) % self.n;
            let buf = match orient {
                Orientation::Plus => &self.plus2,
                Orientation::Minus => &self.minus2,
            };
            let w = &buf[start..start + win];
            let mm = suf.iter().zip(w.iter()).filter(|(a, b)| a != b).count();
            if mm <= 3 {
                match orient {
                    Orientation::Plus => {
                        let core_start = (start + self.n - (core3.len() - win) % self.n) % self.n;
                        if !(intended_strand == Orientation::Plus
                            && core_start == intended_core_start)
                        {
                            off_targets.push(OffTargetHit {
                                strand: Orientation::Plus,
                                pos: core_start,
                                mismatches_in_window: mm,
                            });
                        }
                    }
                    Orientation::Minus => {
                        let plus_3p_start = (self.n + self.n - ((start + win) % self.n)) % self.n;
                        if !(intended_strand == Orientation::Minus
                            && plus_3p_start == intended_core_start)
                        {
                            off_targets.push(OffTargetHit {
                                strand: Orientation::Minus,
                                pos: plus_3p_start,
                                mismatches_in_window: mm,
                            });
                        }
                    }
                }
            }
        }
        (hits_8, hits_10, off_targets)
    }

    /// Finds the longest exact match (≥8 bp) of any substring of `query` against the plasmid
    /// outside `excl` window (both strands), in O(|query| * avg_bucket_len) time.
    pub fn max_offsite_repeat(
        &self,
        query: &[Base],
        excl: (usize, usize),
    ) -> (usize, Option<(Orientation, usize)>) {
        if query.len() < 8 || self.n < 8 {
            return (0, None);
        }
        let (excl_lo, excl_hi) = excl;
        let in_excl = |p: usize| -> bool {
            if excl_lo <= excl_hi {
                p >= excl_lo && p <= excl_hi
            } else {
                p >= excl_lo || p <= excl_hi
            }
        };

        let mut best_k = 0usize;
        let mut best_pos = None;
        for q_start in 0..=(query.len() - 8) {
            let Some(key) = pack_kmer(&query[q_start..q_start + 8]) else {
                continue;
            };
            let Some(hits) = self.k8_index.get(&(key as u16)) else {
                continue;
            };
            for &(orient, idx) in hits {
                let buf = match orient {
                    Orientation::Plus => &self.plus2,
                    Orientation::Minus => &self.minus2,
                };
                // Extend match rightward
                let mut len = 8usize;
                let max_ext = (query.len() - q_start).min(self.n);
                while len < max_ext && buf[idx + len] == query[q_start + len] {
                    len += 1;
                }
                let plus_coord = match orient {
                    Orientation::Plus => idx,
                    Orientation::Minus => (self.n + self.n - ((idx + len) % self.n)) % self.n,
                };
                if in_excl(plus_coord) {
                    continue;
                }
                if len > best_k {
                    best_k = len;
                    best_pos = Some((orient, plus_coord));
                }
            }
        }
        (best_k, best_pos)
    }

    /// Counts total plasmid k-mer overlaps (used for smooth gradient scoring in Codon Rescue).
    pub fn count_plasmid_8mer_overlaps(&self, query: &[Base]) -> (usize, usize) {
        if query.len() < 8 || self.n < 8 {
            return (0, 0);
        }
        let mut max_len = 0usize;
        let mut total_hits = 0usize;
        for q_start in 0..=(query.len() - 8) {
            let Some(key) = pack_kmer(&query[q_start..q_start + 8]) else {
                continue;
            };
            if let Some(hits) = self.k8_index.get(&(key as u16)) {
                for &(orient, idx) in hits {
                    let buf = match orient {
                        Orientation::Plus => &self.plus2,
                        Orientation::Minus => &self.minus2,
                    };
                    let mut len = 8usize;
                    let max_ext = (query.len() - q_start).min(self.n);
                    while len < max_ext && buf[idx + len] == query[q_start + len] {
                        len += 1;
                    }
                    total_hits += len - 7;
                    if len > max_len {
                        max_len = len;
                    }
                }
            }
        }
        (max_len, total_hits)
    }
}

pub fn audit_primer_specificity(
    tail5: &[Base],
    core3: &[Base],
    index: &TemplateIndex,
    intended_strand: Orientation,
    intended_core_start: usize,
    edit_exclusion_window: (usize, usize),
) -> SpecificityReport {
    let (hits_3p_8mer, hits_3p_10mer, off_targets) =
        index.scan_core_offtargets(core3, intended_strand, intended_core_start);
    let (max_offsite_tail_repeat_bp, offsite_repeat_pos) =
        index.max_offsite_repeat(tail5, edit_exclusion_window);
    SpecificityReport {
        hits_3p_8mer,
        hits_3p_10mer,
        off_targets,
        max_offsite_tail_repeat_bp,
        offsite_repeat_pos,
    }
}
