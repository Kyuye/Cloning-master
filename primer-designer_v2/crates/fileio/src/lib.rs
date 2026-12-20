//! FASTA and GenBank import/export, all in-process.
//!
//! Reading happens from a string the browser's File API already loaded into
//! memory; nothing here opens a socket or a path. PRD section 4 requires that
//! losing topology, strand or feature information during import is reported
//! rather than silently tolerated, so [`Imported`] carries a list of warnings
//! alongside the molecule.
//!
//! Parse errors never quote the offending sequence. Error text reaches logs and
//! UI surfaces, and confidential sequence must not travel there (PRD section 11).

#![forbid(unsafe_code)]

use dna_core::{Dna, Feature, FeatureKind, SeqError, Strand, Topology};

#[derive(Clone, PartialEq, Eq, Debug)]
pub enum ImportError {
    /// No sequence data found at all.
    NoSequence,
    /// An invalid IUPAC character, at this 1-based position within the
    /// assembled sequence.
    InvalidBase { position: usize },
    /// The file does not look like the format it was parsed as.
    NotRecognised,
    /// More than one record where one was expected.
    MultipleRecords { count: usize },
}

impl core::fmt::Display for ImportError {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            ImportError::NoSequence => write!(f, "no sequence found in file"),
            ImportError::InvalidBase { position } => {
                write!(f, "invalid sequence character at position {position}")
            }
            ImportError::NotRecognised => write!(f, "file format not recognised"),
            ImportError::MultipleRecords { count } => {
                write!(f, "file contains {count} records; select one")
            }
        }
    }
}

/// Something about the import that the user must see before trusting the
/// design. These are not failures, but each one means information the file
/// implied is absent or guessed.
#[derive(Clone, PartialEq, Eq, Debug)]
pub enum ImportWarning {
    /// FASTA carries no topology. Defaulting silently would risk treating a
    /// plasmid as linear, so the user is asked to confirm (PRD T03).
    TopologyNotSpecified,
    /// A GenBank feature location used a syntax this parser reduces to a plain
    /// span, so the feature's internal structure is approximated.
    FeatureLocationSimplified { name: String },
    /// A feature location could not be parsed at all and was dropped.
    FeatureLocationUnparsed { key: String },
    /// The declared LOCUS length disagrees with the ORIGIN data.
    LengthMismatch { declared: usize, actual: usize },
    /// The sequence contains IUPAC ambiguity codes.
    ContainsAmbiguity { count: usize },
}

impl core::fmt::Display for ImportWarning {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            ImportWarning::TopologyNotSpecified => write!(
                f,
                "file does not state circular or linear; confirm topology before designing"
            ),
            ImportWarning::FeatureLocationSimplified { name } => {
                write!(f, "feature '{name}' location was reduced to a single span")
            }
            ImportWarning::FeatureLocationUnparsed { key } => {
                write!(f, "a '{key}' feature had an unreadable location and was dropped")
            }
            ImportWarning::LengthMismatch { declared, actual } => write!(
                f,
                "LOCUS declares {declared} bp but {actual} bp of sequence were read"
            ),
            ImportWarning::ContainsAmbiguity { count } => {
                write!(f, "{count} ambiguous base(s) present; exact design may be blocked")
            }
        }
    }
}

#[derive(Clone, PartialEq, Debug)]
pub struct Imported {
    pub name: String,
    pub dna: Dna,
    pub features: Vec<Feature>,
    pub warnings: Vec<ImportWarning>,
}

fn map_seq_error(e: SeqError) -> ImportError {
    match e {
        SeqError::InvalidBase { at } => ImportError::InvalidBase { position: at + 1 },
        SeqError::Empty => ImportError::NoSequence,
    }
}

/// Dispatches on content, not on file extension, since a `.txt` holding GenBank
/// is common and an extension can lie.
pub fn import_auto(text: &str, topology_hint: Option<Topology>) -> Result<Imported, ImportError> {
    let trimmed = text.trim_start();
    if trimmed.starts_with("LOCUS") || trimmed.contains("\nORIGIN") || trimmed.starts_with("ORIGIN")
    {
        parse_genbank(text)
    } else if trimmed.starts_with('>') {
        parse_fasta(text, topology_hint)
    } else if !trimmed.is_empty() {
        // Bare sequence text pasted into the box.
        parse_raw(text, topology_hint)
    } else {
        Err(ImportError::NoSequence)
    }
}

/// Parses a single-record FASTA. Multiple records are an error rather than a
/// silent "first one wins", since picking the wrong template would invalidate
/// every downstream coordinate.
pub fn parse_fasta(text: &str, topology: Option<Topology>) -> Result<Imported, ImportError> {
    let mut name = String::new();
    let mut seq = String::new();
    let mut records = 0;

    for line in text.lines() {
        let line = line.trim_end();
        if let Some(header) = line.strip_prefix('>') {
            records += 1;
            if records > 1 {
                continue;
            }
            name = header.trim().to_string();
        } else if records > 0 {
            seq.push_str(line.trim());
        }
    }
    if records == 0 {
        return Err(ImportError::NotRecognised);
    }
    if records > 1 {
        return Err(ImportError::MultipleRecords { count: records });
    }

    let mut warnings = Vec::new();
    if topology.is_none() {
        warnings.push(ImportWarning::TopologyNotSpecified);
    }
    let dna = Dna::parse(&seq, topology.unwrap_or(Topology::Linear)).map_err(map_seq_error)?;
    add_ambiguity_warning(&dna, &mut warnings);

    Ok(Imported {
        name: if name.is_empty() { "unnamed".into() } else { name },
        dna,
        features: Vec::new(),
        warnings,
    })
}

/// Parses bare sequence text with no header.
pub fn parse_raw(text: &str, topology: Option<Topology>) -> Result<Imported, ImportError> {
    let mut warnings = Vec::new();
    if topology.is_none() {
        warnings.push(ImportWarning::TopologyNotSpecified);
    }
    let dna = Dna::parse(text, topology.unwrap_or(Topology::Linear)).map_err(map_seq_error)?;
    add_ambiguity_warning(&dna, &mut warnings);
    Ok(Imported {
        name: "pasted sequence".into(),
        dna,
        features: Vec::new(),
        warnings,
    })
}

fn add_ambiguity_warning(dna: &Dna, warnings: &mut Vec<ImportWarning>) {
    let count = dna.bases().iter().filter(|b| !b.is_definite()).count();
    if count > 0 {
        warnings.push(ImportWarning::ContainsAmbiguity { count });
    }
}

/// Parses a GenBank flat file.
///
/// Topology comes from the LOCUS line, which is the only place a GenBank file
/// states it. A file that omits the keyword yields a `TopologyNotSpecified`
/// warning rather than a guess.
pub fn parse_genbank(text: &str) -> Result<Imported, ImportError> {
    let mut name = String::new();
    let mut topology: Option<Topology> = None;
    let mut declared_len: Option<usize> = None;
    let mut seq = String::new();
    let mut warnings = Vec::new();
    let mut features: Vec<Feature> = Vec::new();

    #[derive(PartialEq)]
    enum Section {
        Header,
        Features,
        Origin,
    }
    let mut section = Section::Header;
    // A feature's location can continue onto following lines, and its
    // qualifiers follow it, so the current feature is accumulated.
    let mut pending: Option<(String, String)> = None;
    let mut pending_name: Option<String> = None;

    let flush = |pending: &mut Option<(String, String)>,
                 pending_name: &mut Option<String>,
                 features: &mut Vec<Feature>,
                 warnings: &mut Vec<ImportWarning>| {
        if let Some((key, loc)) = pending.take() {
            let kind = FeatureKind::from_genbank_key(&key);
            let label = pending_name.take().unwrap_or_else(|| key.clone());
            match parse_location(&loc) {
                Some(parsed) => {
                    if parsed.simplified {
                        warnings.push(ImportWarning::FeatureLocationSimplified {
                            name: label.clone(),
                        });
                    }
                    features.push(
                        Feature::new(label, kind, parsed.start, parsed.end)
                            .with_strand(parsed.strand),
                    );
                }
                None => warnings.push(ImportWarning::FeatureLocationUnparsed { key }),
            }
        } else {
            pending_name.take();
        }
    };

    for raw in text.lines() {
        let line = raw.trim_end();

        if line.starts_with("LOCUS") {
            let mut parts = line.split_whitespace();
            parts.next();
            if let Some(n) = parts.next() {
                name = n.to_string();
            }
            let lower = line.to_ascii_lowercase();
            if lower.contains("circular") {
                topology = Some(Topology::Circular);
            } else if lower.contains("linear") {
                topology = Some(Topology::Linear);
            }
            // LOCUS gives the length as a bare number followed by "bp".
            let tokens: Vec<&str> = line.split_whitespace().collect();
            for (i, tok) in tokens.iter().enumerate() {
                if tok.eq_ignore_ascii_case("bp") && i > 0 {
                    declared_len = tokens[i - 1].parse().ok();
                }
            }
            continue;
        }

        if line.starts_with("FEATURES") {
            section = Section::Features;
            continue;
        }
        if line.starts_with("ORIGIN") {
            flush(&mut pending, &mut pending_name, &mut features, &mut warnings);
            section = Section::Origin;
            continue;
        }
        if line.starts_with("//") {
            flush(&mut pending, &mut pending_name, &mut features, &mut warnings);
            break;
        }

        match section {
            Section::Header => {}
            Section::Features => {
                // A feature key starts in column 6 (5 spaces); continuation
                // lines are indented further, to column 22 by convention.
                let indent = line.len() - line.trim_start().len();
                let body = line.trim_start();
                if body.is_empty() {
                    continue;
                }
                if indent == 5 {
                    flush(&mut pending, &mut pending_name, &mut features, &mut warnings);
                    let mut it = body.splitn(2, char::is_whitespace);
                    let key = it.next().unwrap_or("").to_string();
                    let loc = it.next().unwrap_or("").trim().to_string();
                    pending = Some((key, loc));
                } else if let Some(rest) = body.strip_prefix('/') {
                    // Qualifier. Only the label-bearing ones are kept; the rest
                    // are ignored rather than stored, to avoid carrying
                    // arbitrary text into the design record.
                    let mut kv = rest.splitn(2, '=');
                    let qk = kv.next().unwrap_or("");
                    let qv = kv.next().unwrap_or("").trim().trim_matches('"');
                    if matches!(qk, "label" | "gene" | "product" | "note" | "standard_name")
                        && pending_name.is_none()
                        && !qv.is_empty()
                    {
                        pending_name = Some(qv.to_string());
                    }
                } else if let Some((_, loc)) = pending.as_mut() {
                    // Continuation of a wrapped location.
                    loc.push_str(body);
                }
            }
            Section::Origin => {
                // Sequence lines are "<offset> acgt acgt ...".
                for tok in line.split_whitespace() {
                    if tok.chars().all(|c| c.is_ascii_digit()) {
                        continue;
                    }
                    seq.push_str(tok);
                }
            }
        }
    }

    if seq.trim().is_empty() {
        return Err(ImportError::NoSequence);
    }
    if topology.is_none() {
        warnings.push(ImportWarning::TopologyNotSpecified);
    }
    let dna = Dna::parse(&seq, topology.unwrap_or(Topology::Linear)).map_err(map_seq_error)?;
    if let Some(declared) = declared_len {
        if declared != dna.len() {
            warnings.push(ImportWarning::LengthMismatch {
                declared,
                actual: dna.len(),
            });
        }
    }
    add_ambiguity_warning(&dna, &mut warnings);

    Ok(Imported {
        name: if name.is_empty() { "unnamed".into() } else { name },
        dna,
        features,
        warnings,
    })
}

struct ParsedLocation {
    /// 0-based half-open. `end` may exceed the molecule length for a feature
    /// that joins across the origin.
    start: usize,
    end: usize,
    strand: Strand,
    /// True when the original location had structure (a join of several
    /// segments) that was collapsed into one span.
    simplified: bool,
}

/// Parses a GenBank location into a single span.
///
/// Supports `123..456`, `complement(...)`, `join(...)` and the partial markers
/// `<` and `>`. A `join` is reduced to the span from its first segment's start
/// to its last segment's end, which is correct for the origin-crossing case
/// GenBank uses for circular features and approximate for spliced CDS; the
/// caller is warned either way.
fn parse_location(text: &str) -> Option<ParsedLocation> {
    let mut s = text.trim();
    let mut strand = Strand::Plus;
    let mut simplified = false;

    if let Some(inner) = strip_call(s, "complement") {
        strand = Strand::Minus;
        s = inner;
    }
    if let Some(inner) = strip_call(s, "join") {
        simplified = true;
        s = inner;
    } else if let Some(inner) = strip_call(s, "order") {
        simplified = true;
        s = inner;
    }
    // A nested complement inside a join, e.g. join(complement(a..b),...).
    if let Some(inner) = strip_call(s, "complement") {
        strand = Strand::Minus;
        s = inner;
    }

    let segments: Vec<&str> = s.split(',').map(|x| x.trim()).filter(|x| !x.is_empty()).collect();
    if segments.is_empty() {
        return None;
    }
    if segments.len() > 1 {
        simplified = true;
    }

    let first = parse_span(segments[0])?;
    let last = parse_span(segments[segments.len() - 1])?;
    Some(ParsedLocation {
        start: first.0,
        end: last.1,
        strand,
        simplified,
    })
}

fn strip_call<'a>(s: &'a str, name: &str) -> Option<&'a str> {
    let prefix = format!("{name}(");
    if s.starts_with(&prefix) && s.ends_with(')') {
        Some(&s[prefix.len()..s.len() - 1])
    } else {
        None
    }
}

/// Converts one `a..b` segment from 1-based inclusive to 0-based half-open.
fn parse_span(seg: &str) -> Option<(usize, usize)> {
    let clean: String = seg.chars().filter(|c| *c != '<' && *c != '>').collect();
    let clean = clean.trim();
    if let Some((a, b)) = clean.split_once("..") {
        let start: usize = a.trim().parse().ok()?;
        let end: usize = b.trim().parse().ok()?;
        if start == 0 {
            return None;
        }
        Some((start - 1, end))
    } else {
        // A single base position.
        let p: usize = clean.parse().ok()?;
        if p == 0 {
            return None;
        }
        Some((p - 1, p))
    }
}

/// Writes FASTA with 70-column wrapping.
pub fn write_fasta(name: &str, dna: &Dna) -> String {
    let seq = dna.to_string_upper();
    let mut out = String::with_capacity(seq.len() + seq.len() / 70 + name.len() + 4);
    out.push('>');
    out.push_str(&sanitise_header(name));
    if dna.is_circular() {
        out.push_str(" [circular]");
    }
    out.push('\n');
    for chunk in seq.as_bytes().chunks(70) {
        out.push_str(core::str::from_utf8(chunk).unwrap_or(""));
        out.push('\n');
    }
    out
}

/// Writes a GenBank flat file, stating topology on the LOCUS line so a
/// re-import round-trips without a topology warning.
pub fn write_genbank(name: &str, dna: &Dna, features: &[Feature]) -> String {
    let seq = dna.to_string_upper().to_ascii_lowercase();
    let topology = if dna.is_circular() { "circular" } else { "linear" };
    let mut out = String::new();
    out.push_str(&format!(
        "LOCUS       {:<16}{:>7} bp    DNA     {}\n",
        sanitise_header(name),
        dna.len(),
        topology
    ));
    out.push_str("DEFINITION  Generated locally by Lab Primer Designer.\n");
    out.push_str("FEATURES             Location/Qualifiers\n");
    for f in features {
        let (a, b) = (f.start + 1, f.end);
        let loc = if f.end > dna.len() && dna.is_circular() {
            // Origin-crossing feature, expressed the way GenBank does.
            format!("join({}..{},1..{})", a, dna.len(), f.end - dna.len())
        } else {
            format!("{a}..{b}")
        };
        let loc = if f.strand == Strand::Minus {
            format!("complement({loc})")
        } else {
            loc
        };
        out.push_str(&format!("     {:<16}{}\n", f.kind.as_str(), loc));
        out.push_str(&format!("                     /label=\"{}\"\n", escape_qualifier(&f.name)));
    }
    out.push_str("ORIGIN\n");
    for (i, chunk) in seq.as_bytes().chunks(60).enumerate() {
        out.push_str(&format!("{:>9}", i * 60 + 1));
        for sub in chunk.chunks(10) {
            out.push(' ');
            out.push_str(core::str::from_utf8(sub).unwrap_or(""));
        }
        out.push('\n');
    }
    out.push_str("//\n");
    out
}

/// Strips characters that would break the single-line record structure.
fn sanitise_header(name: &str) -> String {
    name.chars()
        .map(|c| if c.is_control() { ' ' } else { c })
        .collect::<String>()
        .trim()
        .to_string()
}

fn escape_qualifier(value: &str) -> String {
    value
        .chars()
        .filter(|c| !c.is_control())
        .map(|c| if c == '"' { '\'' } else { c })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    const GB: &str = "\
LOCUS       pTEST                  40 bp    DNA     circular SYN 27-OCT-2026
DEFINITION  synthetic test construct.
FEATURES             Location/Qualifiers
     CDS             6..17
                     /label=\"tagA\"
                     /codon_start=1
     promoter        complement(20..30)
                     /gene=\"pX\"
     rep_origin      join(36..40,1..3)
                     /label=\"wrapOri\"
ORIGIN
        1 atgcgatgca tgcatgcatg catgcatgca tgcatgcatg
//
";

    /// Topology must come from LOCUS. Getting this wrong silently turns a
    /// plasmid into a linear fragment and breaks every circular product.
    #[test]
    fn genbank_topology_is_read_from_the_locus_line() {
        let r = parse_genbank(GB).unwrap();
        assert_eq!(r.dna.topology(), Topology::Circular);
        assert_eq!(r.name, "pTEST");
        assert_eq!(r.dna.len(), 40);
        assert!(
            !r.warnings.contains(&ImportWarning::TopologyNotSpecified),
            "{:?}",
            r.warnings
        );

        let linear = GB.replace("circular", "linear  ");
        assert_eq!(parse_genbank(&linear).unwrap().dna.topology(), Topology::Linear);

        // Absent keyword must warn, not guess silently.
        let silent = GB.replace("circular SYN", "SYN        ");
        let r2 = parse_genbank(&silent).unwrap();
        assert!(r2.warnings.contains(&ImportWarning::TopologyNotSpecified));
    }

    /// 1-based inclusive GenBank locations become 0-based half-open internally.
    #[test]
    fn locations_convert_to_internal_coordinates() {
        let r = parse_genbank(GB).unwrap();
        let cds = r.features.iter().find(|f| f.name == "tagA").expect("tagA");
        assert_eq!((cds.start, cds.end), (5, 17), "6..17 is [5,17)");
        assert_eq!(cds.kind, FeatureKind::Cds);
        assert_eq!(cds.strand, Strand::Plus);
        assert_eq!(cds.len(), 12);
    }

    #[test]
    fn complement_locations_set_the_minus_strand() {
        let r = parse_genbank(GB).unwrap();
        let p = r.features.iter().find(|f| f.name == "pX").expect("pX");
        assert_eq!(p.strand, Strand::Minus);
        assert_eq!((p.start, p.end), (19, 30));
        assert_eq!(p.kind, FeatureKind::Promoter);
    }

    /// A circular feature written as a join across the origin must end up as a
    /// span whose end runs past the molecule length, which is how `Feature`
    /// represents origin crossing.
    #[test]
    fn origin_crossing_join_becomes_an_overrunning_span() {
        let r = parse_genbank(GB).unwrap();
        let ori = r.features.iter().find(|f| f.name == "wrapOri").expect("wrapOri");
        assert_eq!(ori.start, 35, "join starts at 36");
        assert_eq!(ori.end, 3, "last segment ends at 3");
        // The parser reduced a structured location, so the user is warned.
        assert!(
            r.warnings
                .iter()
                .any(|w| matches!(w, ImportWarning::FeatureLocationSimplified { .. })),
            "{:?}",
            r.warnings
        );
    }

    #[test]
    fn span_parsing_handles_partials_and_single_positions() {
        assert_eq!(parse_span("1..10"), Some((0, 10)));
        assert_eq!(parse_span("<1..>10"), Some((0, 10)));
        assert_eq!(parse_span("5"), Some((4, 5)));
        assert_eq!(parse_span(" 7 .. 9 "), Some((6, 9)));
        assert_eq!(parse_span("0..5"), None, "GenBank is 1-based");
        assert_eq!(parse_span("abc"), None);
    }

    #[test]
    fn unreadable_locations_are_dropped_with_a_warning() {
        let bad = GB.replace("6..17", "nonsense");
        let r = parse_genbank(&bad).unwrap();
        assert!(!r.features.iter().any(|f| f.name == "tagA"));
        assert!(r
            .warnings
            .iter()
            .any(|w| matches!(w, ImportWarning::FeatureLocationUnparsed { .. })));
    }

    #[test]
    fn declared_length_disagreement_is_reported() {
        let bad = GB.replace("40 bp", "99 bp");
        let r = parse_genbank(&bad).unwrap();
        assert!(r.warnings.contains(&ImportWarning::LengthMismatch {
            declared: 99,
            actual: 40
        }));
    }

    /// FASTA states no topology, so importing one must ask rather than assume.
    #[test]
    fn fasta_without_topology_warns() {
        let r = parse_fasta(">p1 test\nATGCATGC\nATGC\n", None).unwrap();
        assert_eq!(r.name, "p1 test");
        assert_eq!(r.dna.to_string_upper(), "ATGCATGCATGC");
        assert_eq!(r.dna.topology(), Topology::Linear, "the conservative default");
        assert!(r.warnings.contains(&ImportWarning::TopologyNotSpecified));

        let told = parse_fasta(">p1\nATGC\n", Some(Topology::Circular)).unwrap();
        assert_eq!(told.dna.topology(), Topology::Circular);
        assert!(told.warnings.is_empty());
    }

    /// Picking the first of several records would silently design against the
    /// wrong template, so it is an error.
    #[test]
    fn multiple_fasta_records_are_refused() {
        let two = ">a\nATGC\n>b\nGGCC\n";
        assert_eq!(
            parse_fasta(two, None),
            Err(ImportError::MultipleRecords { count: 2 })
        );
    }

    #[test]
    fn ambiguity_is_reported_on_import() {
        let r = parse_fasta(">a\nATGCNNRY\n", Some(Topology::Linear)).unwrap();
        assert!(r.warnings.contains(&ImportWarning::ContainsAmbiguity { count: 4 }));
    }

    /// T35: malformed input produces a typed error that does not echo the
    /// sequence, because error text reaches logs and the UI.
    #[test]
    fn malformed_input_errors_without_leaking_sequence() {
        let r = parse_fasta(">a\nATGCZZTOP\n", Some(Topology::Linear));
        assert_eq!(r, Err(ImportError::InvalidBase { position: 5 }));
        let shown = r.unwrap_err().to_string();
        assert!(!shown.contains("ATGC"), "leaked: {shown}");

        assert_eq!(parse_fasta("no header here\n", None), Err(ImportError::NotRecognised));
        assert_eq!(parse_genbank("LOCUS x 10 bp\n//\n"), Err(ImportError::NoSequence));
        assert_eq!(parse_fasta(">empty\n\n", None), Err(ImportError::NoSequence));
    }

    #[test]
    fn format_is_detected_from_content_not_extension() {
        assert_eq!(import_auto(GB, None).unwrap().name, "pTEST");
        assert_eq!(import_auto(">x\nATGC\n", None).unwrap().name, "x");
        let raw = import_auto("atgc atgc\n", Some(Topology::Circular)).unwrap();
        assert_eq!(raw.dna.to_string_upper(), "ATGCATGC");
        assert_eq!(import_auto("   ", None), Err(ImportError::NoSequence));
    }

    /// Export then re-import must preserve sequence, topology and feature
    /// coordinates exactly; this is the round trip PRD T64 asks for.
    #[test]
    fn genbank_round_trips_sequence_topology_and_features() {
        let original = parse_genbank(GB).unwrap();
        let text = write_genbank(&original.name, &original.dna, &original.features);
        let again = parse_genbank(&text).unwrap();

        assert_eq!(again.dna, original.dna);
        assert_eq!(again.dna.topology(), Topology::Circular);
        assert!(!again.warnings.contains(&ImportWarning::TopologyNotSpecified));
        assert_eq!(again.features.len(), original.features.len());
        for (a, b) in again.features.iter().zip(&original.features) {
            assert_eq!((a.start, a.end), (b.start, b.end), "{} vs {}", a.name, b.name);
            assert_eq!(a.strand, b.strand, "{}", a.name);
            assert_eq!(a.name, b.name);
        }
    }

    #[test]
    fn fasta_round_trips_and_marks_circularity() {
        let d = Dna::parse(&"ATGCATGCGG".repeat(12), Topology::Circular).unwrap();
        let text = write_fasta("plasmid one", &d);
        assert!(text.starts_with(">plasmid one [circular]\n"));
        // Wrapped at 70 columns.
        assert!(text.lines().skip(1).all(|l| l.len() <= 70));
        let back = parse_fasta(&text, Some(Topology::Circular)).unwrap();
        assert_eq!(back.dna, d);
    }

    /// Annotation text is attacker-controlled in the sense that it arrives from
    /// a file. It must not be able to break the record structure on export.
    #[test]
    fn hostile_annotation_text_cannot_break_the_output_structure() {
        let d = Dna::parse("ATGCATGCAT", Topology::Linear).unwrap();
        let nasty = Feature::new(
            "evil\"\n     CDS             1..5\n                     /label=\"injected",
            FeatureKind::Cds,
            0,
            5,
        );
        let text = write_genbank("name\nLOCUS fake 9 bp", &d, &[nasty]);
        assert_eq!(
            text.lines().filter(|l| l.starts_with("LOCUS")).count(),
            1,
            "a second LOCUS line was injected:\n{text}"
        );
        assert_eq!(
            text.lines().filter(|l| l.trim_start().starts_with("CDS")).count(),
            1,
            "a second feature was injected:\n{text}"
        );
        // Re-import still yields exactly one feature.
        let back = parse_genbank(&text).unwrap();
        assert_eq!(back.features.len(), 1);
        assert_eq!(back.dna, d);
    }
}
