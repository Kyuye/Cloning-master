//! SnapGene `.dna` binary parser, GenBank `.gb/.gbk` parser, and FASTA parser (zero deps).
//!
//! SnapGene `.dna` binary TLV format:
//! - Cookie packet: `[0x09][u32 len=14]["SnapGene"][u16 type][u16 exportVer][u16 importVer]`
//! - Packet `0x00`: DNA sequence (`payload[0]` bit0 = circular, bit2 = Dam methylated; `payload[1..]` = ASCII DNA)
//! - Packet `0x0A`: Features XML (`<Feature name="..." type="..." directionality="..."> <Segment range="a-b" color="#..."/>`)

#![forbid(unsafe_code)]

use crate::base::{parse_strand, Base, Topology};

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PlasmidFeature {
    pub name: String,
    pub kind: String,
    /// 0-based inclusive start.
    pub start: usize,
    /// 0-based exclusive end.
    pub end: usize,
    /// `+1` forward, `-1` reverse, `0` non-directional.
    pub strand: i8,
    pub color: String,
}

#[derive(Clone, Debug)]
pub struct ParsedPlasmid {
    pub name: String,
    pub sequence: Vec<Base>,
    pub topology: Topology,
    pub dam_methylated: bool,
    pub features: Vec<PlasmidFeature>,
    pub format: &'static str,
}

fn read_u32_be(bytes: &[u8], off: usize) -> Option<usize> {
    if off + 4 > bytes.len() {
        return None;
    }
    Some(u32::from_be_bytes([
        bytes[off],
        bytes[off + 1],
        bytes[off + 2],
        bytes[off + 3],
    ]) as usize)
}

fn extract_xml_attr(tag: &str, attr: &str) -> Option<String> {
    let pat = format!("{attr}=\"");
    let pos = tag.find(&pat)?;
    let rest = &tag[pos + pat.len()..];
    let end = rest.find('"')?;
    Some(rest[..end].to_string())
}

fn parse_snapgene_features_xml(xml: &str) -> Vec<PlasmidFeature> {
    let mut out = Vec::new();
    let mut cursor = 0usize;
    while let Some(rel) = xml[cursor..].find("<Feature ") {
        let f_start = cursor + rel;
        let Some(f_end_rel) = xml[f_start..].find("</Feature>") else {
            break;
        };
        let block = &xml[f_start..f_start + f_end_rel];
        let tag_end = block.find('>').unwrap_or(block.len());
        let open_tag = &block[..tag_end];

        let name = extract_xml_attr(open_tag, "name").unwrap_or_else(|| "Feature".into());
        let kind = extract_xml_attr(open_tag, "type").unwrap_or_else(|| "misc_feature".into());
        let dir = extract_xml_attr(open_tag, "directionality").unwrap_or_else(|| "1".into());
        let strand = match dir.as_str() {
            "2" | "-1" => -1,
            "0" => 0,
            _ => 1,
        };

        // Find first <Segment range="start-end" color="#..."/>
        if let Some(seg_pos) = block.find("<Segment ") {
            let seg_rest = &block[seg_pos..];
            let seg_end = seg_rest.find('>').unwrap_or(seg_rest.len());
            let seg_tag = &seg_rest[..seg_end];
            let color = extract_xml_attr(seg_tag, "color").unwrap_or_else(|| "#0d9488".into());
            if let Some(range) = extract_xml_attr(seg_tag, "range") {
                if let Some((a, b)) = range.split_once('-') {
                    if let (Ok(s1), Ok(e1)) = (a.trim().parse::<usize>(), b.trim().parse::<usize>())
                    {
                        out.push(PlasmidFeature {
                            name,
                            kind,
                            start: s1.saturating_sub(1),
                            end: e1,
                            strand,
                            color,
                        });
                    }
                }
            }
        }
        cursor = f_start + f_end_rel + "</Feature>".len();
    }
    out
}

/// Parses a binary SnapGene `.dna` file.
pub fn parse_snapgene_dna(bytes: &[u8], fallback_name: &str) -> Result<ParsedPlasmid, String> {
    if bytes.len() < 19 || bytes[0] != 0x09 {
        return Err("Not a valid SnapGene .dna binary file (missing 0x09 cookie)".into());
    }
    let cookie_len = read_u32_be(bytes, 1).ok_or("Truncated SnapGene header")?;
    if bytes.len() < 5 + cookie_len || &bytes[5..13] != b"SnapGene" {
        return Err("Invalid SnapGene magic bytes".into());
    }

    let mut pos = 5 + cookie_len;
    let mut seq: Option<Vec<Base>> = None;
    let mut topology = Topology::Circular;
    let mut dam_methylated = true;
    let mut features = Vec::new();

    while pos + 5 <= bytes.len() {
        let ptype = bytes[pos];
        let plen = read_u32_be(bytes, pos + 1).ok_or("Truncated packet length")?;
        pos += 5;
        if pos + plen > bytes.len() {
            break;
        }
        let payload = &bytes[pos..pos + plen];
        pos += plen;

        match ptype {
            0x00 if !payload.is_empty() => {
                let props = payload[0];
                topology = if (props & 0x01) != 0 {
                    Topology::Circular
                } else {
                    Topology::Linear
                };
                dam_methylated = (props & 0x04) != 0 || topology == Topology::Circular;
                let dna_str = String::from_utf8_lossy(&payload[1..]);
                seq = Some(parse_strand(&dna_str)?);
            }
            0x0A => {
                let xml = String::from_utf8_lossy(payload);
                features.extend(parse_snapgene_features_xml(&xml));
            }
            _ => {}
        }
    }

    let sequence = seq.ok_or("No DNA sequence packet (0x00) found in SnapGene file")?;
    Ok(ParsedPlasmid {
        name: fallback_name.to_string(),
        sequence,
        topology,
        dam_methylated,
        features,
        format: "SnapGene (.dna)",
    })
}

/// Parses a GenBank `.gb/.gbk` text file.
pub fn parse_genbank(text: &str, fallback_name: &str) -> Result<ParsedPlasmid, String> {
    let mut name = fallback_name.to_string();
    let mut topology = Topology::Circular;
    let mut in_origin = false;
    let mut seq_buf = String::new();
    let mut features = Vec::new();

    let mut cur_key: Option<(String, usize, usize, i8)> = None;
    let mut cur_label: Option<String> = None;

    let flush_feat = |cur_key: &mut Option<(String, usize, usize, i8)>,
                      cur_label: &mut Option<String>,
                      features: &mut Vec<PlasmidFeature>| {
        if let Some((kind, start, end, strand)) = cur_key.take() {
            let label = cur_label.take().unwrap_or_else(|| kind.clone());
            let color = match kind.as_str() {
                "CDS" => "#0d9488",
                "promoter" => "#64748b",
                "rep_origin" => "#94a3b8",
                _ => "#0ea5e9",
            };
            features.push(PlasmidFeature {
                name: label,
                kind,
                start,
                end,
                strand,
                color: color.to_string(),
            });
        } else {
            cur_label.take();
        }
    };

    for line in text.lines() {
        if line.starts_with("LOCUS") {
            let parts: Vec<&str> = line.split_whitespace().collect();
            if parts.len() >= 2 {
                name = parts[1].to_string();
            }
            if line.to_ascii_lowercase().contains("linear") {
                topology = Topology::Linear;
            }
        } else if line.starts_with("ORIGIN") {
            flush_feat(&mut cur_key, &mut cur_label, &mut features);
            in_origin = true;
        } else if line.starts_with("//") {
            break;
        } else if in_origin {
            for ch in line.chars() {
                if ch.is_ascii_alphabetic() {
                    seq_buf.push(ch);
                }
            }
        } else if line.starts_with("     ") && !line.starts_with("                     ") {
            flush_feat(&mut cur_key, &mut cur_label, &mut features);
            let parts: Vec<&str> = line.trim().split_whitespace().collect();
            if parts.len() >= 2 {
                let kind = parts[0].to_string();
                let loc = parts[1];
                let strand = if loc.contains("complement") { -1 } else { 1 };
                let digits_only: String = loc
                    .chars()
                    .map(|c| if c.is_ascii_digit() || c == '.' { c } else { ' ' })
                    .collect();
                if let Some((a, b)) = digits_only.split_once("..") {
                    if let (Ok(s1), Ok(e1)) = (a.trim().parse::<usize>(), b.trim().parse::<usize>())
                    {
                        cur_key = Some((kind, s1.saturating_sub(1), e1, strand));
                    }
                }
            }
        } else if let Some(trimmed) = line.trim().strip_prefix("/label=").or_else(|| line.trim().strip_prefix("/gene=")) {
            cur_label = Some(trimmed.trim_matches('"').to_string());
        }
    }

    let sequence = parse_strand(&seq_buf)?;
    Ok(ParsedPlasmid {
        name,
        sequence,
        topology,
        dam_methylated: topology == Topology::Circular,
        features,
        format: "GenBank (.gb)",
    })
}

/// Auto-detects SnapGene `.dna` binary, GenBank `.gb`, FASTA, or bare DNA text.
pub fn parse_plasmid_auto(bytes: &[u8], filename: &str) -> Result<ParsedPlasmid, String> {
    if bytes.len() >= 19 && bytes[0] == 0x09 && &bytes[5..13] == b"SnapGene" {
        return parse_snapgene_dna(bytes, filename);
    }
    let text = String::from_utf8_lossy(bytes);
    if text.trim_start().starts_with("LOCUS") || text.contains("\nORIGIN") {
        return parse_genbank(&text, filename);
    }
    let mut name = filename.to_string();
    let mut seq = String::new();
    for line in text.lines() {
        let t = line.trim();
        if let Some(h) = t.strip_prefix('>') {
            name = h.trim().to_string();
        } else {
            seq.push_str(t);
        }
    }
    Ok(ParsedPlasmid {
        name,
        sequence: parse_strand(&seq)?,
        topology: Topology::Circular,
        dam_methylated: true,
        features: Vec::new(),
        format: "FASTA / Raw DNA",
    })
}
