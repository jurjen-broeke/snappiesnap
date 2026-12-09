//! NCBI E-utilities: turning a gene's name into a span of a sequence, and the addresses that
//! answer for it.
//!
//! The requests are the public documented ones (esearch, esummary, efetch), and each carries
//! nothing but the query and the generic `SnappieSnap-dev` user agent: no name, no address, no
//! identifier of the user or their machine. Nothing here downloads anything; it builds the
//! addresses and reads the answers. [`crate::cmd`]'s `gene_search` and `gene_open` do the
//! fetching, and `cmd::gene`'s module documentation explains what arrives.
//!
//! Every number in an answer is NCBI's to supply and ours to doubt: an entry without a
//! placement, an accession or a sensible span is left out rather than guessed at, spans are
//! converted from NCBI's 0-based coordinates once, here, and the length a fetch would ask for
//! is capped ([`MAX_REGION`]) so a mistyped name cannot start a download of a whole chromosome.

use serde::Deserialize;
use serde_json::{Value, json};
use snappiesnap_doc::{Molecule, NewFeature, Qualifier, Range, Segment, Strand};

/// NCBI's E-utilities, which every public client uses and whose URLs are documented.
const ESEARCH: &str = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi";
const ESUMMARY: &str = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi";
const EFETCH: &str = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi";
/// The organism assumed when the caller doesn't name one.
pub const DEFAULT_ORGANISM: &str = "Homo sapiens";
/// Bases fetched either side of the gene when the caller doesn't say: enough for a promoter and
/// the untranslated ends.
pub const DEFAULT_FLANK: usize = 2_000;
/// Most flanking bases a caller may ask for.
pub const MAX_FLANK: usize = 1_000_000;
/// Most bases fetched in one go. The longest human genes run past 2 Mb, so this is above them,
/// but a request for a whole chromosome is refused rather than attempted.
pub const MAX_REGION: usize = 5_000_000;
/// Most candidate genes reported by a search.
pub const MAX_CANDIDATES: usize = 20;
/// Most introns derived in one import, however many transcripts there are.
pub const MAX_INTRONS: usize = 5_000;
/// Feature type a derived intron is annotated with: an INSDC feature key, so it survives export.
pub const INTRON_KIND: &str = "intron";
/// Said on every derived intron, because it is the one annotation here that NCBI did not supply.
pub const INTRON_NOTE: &str = "intron derived by SnappieSnap from the gaps between this transcript's exons, not annotated \
     in the source record";

/// Percent-encode for a query-string value (RFC 3986 unreserved characters kept), so a gene
/// name with spaces or brackets cannot change the shape of the request.
fn encode(s: &str) -> String {
    let mut out = String::new();
    for b in s.bytes() {
        match b {
            b'A'..=b'Z' | b'a'..=b'z' | b'0'..=b'9' | b'-' | b'_' | b'.' | b'~' => {
                out.push(b as char);
            }
            _ => out.push_str(&format!("%{b:02X}")),
        }
    }
    out
}

/// Whether the text is an NCBI Gene id rather than a name: all digits, and short enough to be
/// one.
pub fn is_uid(text: &str) -> bool {
    let t = text.trim();
    !t.is_empty() && t.len() <= 12 && t.bytes().all(|b| b.is_ascii_digit())
}

/// The Entrez query for a gene in an organism. `alive[prop]` leaves out the records NCBI has
/// withdrawn, which would otherwise come back with no placement and no exons.
pub fn term(gene: &str, organism: &str) -> String {
    let gene = gene.trim();
    let organism = organism.trim();
    let mut term = if gene.contains(' ') {
        format!("\"{gene}\"")
    } else {
        format!("{gene}[sym] OR {gene}[gene synonym]")
    };
    if !organism.is_empty() {
        term = format!("({term}) AND \"{organism}\"[orgn]");
    }
    format!("{term} AND alive[prop]")
}

pub fn search_url(term: &str, retmax: usize) -> String {
    format!(
        "{ESEARCH}?db=gene&retmode=json&sort=relevance&retmax={retmax}&term={}",
        encode(term)
    )
}

pub fn summary_url(ids: &[String]) -> String {
    format!(
        "{ESUMMARY}?db=gene&retmode=json&id={}",
        encode(&ids.join(","))
    )
}

/// The address of one span of one accession as GenBank, with every feature on it.
pub fn fetch_url(accession: &str, start: usize, stop: usize, reverse: bool) -> String {
    format!(
        "{EFETCH}?db=nuccore&rettype=gbwithparts&retmode=text&id={}&seq_start={start}&seq_stop={stop}&strand={}",
        encode(accession),
        if reverse { 2 } else { 1 }
    )
}

/// One gene as the summary describes it.
#[derive(Debug, Clone, PartialEq)]
pub struct Gene {
    pub uid: String,
    pub symbol: String,
    pub description: String,
    pub organism: String,
    pub map_location: String,
    /// The sequence that holds it, by accession and version.
    pub accession: String,
    /// Where it is, 1-based and inclusive, low position first whichever strand it reads on.
    pub start: usize,
    pub stop: usize,
    /// Whether the gene reads on the accession's reverse strand.
    pub reverse: bool,
    pub exons: usize,
}

impl Gene {
    pub fn length(&self) -> usize {
        self.stop.saturating_sub(self.start).saturating_add(1)
    }

    /// The span to fetch: the gene plus `flank` either side, clamped to the start of the
    /// sequence (its end is NCBI's to clamp, which it does).
    ///
    /// `Err` when the result would be longer than [`MAX_REGION`], which is the one case where
    /// going ahead would mean a very long download the caller didn't ask for.
    pub fn region(&self, flank: usize) -> Result<(usize, usize), String> {
        let flank = flank.min(MAX_FLANK);
        // 1-based positions: the first base is 1, so clamp there rather than at 0.
        let start = self.start.saturating_sub(flank).max(1);
        let stop = self.stop.saturating_add(flank);
        let length = stop.saturating_sub(start).saturating_add(1);
        if length > MAX_REGION {
            return Err(format!(
                "{} with {flank} bases either side is {length} bases, more than the {MAX_REGION} \
                 this fetches at once",
                self.symbol
            ));
        }
        Ok((start, stop))
    }

    pub fn to_json(&self, flank: usize) -> Value {
        let region = self.region(flank);
        json!({
            "uid": self.uid,
            "symbol": self.symbol,
            "description": self.description,
            "organism": self.organism,
            "map_location": self.map_location,
            "accession": self.accession,
            "start": self.start,
            "stop": self.stop,
            "strand": if self.reverse { "reverse" } else { "forward" },
            "length": self.length(),
            "exons": self.exons,
            "would_fetch": match &region {
                Ok((a, b)) => json!(b.saturating_sub(*a).saturating_add(1)),
                Err(_) => Value::Null,
            },
            "too_long": region.is_err(),
        })
    }
}

/// A string field of a JSON object, trimmed; empty when it isn't there or isn't a string.
fn text(v: &Value, key: &str) -> String {
    v.get(key)
        .and_then(Value::as_str)
        .unwrap_or_default()
        .trim()
        .to_string()
}

/// The genes in an esummary answer, in the order NCBI returned them.
///
/// Every field is NCBI's to supply and ours to doubt: an entry with no placement, no accession
/// or a span that doesn't make sense is left out rather than guessed at, and the rest are kept.
pub fn parse_summary(v: &Value) -> Vec<Gene> {
    let result = match v.get("result") {
        Some(r) => r,
        None => return Vec::new(),
    };
    let uids: Vec<String> = result
        .get("uids")
        .and_then(Value::as_array)
        .map(|a| {
            a.iter()
                .filter_map(|x| match x {
                    Value::String(s) => Some(s.clone()),
                    Value::Number(n) => Some(n.to_string()),
                    _ => None,
                })
                .collect()
        })
        .unwrap_or_default();
    let mut genes = Vec::new();
    for uid in uids.into_iter().take(MAX_CANDIDATES) {
        let Some(entry) = result.get(&uid) else {
            continue;
        };
        // The placement: the first genomic record the summary gives, which for a RefSeq gene is
        // the chromosome of the current assembly.
        let Some(info) = entry
            .get("genomicinfo")
            .and_then(Value::as_array)
            .and_then(|a| a.first())
        else {
            continue;
        };
        let accession = text(info, "chraccver");
        if accession.is_empty() {
            continue;
        }
        // chrstart and chrstop are 0-based, and chrstart is the *start of the gene*: for a gene
        // on the reverse strand it is the higher of the two.
        let (Some(a), Some(b)) = (
            info.get("chrstart").and_then(Value::as_u64),
            info.get("chrstop").and_then(Value::as_u64),
        ) else {
            continue;
        };
        let reverse = a > b;
        let (low, high) = if reverse { (b, a) } else { (a, b) };
        let (Ok(low), Ok(high)) = (usize::try_from(low), usize::try_from(high)) else {
            continue;
        };
        genes.push(Gene {
            uid: uid.clone(),
            symbol: match text(entry, "name") {
                s if s.is_empty() => uid.clone(),
                s => s,
            },
            description: text(entry, "description"),
            organism: entry
                .get("organism")
                .map(|o| text(o, "scientificname"))
                .unwrap_or_default(),
            map_location: text(entry, "maplocation"),
            accession,
            // 0-based to 1-based.
            start: low.saturating_add(1),
            stop: high.saturating_add(1),
            reverse,
            exons: info
                .get("exoncount")
                .and_then(Value::as_u64)
                .and_then(|n| usize::try_from(n).ok())
                .unwrap_or(0),
        });
    }
    genes
}

/// The gene ids an esearch answer named.
pub fn parse_search(v: &Value) -> Vec<String> {
    v.get("esearchresult")
        .and_then(|r| r.get("idlist"))
        .and_then(Value::as_array)
        .map(|a| {
            a.iter()
                .filter_map(|x| match x {
                    Value::String(s) => Some(s.clone()),
                    Value::Number(n) => Some(n.to_string()),
                    _ => None,
                })
                .take(MAX_CANDIDATES)
                .collect()
        })
        .unwrap_or_default()
}

/// Which transcripts get derived introns.
#[derive(
    Deserialize, serde::Serialize, schemars::JsonSchema, Clone, Copy, Debug, PartialEq, Eq, Default,
)]
#[serde(rename_all = "lowercase")]
pub enum Introns {
    /// The transcript with the most exons: one readable set.
    #[default]
    Longest,
    /// Every transcript's, named after it.
    All,
    /// None: only what the record itself annotates.
    None,
}

/// The gaps between one transcript's exons, as features.
///
/// A transcript with one segment has no introns; segments are taken in the order the record
/// gives them, which is the order along the transcript, and a pair that doesn't leave a gap (an
/// abutting or overlapping pair, which happens in annotations) is passed over rather than
/// turned into a zero-length or backwards feature.
pub fn introns_of(name: &str, strand: Strand, segments: &[Segment], len: usize) -> Vec<NewFeature> {
    let mut out = Vec::new();
    let mut spans: Vec<(usize, usize)> = segments
        .iter()
        .map(|s| (s.range.start, s.range.end))
        .collect();
    // Along the molecule, not along the transcript, so a reverse-strand transcript's introns
    // are numbered from its own 5' end but built from ascending coordinates.
    spans.sort_unstable();
    let count = spans.len();
    for (i, pair) in spans.windows(2).enumerate() {
        let (Some((_, end)), Some((next_start, _))) = (pair.first(), pair.get(1)) else {
            continue;
        };
        if next_start <= end || *next_start > len {
            continue;
        }
        // The intron is the gap: from the end of one exon to the start of the next.
        let range = Range::new(*end, *next_start);
        // Numbered from the transcript's own 5' end, so intron 1 follows exon 1.
        let number = match strand {
            Strand::Reverse => count.saturating_sub(i).saturating_sub(1),
            _ => i.saturating_add(1),
        };
        out.push(NewFeature {
            name: format!("{name} intron {number}"),
            kind: INTRON_KIND.to_string(),
            strand,
            segments: vec![Segment { range }],
            qualifiers: vec![
                Qualifier {
                    name: "note".to_string(),
                    values: vec![INTRON_NOTE.to_string()],
                },
                Qualifier {
                    name: "number".to_string(),
                    values: vec![number.to_string()],
                },
            ],
            color: None,
        });
    }
    out
}

/// Every transcript of `m`, as (name, strand, segments), longest (most exons) first.
pub fn transcripts(m: &Molecule) -> Vec<(String, Strand, Vec<Segment>)> {
    let mut found: Vec<(String, Strand, Vec<Segment>)> = m
        .features()
        .iter()
        .filter(|f| f.kind.eq_ignore_ascii_case("mRNA"))
        .map(|f| {
            // A transcript is named by its accession where the record gives one, because that
            // is what tells two splice variants of one gene apart; the feature's own name is
            // usually just the gene's, which would name every variant's introns the same.
            let label = f
                .qualifiers
                .iter()
                .find(|q| q.name.eq_ignore_ascii_case("transcript_id"))
                .and_then(|q| q.values.first())
                .map(|v| v.trim().to_string())
                .filter(|v| !v.is_empty())
                .unwrap_or_else(|| f.name.clone());
            (label, f.strand, f.segments.clone())
        })
        .filter(|(_, _, segs)| segs.len() > 1)
        .collect();
    // Most exons first, then by name, so the choice never depends on the order they were read.
    found.sort_by(|a, b| b.2.len().cmp(&a.2.len()).then(a.0.cmp(&b.0)));
    found
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_query_names_the_symbol_its_synonyms_and_the_organism() {
        let t = term("STXBP1", "Homo sapiens");
        assert!(t.contains("STXBP1[sym]"), "{t}");
        assert!(t.contains("STXBP1[gene synonym]"), "{t}");
        assert!(t.contains("\"Homo sapiens\"[orgn]"), "{t}");
        // Withdrawn records have no placement, so they are left out at the source.
        assert!(t.contains("alive[prop]"), "{t}");
    }

    #[test]
    fn a_name_with_spaces_is_quoted_and_an_organism_may_be_left_out() {
        let t = term("syntaxin binding protein 1", "");
        assert!(t.starts_with("\"syntaxin binding protein 1\""), "{t}");
        assert!(!t.contains("[orgn]"), "{t}");
    }

    #[test]
    fn a_gene_name_cannot_change_the_shape_of_the_request() {
        let url = search_url(&term("STXBP1&db=nuccore", "Homo sapiens"), 20);
        assert!(!url.contains("&db=nuccore"), "{url}");
        assert!(url.contains("%26db%3Dnuccore"), "{url}");
        assert_eq!(url.matches("db=").count(), 1, "{url}");
    }

    #[test]
    fn an_ncbi_gene_id_is_recognised_and_a_symbol_is_not() {
        assert!(is_uid("6812"));
        assert!(!is_uid("STXBP1"));
        assert!(!is_uid(""));
        assert!(!is_uid("12345678901234567890"), "too long to be one");
    }

    /// An esummary answer in NCBI's shape, with made-up numbers: a forward-strand gene and a
    /// reverse-strand one, as NCBI writes them (0-based, and start > stop on the reverse).
    fn summary() -> Value {
        json!({
            "result": {
                "uids": ["6812", "999"],
                "6812": {
                    "name": "STXBP1",
                    "description": "syntaxin binding protein 1",
                    "organism": {"scientificname": "Homo sapiens"},
                    "maplocation": "9q34.11",
                    "genomicinfo": [{
                        "chraccver": "NC_000009.12",
                        "chrstart": 127_579_746,
                        "chrstop": 127_696_029,
                        "exoncount": 20
                    }]
                },
                "999": {
                    "name": "REV",
                    "description": "a gene on the other strand",
                    "organism": {"scientificname": "Homo sapiens"},
                    "maplocation": "1p1",
                    "genomicinfo": [{
                        "chraccver": "NC_000001.11",
                        "chrstart": 2_000,
                        "chrstop": 1_000,
                        "exoncount": 3
                    }]
                }
            }
        })
    }

    #[test]
    fn a_summary_becomes_a_span_in_one_based_coordinates() {
        let genes = parse_summary(&summary());
        assert_eq!(genes.len(), 2);
        let g = genes.first().expect("the first gene");
        assert_eq!(g.symbol, "STXBP1");
        assert_eq!(g.accession, "NC_000009.12");
        // 0-based to 1-based, both ends.
        assert_eq!(g.start, 127_579_747);
        assert_eq!(g.stop, 127_696_030);
        assert!(!g.reverse);
        assert_eq!(g.exons, 20);
        assert_eq!(g.length(), 116_284);
    }

    #[test]
    fn a_gene_whose_start_is_the_higher_number_reads_on_the_reverse_strand() {
        let genes = parse_summary(&summary());
        let g = genes.get(1).expect("the second gene");
        assert!(g.reverse, "chrstart > chrstop means the reverse strand");
        // The span is still low to high, so the arithmetic below never goes backwards.
        assert_eq!(g.start, 1_001);
        assert_eq!(g.stop, 2_001);
        assert_eq!(g.length(), 1_001);
    }

    #[test]
    fn an_entry_without_a_placement_is_left_out_and_the_rest_are_kept() {
        let v = json!({
            "result": {
                "uids": ["1", "2"],
                "1": {"name": "NOPLACE", "organism": {"scientificname": "x"}},
                "2": {
                    "name": "FINE",
                    "genomicinfo": [{"chraccver": "NC_1.1", "chrstart": 0, "chrstop": 99}]
                }
            }
        });
        let genes = parse_summary(&v);
        assert_eq!(genes.len(), 1);
        assert_eq!(genes.first().map(|g| g.symbol.as_str()), Some("FINE"));
    }

    #[test]
    fn nonsense_answers_give_no_genes_rather_than_a_panic() {
        assert!(parse_summary(&json!({})).is_empty());
        assert!(parse_summary(&json!({"result": 7})).is_empty());
        assert!(parse_summary(&json!({"result": {"uids": "not a list"}})).is_empty());
        assert!(parse_summary(&json!({"result": {"uids": ["5"]}})).is_empty());
        assert!(parse_search(&json!({})).is_empty());
        assert!(parse_search(&json!({"esearchresult": {"idlist": [1, "2", null]}})).len() == 2);
    }

    #[test]
    fn the_region_takes_the_flanks_and_stops_at_the_first_base() {
        let genes = parse_summary(&summary());
        let g = genes.first().expect("a gene");
        assert_eq!(g.region(0), Ok((127_579_747, 127_696_030)));
        assert_eq!(g.region(2_000), Ok((127_577_747, 127_698_030)));
        // A gene near the start of the sequence cannot have a position 0 or below.
        let near = Gene {
            start: 10,
            stop: 100,
            ..g.clone()
        };
        assert_eq!(near.region(1_000), Ok((1, 1_100)));
    }

    #[test]
    fn a_region_longer_than_the_cap_is_refused_rather_than_fetched() {
        let genes = parse_summary(&summary());
        let g = genes.first().expect("a gene");
        let huge = Gene {
            start: 1,
            stop: MAX_REGION,
            ..g.clone()
        };
        let e = huge.region(MAX_FLANK).expect_err("refused");
        assert!(e.contains("more than"), "{e}");
        // And the flank itself is capped, so an absurd one can't overflow the arithmetic.
        let e = huge.region(usize::MAX).expect_err("refused");
        assert!(e.contains("more than"), "{e}");
    }

    #[test]
    fn the_fetch_address_asks_for_the_span_and_the_strand() {
        let url = fetch_url("NC_000009.12", 100, 200, true);
        assert!(url.contains("id=NC_000009.12"), "{url}");
        assert!(url.contains("seq_start=100"), "{url}");
        assert!(url.contains("seq_stop=200"), "{url}");
        assert!(url.contains("strand=2"), "{url}");
        assert!(url.contains("rettype=gbwithparts"), "{url}");
        assert!(fetch_url("X", 1, 2, false).contains("strand=1"));
    }

    #[test]
    fn introns_are_the_gaps_between_exons_numbered_from_the_transcripts_own_start() {
        let seg = |a: usize, b: usize| Segment {
            range: Range::new(a, b),
        };
        let exons = vec![seg(0, 100), seg(200, 300), seg(500, 600)];
        let got = introns_of("NM_1", Strand::Forward, &exons, 1_000);
        assert_eq!(got.len(), 2);
        let first = got.first().expect("the first intron");
        assert_eq!(first.name, "NM_1 intron 1");
        assert_eq!(first.kind, "intron");
        assert_eq!(
            first.segments.first().map(|s| s.range),
            Some(Range::new(100, 200))
        );
        assert_eq!(
            got.get(1).and_then(|f| f.segments.first()).map(|s| s.range),
            Some(Range::new(300, 500))
        );
        // Every derived intron says it was derived, because NCBI did not annotate it.
        assert!(
            first
                .qualifiers
                .iter()
                .any(|q| q.name == "note" && q.values.iter().any(|v| v.contains("derived"))),
            "{:?}",
            first.qualifiers
        );
        // On the reverse strand, intron 1 is the one nearest the transcript's own 5' end,
        // which is the last in ascending coordinates.
        let got = introns_of("NM_2", Strand::Reverse, &exons, 1_000);
        assert_eq!(
            got.first().map(|f| f.name.as_str()),
            Some("NM_2 intron 2"),
            "numbered from the transcript's own start"
        );
        assert_eq!(got.get(1).map(|f| f.name.as_str()), Some("NM_2 intron 1"));
    }

    #[test]
    fn exons_that_abut_or_overlap_make_no_intron() {
        let seg = |a: usize, b: usize| Segment {
            range: Range::new(a, b),
        };
        // Abutting, then overlapping: neither leaves a gap.
        let exons = vec![seg(0, 100), seg(100, 200), seg(150, 300)];
        assert!(introns_of("NM_1", Strand::Forward, &exons, 1_000).is_empty());
        // A single exon has no introns at all.
        assert!(introns_of("NM_1", Strand::Forward, &[seg(0, 100)], 1_000).is_empty());
        assert!(introns_of("NM_1", Strand::Forward, &[], 1_000).is_empty());
    }

    #[test]
    fn an_exon_outside_the_sequence_is_passed_over() {
        let seg = |a: usize, b: usize| Segment {
            range: Range::new(a, b),
        };
        let exons = vec![seg(0, 10), seg(5_000, 5_100)];
        assert!(introns_of("NM_1", Strand::Forward, &exons, 100).is_empty());
    }
}
