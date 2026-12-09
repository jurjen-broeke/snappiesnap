//! The CFD (Cutting Frequency Determination) off-target score of Doench J. G., Fusi N.,
//! Sullender M. et al. (2016) "Optimized sgRNA design to maximize activity and minimize
//! off-target effects of CRISPR-Cas9", Nat. Biotechnol. 34:184-191.
//!
//! # Why there is no matrix in this file
//!
//! CFD is not an equation with constants printed in a paper: it is a lookup table of measured
//! activities, one weight for every base substitution at every position of the spacer plus one
//! for every PAM dinucleotide. The table is a supplementary dataset of that paper, and the copy
//! every implementation passes around is an unlicensed binary pickle; the Broad's own scoring
//! page offers it under terms that do not permit commercial use. SnappieSnap vendors no dataset
//! it cannot attribute and redistribute, so **it ships no CFD weights at all**.
//!
//! Instead the algorithm lives here and the weights are the user's own: [`CfdMatrix::parse`]
//! reads a table they install from the paper's supplementary material, in the published key
//! naming (`rU:dG,13`), and [`annotate`] scores a report with it. Until one is installed, every
//! report says CFD was not computed rather than leaving its absence to be read as a clean
//! result. See `plan/adr/0009-crispr-scoring-sources.md`.
//!
//! # The algorithm
//!
//! For a spacer and an equally long protospacer, both read 5'→3' on their own strands:
//!
//! ```text
//! CFD = ∏ W[guide base, protospacer base, position] × P[the PAM's last two bases]
//! ```
//!
//! over the positions where the two differ; a position that matches contributes a factor of 1.
//! Positions are 1-based from the **5' end of the spacer**, which is the PAM-distal end.
//!
//! The published keys name the guide base as RNA (`rU`) and the DNA base as the one on the
//! strand **opposite** the protospacer (`dG` for a protospacer C), which is why the matched
//! pairs in key space are the Watson-Crick ones (`rA:dT`, `rG:dC`): a key is read as "this RNA
//! base of the guide facing that base of the target strand". [`CfdMatrix::weight`] therefore
//! complements the protospacer base before looking a key up, and a complete table holds 12
//! substitutions × the spacer's length, plus 16 PAM dinucleotides.
//!
//! # What this score is, and is not
//!
//! A per-site number from one published dataset, measured for SpCas9 with a 20-base spacer. It
//! is reported beside the mismatch count and positions, which depend on no dataset at all, and
//! it is left out rather than stretched where the table does not apply: another spacer length,
//! a PAM on the 5' side, or a hit found by allowing a bulge (the weights are for substitutions).
//!
//! The paper defines no aggregate score for a guide. [`specificity`] therefore applies the same
//! aggregate form SnappieSnap already uses for the MIT/Hsu scores,
//! `100 / (1 + Σ CFD over the off-targets)`, and says so wherever it is shown: it is a way of
//! summing this evidence, not a published statistic.

use std::collections::BTreeMap;

use serde::Serialize;

use super::nuclease::{Nuclease, PamSide};
use super::offtarget::Report;

/// Spacer length the published weights cover.
pub const CFD_LEN: usize = 20;
/// Bases of the PAM the PAM table is keyed on: its last two.
pub const PAM_KEY_LEN: usize = 2;
/// Substitutions at one position: 4 guide bases × 4 target bases, less the 4 matched pairs.
pub const SUBSTITUTIONS: usize = 12;
/// Entries a complete table holds: [`SUBSTITUTIONS`] × [`CFD_LEN`] mismatch weights.
pub const MISMATCH_ENTRIES: usize = SUBSTITUTIONS * CFD_LEN;
/// PAM dinucleotides a complete table holds.
pub const PAM_ENTRIES: usize = 16;
/// Longest table accepted, in lines: far more than a complete one needs.
const MAX_LINES: usize = 100_000;
/// Missing keys named in a coverage report before the rest are counted instead.
const SHOWN: usize = 8;

/// Why a table could not be read, or a site could not be scored.
#[derive(Debug, Clone, PartialEq, Eq, thiserror::Error)]
pub enum CfdError {
    /// A line of the table could not be read. Carries the 1-based line number.
    #[error("line {line}: {why}")]
    Line { line: usize, why: String },
    /// The table held no weights at all.
    #[error("no weights in this table")]
    Empty,
    /// The table is longer than [`MAX_LINES`] lines.
    #[error("more than {MAX_LINES} lines: this is not a CFD table")]
    TooLong,
    /// A weight the score needs is not in the installed table.
    #[error("the installed matrix has no weight for {0}")]
    Missing(String),
    /// CFD does not apply here (spacer length, PAM side, or a bulged alignment).
    #[error("{0}")]
    NotApplicable(String),
}

/// One mismatch weight's place in the table: the guide's RNA base, the base facing it on the
/// target strand, and the 1-based position from the 5' end of the spacer.
type MismatchKey = (u8, u8, usize);

/// The weights of one CFD table, as installed by the user.
///
/// Values are kept exactly as the table gave them, including any outside 0..=1: a weight is
/// evidence from a measurement, and silently clamping one would hide a table that was mangled
/// on its way here. [`Coverage`] is how a caller finds out what the table does and doesn't hold.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CfdMatrix {
    mismatch: BTreeMap<MismatchKey, f64>,
    pam: BTreeMap<[u8; PAM_KEY_LEN], f64>,
}

/// What an installed table holds, so a user is never told a score is missing without being
/// told why.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Coverage {
    /// Mismatch weights present, out of [`MISMATCH_ENTRIES`] for a 20-base spacer.
    pub mismatch: usize,
    pub mismatch_wanted: usize,
    /// PAM weights present, out of [`PAM_ENTRIES`].
    pub pam: usize,
    pub pam_wanted: usize,
    /// Whether every weight a 20-base SpCas9 guide can need is there.
    pub complete: bool,
    /// Up to [`SHOWN`] of the missing keys, in the published naming, as an example of what to
    /// add.
    pub missing: Vec<String>,
    /// How many are missing in total.
    pub missing_count: usize,
}

/// A base as the published keys write it on the RNA side: A, C, G or U.
fn rna_base(b: u8) -> Option<u8> {
    match b.to_ascii_uppercase() {
        b'A' => Some(b'A'),
        b'C' => Some(b'C'),
        b'G' => Some(b'G'),
        b'T' | b'U' => Some(b'U'),
        _ => None,
    }
}

/// A base as the published keys write it on the DNA side: A, C, G or T.
fn dna_base(b: u8) -> Option<u8> {
    match b.to_ascii_uppercase() {
        b'A' => Some(b'A'),
        b'C' => Some(b'C'),
        b'G' => Some(b'G'),
        b'T' | b'U' => Some(b'T'),
        _ => None,
    }
}

/// The complement of a plain DNA base, or `None` for anything else. Ambiguity codes have no
/// place in a CFD lookup: the weights are measured for one base facing another.
fn complement_base(b: u8) -> Option<u8> {
    match b.to_ascii_uppercase() {
        b'A' => Some(b'T'),
        b'C' => Some(b'G'),
        b'G' => Some(b'C'),
        b'T' | b'U' => Some(b'A'),
        _ => None,
    }
}

/// Whether a key's two bases are the Watson-Crick pair, which is a match rather than a
/// substitution and so is not in the table.
fn matched_pair(r: u8, d: u8) -> bool {
    matches!(
        (r, d),
        (b'A', b'T') | (b'C', b'G') | (b'G', b'C') | (b'U', b'A')
    )
}

/// A mismatch key in the published naming, for messages and coverage reports.
fn key_text(r: u8, d: u8, pos: usize) -> String {
    format!("r{}:d{},{pos}", r as char, d as char)
}

impl CfdMatrix {
    /// Read a table the user installed.
    ///
    /// The format is the published key naming, one weight a line, so a table can be pasted or
    /// exported straight from the paper's supplementary material without being reinterpreted on
    /// the way:
    ///
    /// ```text
    /// # anything after a hash is a comment
    /// rU:dG,13   0.33      # a mismatch: guide U facing target G, 13 bases from the 5' end
    /// rA:dA,1,0.75         # the same, comma-separated
    /// GG,1.0               # a PAM weight, keyed on the PAM's last two bases
    /// pam AGG 0.26         # the same, written out; only the last two bases are used
    /// ```
    ///
    /// Fields may be separated by commas, tabs, semicolons or spaces, so the comma inside a
    /// published key is read as a separator like any other. The value is the last number on the
    /// line. A first line whose last field is not a number is taken for a header and reported;
    /// any later line that cannot be read is an error naming its number, because a table of
    /// weights read half way is worse than one refused. A key given twice takes the value of
    /// its last line.
    pub fn parse(text: &str) -> Result<(CfdMatrix, Vec<String>), CfdError> {
        let mut m = CfdMatrix::default();
        let mut notes = Vec::new();
        let mut seen_entry = false;
        for (i, raw) in text.lines().enumerate() {
            let line = i + 1;
            if line > MAX_LINES {
                return Err(CfdError::TooLong);
            }
            // A comment runs to the end of the line, so a weight may carry a note beside it.
            let body = match raw.find('#') {
                Some(j) => raw.get(..j).unwrap_or(""),
                None => raw,
            };
            let fields: Vec<&str> = body
                .split(|c: char| c == ',' || c == ';' || c.is_whitespace())
                .map(str::trim)
                .filter(|f| !f.is_empty())
                .collect();
            if fields.is_empty() {
                continue;
            }
            let Some((value_text, keys)) = fields.split_last() else {
                continue;
            };
            let Ok(value) = value_text.parse::<f64>() else {
                if !seen_entry {
                    notes.push(format!(
                        "line {line} was read as a header and passed over: {}",
                        body.trim()
                    ));
                    continue;
                }
                return Err(CfdError::Line {
                    line,
                    why: format!("{value_text:?} is not a weight"),
                });
            };
            if !value.is_finite() {
                return Err(CfdError::Line {
                    line,
                    why: format!("{value_text:?} is not a finite weight"),
                });
            }
            match m.insert(keys, value) {
                Ok(()) => seen_entry = true,
                Err(why) => {
                    if !seen_entry {
                        notes.push(format!(
                            "line {line} was read as a header and passed over: {}",
                            body.trim()
                        ));
                        continue;
                    }
                    return Err(CfdError::Line { line, why });
                }
            }
        }
        if m.mismatch.is_empty() && m.pam.is_empty() {
            return Err(CfdError::Empty);
        }
        Ok((m, notes))
    }

    /// Add one weight from the key fields of a line. `Err` carries why the key wasn't read.
    fn insert(&mut self, keys: &[&str], value: f64) -> Result<(), String> {
        // An explicit keyword is allowed, so a table may say which kind of weight a line holds.
        let (kind, keys) = match keys.split_first() {
            Some((first, rest))
                if !rest.is_empty()
                    && matches!(
                        first.to_ascii_lowercase().as_str(),
                        "mismatch" | "mm" | "pam"
                    ) =>
            {
                (Some(first.to_ascii_lowercase()), rest)
            }
            _ => (None, keys),
        };
        let want_pam = kind.as_deref() == Some("pam");
        let want_mm = matches!(kind.as_deref(), Some("mismatch") | Some("mm"));
        match keys {
            // A PAM: its last two bases.
            [pam] if !want_mm => {
                let bases: Vec<u8> = pam.bytes().filter_map(dna_base).collect();
                if bases.len() != pam.len() || bases.len() < PAM_KEY_LEN {
                    return Err(format!("{pam:?} is not a PAM of A, C, G and T"));
                }
                let last = bases
                    .get(bases.len() - PAM_KEY_LEN..)
                    .ok_or_else(|| format!("{pam:?} is too short for a PAM weight"))?;
                let mut key = [0u8; PAM_KEY_LEN];
                for (slot, b) in key.iter_mut().zip(last) {
                    *slot = *b;
                }
                self.pam.insert(key, value);
                Ok(())
            }
            // A mismatch: `rU:dG` and a position, which the published key joins with a comma.
            [pair, pos] if !want_pam => {
                let (r, d) = parse_pair(pair)?;
                let pos: usize = pos
                    .parse()
                    .map_err(|_| format!("{pos:?} is not a spacer position"))?;
                if pos == 0 {
                    return Err("spacer positions are 1-based, so 0 is not one".to_string());
                }
                if matched_pair(r, d) {
                    return Err(format!(
                        "{} is a matched pair, not a substitution: a position that matches \
                         scores 1 and needs no weight",
                        key_text(r, d, pos)
                    ));
                }
                self.mismatch.insert((r, d, pos), value);
                Ok(())
            }
            [] => Err("no key, only a number".to_string()),
            _ => Err(format!(
                "{:?} is neither a PAM nor a key like rU:dG,13",
                keys.join(" ")
            )),
        }
    }

    /// Whether there is anything here to score with.
    pub fn is_empty(&self) -> bool {
        self.mismatch.is_empty() && self.pam.is_empty()
    }

    /// What this table holds, for a spacer of `spacer_len` bases.
    pub fn coverage(&self, spacer_len: usize) -> Coverage {
        let mut missing = Vec::new();
        let mut missing_count = 0usize;
        let mut present = 0usize;
        for pos in 1..=spacer_len {
            for &r in b"ACGU" {
                for &d in b"ACGT" {
                    if matched_pair(r, d) {
                        continue;
                    }
                    if self.mismatch.contains_key(&(r, d, pos)) {
                        present += 1;
                    } else {
                        missing_count += 1;
                        if missing.len() < SHOWN {
                            missing.push(key_text(r, d, pos));
                        }
                    }
                }
            }
        }
        let mut pam_present = 0usize;
        for &a in b"ACGT" {
            for &b in b"ACGT" {
                if self.pam.contains_key(&[a, b]) {
                    pam_present += 1;
                } else {
                    missing_count += 1;
                    if missing.len() < SHOWN {
                        missing.push(format!("{}{}", a as char, b as char));
                    }
                }
            }
        }
        Coverage {
            mismatch: present,
            mismatch_wanted: SUBSTITUTIONS * spacer_len,
            pam: pam_present,
            pam_wanted: PAM_ENTRIES,
            complete: missing_count == 0,
            missing,
            missing_count,
        }
    }

    /// The weight for one guide base facing one protospacer base at `pos` (1-based from the 5'
    /// end of the spacer), or `None` when the two bases match.
    ///
    /// `protospacer` is the base as read on the protospacer's own strand; the published key
    /// names the base opposite it, so it is complemented here.
    pub fn weight(&self, guide: u8, protospacer: u8, pos: usize) -> Result<Option<f64>, CfdError> {
        let r = rna_base(guide)
            .ok_or_else(|| CfdError::NotApplicable(format!("{} is not a base", guide as char)))?;
        let site = dna_base(protospacer).ok_or_else(|| {
            CfdError::NotApplicable(format!("{} is not a base", protospacer as char))
        })?;
        // Equal bases are a match, whichever alphabet they were written in.
        if rna_base(site) == Some(r) {
            return Ok(None);
        }
        let d = complement_base(site).ok_or_else(|| {
            CfdError::NotApplicable(format!("{} is not a base", protospacer as char))
        })?;
        self.mismatch
            .get(&(r, d, pos))
            .copied()
            .map(Some)
            .ok_or_else(|| CfdError::Missing(key_text(r, d, pos)))
    }

    /// The weight for a PAM, keyed on its last two bases.
    pub fn pam_weight(&self, pam: &str) -> Result<f64, CfdError> {
        let bases: Vec<u8> = pam.bytes().filter_map(dna_base).collect();
        if bases.len() != pam.len() || bases.len() < PAM_KEY_LEN {
            return Err(CfdError::NotApplicable(format!(
                "{pam:?} is not a PAM of A, C, G and T, so it has no CFD weight"
            )));
        }
        let last = bases
            .get(bases.len() - PAM_KEY_LEN..)
            .ok_or_else(|| CfdError::NotApplicable(format!("{pam:?} is too short")))?;
        let mut key = [0u8; PAM_KEY_LEN];
        for (slot, b) in key.iter_mut().zip(last) {
            *slot = *b;
        }
        self.pam
            .get(&key)
            .copied()
            .ok_or_else(|| CfdError::Missing(format!("{}{}", key[0] as char, key[1] as char)))
    }

    /// The CFD score of one site: the product of the mismatch weights and the PAM weight.
    ///
    /// `spacer` and `protospacer` are read 5'→3' on their own strands and must be the same
    /// length. The result is not clamped: with the published weights it falls in 0..=1, and a
    /// table that gives more than that is the table's business, not something to hide.
    pub fn score(&self, spacer: &str, protospacer: &str, pam: &str) -> Result<f64, CfdError> {
        let guide = spacer.as_bytes();
        let site = protospacer.as_bytes();
        if guide.len() != site.len() {
            return Err(CfdError::NotApplicable(format!(
                "CFD compares a spacer with a protospacer of the same length, not {} with {}",
                guide.len(),
                site.len()
            )));
        }
        if guide.is_empty() {
            return Err(CfdError::NotApplicable(
                "an empty spacer has no CFD score".to_string(),
            ));
        }
        let mut score = self.pam_weight(pam)?;
        for (i, (&g, &s)) in guide.iter().zip(site).enumerate() {
            if let Some(w) = self.weight(g, s, i + 1)? {
                score *= w;
            }
        }
        Ok(score)
    }
}

/// `rU:dG` → the two bases of a mismatch key.
fn parse_pair(pair: &str) -> Result<(u8, u8), String> {
    let bad = || format!("{pair:?} is not a key like rU:dG");
    let (left, right) = pair.split_once(':').ok_or_else(bad)?;
    let left = left.trim();
    let right = right.trim();
    let r = left
        .strip_prefix(['r', 'R'])
        .filter(|s| s.len() == 1)
        .and_then(|s| rna_base(*s.as_bytes().first()?))
        .ok_or_else(bad)?;
    let d = right
        .strip_prefix(['d', 'D'])
        .filter(|s| s.len() == 1)
        .and_then(|s| dna_base(*s.as_bytes().first()?))
        .ok_or_else(bad)?;
    Ok((r, d))
}

/// Whether CFD's weights apply to this nuclease and spacer length at all.
///
/// They were measured for SpCas9: a 20-base spacer with the PAM 3' of the protospacer. The PAM
/// table covers all sixteen dinucleotides, which is what makes a hit at a non-canonical PAM
/// scorable, so a PAM-relaxed SpCas9 variant is included; a 5'-PAM nuclease such as Cas12a and
/// any other spacer length are not.
pub fn applies(n: &Nuclease, spacer_len: usize) -> Result<(), CfdError> {
    if n.targets_rna() {
        return Err(CfdError::NotApplicable(format!(
            "{} targets RNA: CFD's weights are for Cas9 cutting DNA",
            n.name
        )));
    }
    if n.pam_side != PamSide::ThreePrime || !n.pam_required {
        return Err(CfdError::NotApplicable(format!(
            "CFD's weights are for a PAM 3' of the protospacer, which {} does not have",
            n.name
        )));
    }
    if spacer_len != CFD_LEN {
        return Err(CfdError::NotApplicable(format!(
            "CFD's weights are published for a {CFD_LEN}-base spacer, not {spacer_len}"
        )));
    }
    Ok(())
}

/// The guide's aggregate specificity from the CFD scores of its off-targets, as a percentage.
///
/// `100 / (1 + Σ CFD)` over the off-target sites, which is the aggregate form SnappieSnap uses
/// for the MIT/Hsu scores written with CFD's 0..=1 scale: 100 % is a guide with nothing else to
/// cut in the space searched. Doench 2016 defines no aggregate score, and every report that
/// shows this one says so.
pub fn specificity(scores: &[f64]) -> f64 {
    let sum: f64 = scores.iter().copied().filter(|s| s.is_finite()).sum();
    if sum <= 0.0 {
        return 100.0;
    }
    (100.0 / (1.0 + sum)).clamp(0.0, 100.0)
}

/// What scoring a report with a matrix produced.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct Scored {
    /// Hits that got a score.
    pub scored: usize,
    /// Hits left without one, and why not.
    pub unscored: usize,
    /// Keys the table was missing, named once each.
    pub missing: Vec<String>,
}

/// Score every hit of `report` with `matrix`, in place, and work out the guide's aggregate
/// specificity.
///
/// A hit that CFD does not cover keeps `cfd: None`: a bulged alignment (the weights are for
/// substitutions), a protospacer of another length, or a PAM or base the table has no weight
/// for. The aggregate is only set when every off-target found could be scored and the search
/// ran to the end, for the same reason the MIT/Hsu aggregate is: a partial sum flatters a guide.
/// Notes are added saying which matrix was used and what it could not reach.
pub fn annotate(report: &mut Report, matrix: &CfdMatrix, n: &Nuclease, source: &str) -> Scored {
    let spacer = report.spacer.clone();
    if let Err(e) = applies(n, spacer.len()) {
        report.notes.push(format!("no CFD score: {e}"));
        return Scored {
            scored: 0,
            unscored: report.hits.len(),
            missing: Vec::new(),
        };
    }
    let mut missing: Vec<String> = Vec::new();
    let mut scored = 0usize;
    let mut unscored = 0usize;
    for hit in &mut report.hits {
        if hit.bulge.is_some() {
            unscored += 1;
            continue;
        }
        match matrix.score(&spacer, &hit.protospacer, &hit.pam) {
            Ok(v) => {
                hit.cfd = Some(v);
                scored += 1;
            }
            Err(CfdError::Missing(key)) => {
                unscored += 1;
                if !missing.contains(&key) {
                    missing.push(key);
                }
            }
            Err(_) => unscored += 1,
        }
    }
    // Exact matches are the guide's own site, not an off-target, so they are left out of the
    // sum exactly as they are for MIT/Hsu.
    let complete = unscored == 0 && !report.truncated && !report.space.truncated;
    report.cfd_specificity = complete.then(|| {
        let scores: Vec<f64> = report
            .hits
            .iter()
            .filter(|h| !h.exact)
            .filter_map(|h| h.cfd)
            .collect();
        specificity(&scores)
    });
    report.notes.push(format!(
        "CFD scored with the matrix installed from {source} (Doench J. G. et al. (2016) \
         Nat. Biotechnol. 34:184-191); SnappieSnap ships no CFD weights"
    ));
    if !missing.is_empty() {
        let shown = missing
            .iter()
            .take(SHOWN)
            .cloned()
            .collect::<Vec<_>>()
            .join(", ");
        let more = missing.len().saturating_sub(SHOWN);
        report.notes.push(format!(
            "{unscored} hits have no CFD score: the installed matrix has no weight for {shown}{}",
            if more > 0 {
                format!(" and {more} more keys")
            } else {
                String::new()
            }
        ));
    } else if unscored > 0 {
        report.notes.push(format!(
            "{unscored} hits have no CFD score: a bulged alignment is scored by no published \
             CFD weight, which is for substitutions"
        ));
    }
    if report.cfd_specificity.is_some() {
        report.notes.push(
            "the aggregate CFD specificity is `100/(1 + Σ CFD)`, the form used for the MIT/Hsu \
             scores: Doench 2016 publishes per-site weights and no aggregate"
                .to_string(),
        );
    }
    Scored {
        scored,
        unscored,
        missing,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A table of made-up weights, complete for a 20-base spacer, so the algorithm can be
    /// tested without any published value: every substitution weighs 0.5, every PAM 0.25.
    fn flat_table(mm: f64, pam: f64) -> CfdMatrix {
        let mut text = String::new();
        for pos in 1..=CFD_LEN {
            for &r in b"ACGU" {
                for &d in b"ACGT" {
                    if matched_pair(r, d) {
                        continue;
                    }
                    text.push_str(&format!("r{}:d{},{pos},{mm}\n", r as char, d as char));
                }
            }
        }
        for &a in b"ACGT" {
            for &b in b"ACGT" {
                text.push_str(&format!("{}{},{pam}\n", a as char, b as char));
            }
        }
        let (m, notes) = CfdMatrix::parse(&text).expect("a complete flat table parses");
        assert!(notes.is_empty(), "a table of weights has no header");
        m
    }

    #[test]
    fn a_perfect_match_scores_the_pam_weight_alone() {
        let m = flat_table(0.5, 1.0);
        let spacer = "ACGTACGTACGTACGTACGT";
        assert_eq!(m.score(spacer, spacer, "AGG"), Ok(1.0));
        let m = flat_table(0.5, 0.25);
        assert_eq!(m.score(spacer, spacer, "AGG"), Ok(0.25));
    }

    #[test]
    fn each_mismatch_multiplies_its_weight_in() {
        let m = flat_table(0.5, 1.0);
        let spacer = "AAAAAAAAAAAAAAAAAAAA";
        // Three positions differ, so three factors of 0.5.
        let site = "CAAAAAAAAAAAAAAAAACC";
        let got = m.score(spacer, site, "TGG").expect("scorable");
        assert!(
            (got - 0.125).abs() < 1e-12,
            "three mismatches at 0.5 each: {got}"
        );
    }

    #[test]
    fn the_pam_weight_is_keyed_on_its_last_two_bases() {
        let mut text = String::new();
        text.push_str("rU:dG,1,0.5\n");
        text.push_str("GG,1.0\n");
        text.push_str("TG,0.1\n");
        let (m, _) = CfdMatrix::parse(&text).expect("parses");
        assert_eq!(m.pam_weight("AGG"), Ok(1.0));
        assert_eq!(m.pam_weight("CGG"), Ok(1.0));
        assert_eq!(m.pam_weight("ATG"), Ok(0.1));
        // A PAM with no weight is named, not guessed at.
        assert_eq!(
            m.pam_weight("AGA"),
            Err(CfdError::Missing("GA".to_string()))
        );
    }

    #[test]
    fn the_published_key_names_the_base_opposite_the_protospacer() {
        // Guide A facing a protospacer C: the key names the base opposite the C, which is G.
        let (m, _) = CfdMatrix::parse("rA:dG,5,0.42\nGG,1.0\n").expect("parses");
        assert_eq!(m.weight(b'A', b'C', 5), Ok(Some(0.42)));
        // The same pair at another position is a different weight, and absent here.
        assert_eq!(
            m.weight(b'A', b'C', 6),
            Err(CfdError::Missing("rA:dG,6".to_string()))
        );
    }

    #[test]
    fn a_matched_position_has_no_weight_and_contributes_nothing() {
        let (m, _) = CfdMatrix::parse("rA:dG,5,0.42\nGG,1.0\n").expect("parses");
        assert_eq!(m.weight(b'A', b'A', 5), Ok(None));
        assert_eq!(m.weight(b'T', b'T', 5), Ok(None));
        // U and T are the same base in different alphabets.
        assert_eq!(m.weight(b'U', b'T', 5), Ok(None));
    }

    #[test]
    fn a_matched_pair_in_key_space_is_refused_as_a_substitution() {
        // rA:dT is A facing T on the other strand: a match, which needs no weight.
        let e = CfdMatrix::parse("rU:dG,1,0.5\nrA:dT,1,0.9\n").expect_err("refused");
        assert!(
            matches!(&e, CfdError::Line { line: 2, why } if why.contains("matched pair")),
            "{e:?}"
        );
    }

    #[test]
    fn separators_and_comments_are_all_read_the_same_way() {
        let text = "\
# a comment line
rU:dG,13,0.33
rU:dG\t14\t0.44
rU:dG 15 0.55
rU:dG;16;0.66
mismatch rU:dG 17 0.77   # with its kind written out
GG,1.0
pam AGG 0.26
";
        let (m, notes) = CfdMatrix::parse(text).expect("parses");
        assert!(notes.is_empty(), "{notes:?}");
        assert_eq!(m.weight(b'T', b'C', 13), Ok(Some(0.33)));
        assert_eq!(m.weight(b'T', b'C', 14), Ok(Some(0.44)));
        assert_eq!(m.weight(b'T', b'C', 15), Ok(Some(0.55)));
        assert_eq!(m.weight(b'T', b'C', 16), Ok(Some(0.66)));
        assert_eq!(m.weight(b'T', b'C', 17), Ok(Some(0.77)));
        // Only the last two bases are keyed on, and a key written twice takes its last value.
        assert_eq!(m.pam_weight("AGG"), Ok(0.26));
        assert_eq!(m.pam_weight("TGG"), Ok(0.26));
    }

    #[test]
    fn a_header_line_is_passed_over_but_a_later_bad_line_is_an_error() {
        let (m, notes) = CfdMatrix::parse("key,value\nrU:dG,13,0.33\n").expect("parses");
        assert_eq!(m.weight(b'T', b'C', 13), Ok(Some(0.33)));
        assert_eq!(notes.len(), 1, "{notes:?}");
        assert!(notes.first().is_some_and(|n| n.contains("header")));
        let e = CfdMatrix::parse("rU:dG,13,0.33\nnonsense here\n").expect_err("refused");
        assert!(matches!(e, CfdError::Line { line: 2, .. }), "{e:?}");
    }

    #[test]
    fn an_empty_or_commented_table_is_refused() {
        assert_eq!(CfdMatrix::parse(""), Err(CfdError::Empty));
        assert_eq!(CfdMatrix::parse("# nothing here\n\n"), Err(CfdError::Empty));
    }

    #[test]
    fn coverage_counts_what_a_complete_table_needs() {
        let m = flat_table(0.5, 0.25);
        let c = m.coverage(CFD_LEN);
        assert_eq!(c.mismatch, MISMATCH_ENTRIES);
        assert_eq!(c.mismatch_wanted, MISMATCH_ENTRIES);
        assert_eq!(c.pam, PAM_ENTRIES);
        assert!(c.complete, "{c:?}");
        assert_eq!(c.missing_count, 0);

        let (partial, _) = CfdMatrix::parse("rU:dG,13,0.33\n").expect("parses");
        let c = partial.coverage(CFD_LEN);
        assert_eq!(c.mismatch, 1);
        assert_eq!(c.pam, 0);
        assert!(!c.complete);
        assert_eq!(c.missing_count, MISMATCH_ENTRIES - 1 + PAM_ENTRIES);
        assert_eq!(c.missing.len(), SHOWN, "a few named as an example");
    }

    #[test]
    fn a_site_of_another_length_is_not_scored_rather_than_guessed_at() {
        let m = flat_table(0.5, 1.0);
        let e = m
            .score("AAAAAAAAAAAAAAAAAAAA", "AAAAAAAAAAAAAAAAAAA", "AGG")
            .expect_err("refused");
        assert!(matches!(e, CfdError::NotApplicable(_)), "{e:?}");
    }

    #[test]
    fn an_ambiguity_code_has_no_weight() {
        let m = flat_table(0.5, 1.0);
        let e = m
            .score("AAAAAAAAAAAAAAAAAAAA", "NAAAAAAAAAAAAAAAAAAA", "AGG")
            .expect_err("refused");
        assert!(matches!(e, CfdError::NotApplicable(_)), "{e:?}");
        let e = m
            .score("AAAAAAAAAAAAAAAAAAAA", "AAAAAAAAAAAAAAAAAAAA", "ANG")
            .expect_err("refused");
        assert!(matches!(e, CfdError::NotApplicable(_)), "{e:?}");
    }

    #[test]
    fn the_aggregate_is_100_for_a_guide_with_nothing_else_to_cut() {
        assert_eq!(specificity(&[]), 100.0);
        // One off-target that cuts as well as the real site halves the specificity.
        let got = specificity(&[1.0]);
        assert!((got - 50.0).abs() < 1e-12, "{got}");
        let got = specificity(&[0.5, 0.5]);
        assert!((got - 50.0).abs() < 1e-12, "{got}");
        // A score is never negative or over 100, whatever the sum.
        assert!((0.0..=100.0).contains(&specificity(&[f64::MAX])));
    }

    #[test]
    fn a_table_longer_than_the_cap_is_refused() {
        let mut text = String::new();
        for _ in 0..=MAX_LINES {
            text.push_str("GG,1.0\n");
        }
        assert_eq!(CfdMatrix::parse(&text), Err(CfdError::TooLong));
    }

    #[test]
    fn weights_are_kept_as_the_table_gave_them() {
        // Not our business to clamp a weight: a mangled table should look mangled.
        let (m, _) = CfdMatrix::parse("rU:dG,1,2.5\nGG,1.0\n").expect("parses");
        assert_eq!(m.weight(b'T', b'C', 1), Ok(Some(2.5)));
    }

    // --- scoring a whole report ----------------------------------------------------------

    /// A linear molecule holding the guide's own site and one off-target, both with an NGG PAM.
    fn searched(spacer: &str, off: &str) -> Report {
        use snappiesnap_doc::{Alphabet, Molecule, Seq, Topology};
        let text = format!(
            "TTCTGACAGTCATGCATGAC{spacer}AGG\
             GATCAGCATCAGCATGACTG{off}TGG\
             CATGACTGCATGACTGCATG"
        );
        let m = Molecule::new(
            "test",
            Seq::new(Alphabet::Dna, text.as_str()).expect("DNA"),
            Topology::Linear,
        )
        .expect("a molecule");
        super::super::offtarget::search(
            "g",
            spacer,
            super::super::nuclease::lookup("SpCas9").expect("built in"),
            &[super::super::offtarget::Target {
                name: "test",
                molecule: &m,
            }],
            &super::super::offtarget::Params::default(),
        )
        .expect("a search")
    }

    #[test]
    fn annotating_scores_every_hit_and_aggregates_the_off_targets() {
        let spacer = "ACGTACGTACGTACGTACGA";
        // Two positions differ: 1 (A->C) and 20 (A->C).
        let off = "CCGTACGTACGTACGTACGC";
        let mut r = searched(spacer, off);
        assert_eq!(r.exact, 1, "the guide's own site is there");
        let n = super::super::nuclease::lookup("SpCas9").expect("built in");
        let m = flat_table(0.5, 1.0);
        let out = annotate(&mut r, &m, n, "a test table");
        assert_eq!(out.unscored, 0, "{:?}", out.missing);
        assert_eq!(out.scored, r.hits.len());
        // The exact site scores the PAM weight alone, which is 1 here.
        let exact = r.hits.iter().find(|h| h.exact).expect("the own site");
        assert_eq!(exact.cfd, Some(1.0));
        // The off-target has two mismatches at 0.5 each.
        let hit = r
            .hits
            .iter()
            .find(|h| h.protospacer == off)
            .expect("the off-target");
        assert_eq!(hit.mismatches, 2);
        assert_eq!(hit.cfd, Some(0.25));
        // 100/(1 + 0.25), with the guide's own site left out of the sum.
        let spec = r.cfd_specificity.expect("every hit scored");
        assert!((spec - 80.0).abs() < 1e-9, "{spec}");
        assert!(
            r.notes.iter().any(|x| x.contains("a test table")),
            "the matrix used is named: {:?}",
            r.notes
        );
        assert!(
            r.notes.iter().any(|x| x.contains("100/(1 + Σ CFD)")),
            "the aggregate's form is stated: {:?}",
            r.notes
        );
    }

    #[test]
    fn a_missing_weight_leaves_that_hit_unscored_and_says_which_key() {
        let spacer = "ACGTACGTACGTACGTACGA";
        let off = "CCGTACGTACGTACGTACGC";
        let mut r = searched(spacer, off);
        // A table with the PAM weights but no mismatch weight at all.
        let (m, _) = CfdMatrix::parse("GG,1.0\nTG,1.0\nAG,1.0\nCG,1.0\n").expect("parses");
        let n = super::super::nuclease::lookup("SpCas9").expect("built in");
        let out = annotate(&mut r, &m, n, "a partial table");
        assert!(out.unscored > 0);
        assert!(!out.missing.is_empty(), "the missing keys are named");
        // The exact site needs no mismatch weight, so it still scores.
        let exact = r.hits.iter().find(|h| h.exact).expect("the own site");
        assert_eq!(exact.cfd, Some(1.0));
        // A partial sum would flatter the guide, so there is no aggregate.
        assert_eq!(r.cfd_specificity, None);
        assert!(
            r.notes.iter().any(|x| x.contains("no weight for")),
            "{:?}",
            r.notes
        );
    }

    #[test]
    fn a_report_cfd_cannot_cover_is_left_alone_with_a_reason() {
        let spacer = "ACGTACGTACGTACGTACGA";
        let mut r = searched(spacer, "CCGTACGTACGTACGTACGC");
        // Score it as though the guide were on a nuclease CFD says nothing about.
        let m = flat_table(0.5, 1.0);
        if let Some(cas12a) = super::super::nuclease::lookup("AsCas12a") {
            let out = annotate(&mut r, &m, cas12a, "a test table");
            assert_eq!(out.scored, 0);
            assert!(r.hits.iter().all(|h| h.cfd.is_none()));
            assert_eq!(r.cfd_specificity, None);
            assert!(
                r.notes.iter().any(|x| x.contains("no CFD score")),
                "{:?}",
                r.notes
            );
        }
    }

    #[test]
    fn without_a_matrix_the_report_says_so_rather_than_showing_nothing() {
        let r = searched("ACGTACGTACGTACGTACGA", "CCGTACGTACGTACGTACGC");
        assert!(r.hits.iter().all(|h| h.cfd.is_none()));
        assert_eq!(r.cfd_specificity, None);
        assert!(
            r.notes
                .iter()
                .any(|x| x.contains("no CFD score") && x.contains("Install the matrix")),
            "{:?}",
            r.notes
        );
    }

    #[test]
    fn cfd_applies_to_spcas9_and_not_to_cas12a_or_cas13() {
        let spcas9 = super::super::nuclease::lookup("SpCas9").expect("built in");
        assert_eq!(applies(spcas9, 20), Ok(()));
        assert!(applies(spcas9, 21).is_err(), "another spacer length");
        if let Some(cas12a) = super::super::nuclease::lookup("AsCas12a") {
            assert!(applies(cas12a, 20).is_err(), "a 5' PAM");
        }
    }
}
