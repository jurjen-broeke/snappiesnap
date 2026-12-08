//! Primers: adding and removing them, and where they bind. Tm arrives in M5.

use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::{Value, json};
use snappiesnap_bio::design::{DesignOptions, design};
use snappiesnap_bio::primers::{BindingRules, BindingSite, binding_sites, sites_with_prefs};
use snappiesnap_bio::screen::{self, Counter, Role};
use snappiesnap_bio::structure;
use snappiesnap_bio::tm::{TmConditions, gc_fraction, tm};
use snappiesnap_doc::{Alphabet, PrimerId, Range, Seq};

use super::experiment::{Pool, enzyme_pool};
use super::residue_bytes;
use crate::{CmdError, CommandSpec, ErrorCode, Session};

pub(super) fn specs() -> Vec<CommandSpec> {
    vec![
        CommandSpec::edit(
            "add_primer",
            "Add Primer",
            "Store a primer with the molecule. Returns the new primer's id.",
            add_primer,
        )
        .menu("Primers/Add Primer…")
        .example(json!({"name": "fwd", "residues": "ACGTACGTAC", "description": "example"})),
        CommandSpec::edit(
            "edit_primer",
            "Edit Primer",
            "Change a primer's name, sequence (5'->3') or description, by id; what isn't given stays.",
            edit_primer,
        )
        .menu("Primers/Edit Primer…")
        .example(json!({"id": 1, "name": "renamed"})),
        CommandSpec::edit(
            "remove_primer",
            "Delete Primer",
            "Remove a primer by id.",
            remove_primer,
        )
        .menu("Primers/Delete Primer")
        .example(json!({"id": 1})),
        CommandSpec::query(
            "primer_sites",
            "Primer Binding Sites",
            "Where each primer binds, under the session's binding rules (primer_binding: matched 3' bases for short and long primers, isolated mismatches, minimum Tm). Giving any of `window`, `mismatches`, `clamp` uses that rule instead: the 3'-terminal `window` bases pair with at most `mismatches` mismatches, none in the last `clamp` bases (others default to 10, 1, 3); the annealed stretch extends 5'-ward while bases pair. `primary` sites pair exactly over at least 15 bases (or the whole primer).",
            primer_sites,
        )
        .example(json!({}))
        .example(json!({"window": 15, "mismatches": 0, "clamp": 15})),
        CommandSpec::query(
            "tm",
            "Melting Temperature",
            "Tm of an oligo with its exact complement (nearest-neighbour, SantaLucia 1998; salt correction with Mg2+ as sodium equivalent, von Ahsen 2001), and its GC content. Conditions default to 100 nM oligo, 100 mM Na+, no Mg2+.",
            tm_command,
        )
        .needs_document(false)
        .example(json!({"residues": "CGTTGCATGCAAGCTT"}))
        .example(json!({"residues": "CGTTGCATGCAAGCTT", "conditions": {"oligo_nm": 250, "na_mm": 50, "mg_mm": 1.5, "dntp_mm": 0.2}})),
        CommandSpec::query(
            "design_primers",
            "Design Primers",
            "Design forward and reverse primers that amplify `range` (best pairs first). Primers start at the range ends, or up to `search` bases outside them. Scored on Tm (target 60 °C, nearest-neighbour), GC 40-60 %, 3' GC clamp, runs and repeats, 3' self- and cross-complementarity, Tm difference and other binding sites. Use add_primer to keep a pair.",
            design_primers,
        )
        .menu("Primers/Design Primers…")
        .example(json!({"range": {"start": 0, "end": 12}, "min_len": 5, "max_len": 6}))
        .example(json!({"range": {"start": 2, "end": 12}, "min_len": 5, "max_len": 6, "target_tm": 20, "search": 1, "count": 3})),
        CommandSpec::query(
            "screening_primers",
            "Screening Primers",
            "Design the PCR that tells an edited clone from an unedited one. `range` is the stretch that changed on the open construct — a knock-in cassette, a CRISPR indel, a prime edit, a ligation junction. Both primers sit outside it by `flank` bases (default 40), so the band covers the new sequence and can be sequenced across it. The pair is then run, in simulation and with the same code as the pcr command, against every other template that will be in the tube: `unedited` (the construct before the edit, by open document id) and `must_not_amplify` (the donor, the empty vector, anything that must give no band). The usual advice is to put one primer outside the homology arm; running the PCR on the donor **is** that check, so it is checked rather than assumed. A pair that amplifies the donor, gives more than one band, or gives a band the same size as the unedited construct is reported with the reason and sorted last. When the stretch that changed is too long for one band, each junction is screened on its own. Band sizes are product lengths, not what a gel will resolve; `resolve` (default 0.1) is the fraction by which two bands must differ to count as distinguishable, a rule of thumb. A single-base change never alters the band size, and the report says so rather than pretending a gel could see it.",
            screening_primers,
        )
        .menu("Primers/Screening Primers…")
        .example(json!({"range": {"start": 20, "end": 40}}))
        .example(json!({"range": {"start": 20, "end": 40}, "unedited": 1, "must_not_amplify": [2], "flank": 20, "min_product": 100, "max_product": 600, "count": 3})),
        CommandSpec::query(
            "screening_digest",
            "Screening Digest",
            "Cut the screening band so a gel can read the edit when the band's size can't. `forward` and `reverse` are the pair that makes the band — screening_primers designs them, and a single-base edit leaves both clones the same length, which is what this is for. The band is amplified in simulation on the open construct and on every other template (`unedited`, `must_not_amplify`, by open document id), each product is then digested, and the suggestions whose lanes run apart on an agarose gel at `agarose` % are returned best first. A suggestion whose cut *count* differs between the templates has `site_changed: true` and comes first: that is a site the edit itself made or destroyed, and it reads the same whatever the band's length. An uncut lane is also what a failed digest looks like, and such a suggestion says so. `enzymes` limits the search to those names; `set` searches only an enzyme set of the user's own, so every suggestion is one the lab can run, and `include_out_of_stock` widens that and marks the ones needing an enzyme the set hasn't got. Default without either: every enzyme sold by a supplier.",
            screening_digest,
        )
        .menu("Primers/Screening Digest\u{2026}")
        .example(json!({"forward": "CACCGTTGCATGCAAGCTTG", "reverse": "CAGGGTTTTCCCAGTCACGA"}))
        .example(json!({"forward": "CACCGTTGCATGCAAGCTTG", "reverse": "CAGGGTTTTCCCAGTCACGA", "enzymes": ["EcoRI", "BamHI"], "agarose": 2.0, "limit": 5})),
        CommandSpec::query(
            "primer_checks",
            "Check Primer Structure",
            "Hairpins and dimers of an oligo by free energy (ΔG at 37 °C, kcal/mol; nearest-neighbour stacks with salt correction, hairpin loops after SantaLucia & Hicks 2004; ungapped structures only). With `partner`, also the cross-dimer. Warnings follow common limits: hairpin -3 (-2 at the 3' end), dimer -9 (-5 at a 3' end).",
            primer_checks,
        )
        .needs_document(false)
        .example(json!({"residues": "GTAAAACGACGGCCAGTG"}))
        .example(json!({"residues": "TTTTTTGAATTC", "partner": "CCCCGAATTC"})),
    ]
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct AddParams {
    name: String,
    /// Primer sequence, 5'→3' (DNA IUPAC letters; whitespace is ignored).
    residues: String,
    #[serde(default)]
    description: String,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct EditParams {
    id: PrimerId,
    name: Option<String>,
    /// New sequence, 5'->3' (whitespace is ignored).
    residues: Option<String>,
    description: Option<String>,
}

fn edit_primer(s: &mut Session, p: EditParams) -> Result<Value, CmdError> {
    let m = s.molecule_mut()?;
    let mut primer = m
        .primers()
        .iter()
        .find(|x| x.id == p.id)
        .cloned()
        .ok_or_else(|| {
            CmdError::new(crate::ErrorCode::NotFound, format!("no primer {}", p.id.0))
                .with_hint("primer_sites lists the primers and their ids")
        })?;
    if let Some(name) = p.name {
        primer.name = name;
    }
    if let Some(r) = p.residues {
        primer.seq = Seq::new(Alphabet::Dna, residue_bytes(&r))?;
    }
    if let Some(d) = p.description {
        primer.description = d;
    }
    m.update_primer(primer)?;
    Ok(json!({ "id": p.id }))
}

fn add_primer(s: &mut Session, p: AddParams) -> Result<Value, CmdError> {
    let seq = Seq::new(Alphabet::Dna, residue_bytes(&p.residues))?;
    let id = s.molecule_mut()?.add_primer(&p.name, seq, &p.description)?;
    Ok(json!({ "id": id }))
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct IdParams {
    id: PrimerId,
}

fn remove_primer(s: &mut Session, p: IdParams) -> Result<Value, CmdError> {
    s.molecule_mut()?.remove_primer(p.id)?;
    Ok(json!({}))
}

#[derive(Default, Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
struct SitesParams {
    /// Conditions for the Tm values.
    conditions: Conditions,
    /// 3'-terminal bases that must pair (at least 10).
    window: Option<usize>,
    /// Mismatches allowed in the window.
    mismatches: Option<usize>,
    /// 3'-terminal bases that must pair exactly.
    clamp: Option<usize>,
}

/// Binding sites of `primers` on `m`: under explicit `window`/`mismatches`/`clamp` (missing
/// ones from [`BindingRules::default`]) when any is given, else under the session's rules.
pub(crate) fn find_sites(
    s: &Session,
    m: &snappiesnap_doc::Molecule,
    primers: &[&[u8]],
    explicit: [Option<usize>; 3],
    conditions: &TmConditions,
) -> Vec<BindingSite> {
    if explicit.iter().all(Option::is_none) {
        return sites_with_prefs(m, primers, s.primer_binding(), conditions);
    }
    let d = BindingRules::default();
    let [window, mismatches, clamp] = explicit;
    let rules = BindingRules {
        window: window.unwrap_or(d.window).min(10_000),
        mismatches: mismatches.unwrap_or(d.mismatches).min(10_000),
        clamp: clamp.unwrap_or(d.clamp).min(10_000),
        isolated: false,
    };
    binding_sites(m, primers, rules)
}

fn primer_sites(s: &Session, p: SitesParams) -> Result<Value, CmdError> {
    let m = s.molecule()?;
    let conditions = p.conditions.checked()?;
    let seqs: Vec<&[u8]> = m.primers().iter().map(|p| p.seq.as_bytes()).collect();
    let sites = find_sites(s, m, &seqs, [p.window, p.mismatches, p.clamp], &conditions);
    let primers: Vec<Value> = m
        .primers()
        .iter()
        .enumerate()
        .map(|(i, primer)| {
            let mine: Vec<Value> = sites
                .iter()
                .filter(|b| b.primer == i)
                .map(|b| {
                    json!({
                        "strand": b.strand,
                        "range": b.range,
                        "annealed": b.annealed,
                        "mismatches": b.mismatches,
                        "primary": b.is_primary(primer.seq.len()),
                        "five_prime_only": b.five_prime_only,
                        "tm": round1(b.tm(primer.seq.as_bytes(), &conditions)),
                    })
                })
                .collect();
            json!({
                "id": primer.id,
                "name": primer.name,
                "length": primer.seq.len(),
                "tm": round1(tm(primer.seq.as_bytes(), &conditions)),
                "warnings": structure::warnings(primer.seq.as_bytes(), &conditions),
                "sites": mine,
            })
        })
        .collect();
    Ok(json!({ "primers": primers }))
}

/// Reaction conditions as command params.
#[derive(Deserialize, JsonSchema)]
#[serde(default, deny_unknown_fields)]
pub(crate) struct Conditions {
    /// Oligo concentration, nM (default 100).
    oligo_nm: f64,
    /// Monovalent cations, mM (default 100).
    na_mm: f64,
    /// Mg2+, mM (default 0).
    mg_mm: f64,
    /// dNTPs, mM (default 0).
    dntp_mm: f64,
}

impl Default for Conditions {
    fn default() -> Self {
        let c = TmConditions::default();
        Conditions {
            oligo_nm: c.oligo_nm,
            na_mm: c.na_mm,
            mg_mm: c.mg_mm,
            dntp_mm: c.dntp_mm,
        }
    }
}

impl Conditions {
    pub(crate) fn checked(&self) -> Result<TmConditions, CmdError> {
        let ok = |v: f64, max: f64| v.is_finite() && (0.0..=max).contains(&v);
        if !(ok(self.oligo_nm, 1e9) && self.oligo_nm > 0.0)
            || !ok(self.na_mm, 10_000.0)
            || !ok(self.mg_mm, 10_000.0)
            || !ok(self.dntp_mm, 10_000.0)
            || self.na_mm + self.mg_mm <= 0.0
        {
            return Err(CmdError::invalid_params(
                "conditions must be finite, non-negative, with some salt and oligo",
            ));
        }
        Ok(TmConditions {
            oligo_nm: self.oligo_nm,
            na_mm: self.na_mm,
            mg_mm: self.mg_mm,
            dntp_mm: self.dntp_mm,
        })
    }
}

fn round1(v: Option<f64>) -> Option<f64> {
    v.map(|t| (t * 10.0).round() / 10.0)
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct TmParams {
    /// Oligo sequence, 5'->3' (A, C, G, T; whitespace is ignored).
    residues: String,
    #[serde(default)]
    conditions: Conditions,
}

fn tm_command(_: &Session, p: TmParams) -> Result<Value, CmdError> {
    let conditions = p.conditions.checked()?;
    let bases = residue_bytes(&p.residues);
    let t = tm(&bases, &conditions).ok_or_else(|| {
        CmdError::invalid_params("Tm needs 2 to 1000 unambiguous bases (A, C, G, T)")
    })?;
    Ok(json!({
        "tm": round1(Some(t)),
        "length": bases.len(),
        "gc_percent": gc_fraction(&bases).map(|g| (g * 1000.0).round() / 10.0),
    }))
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct DesignParams {
    /// The region to amplify.
    range: Range,
    /// Target Tm, °C (default 60).
    target_tm: Option<f64>,
    /// Primer length limits (defaults 18 and 30).
    min_len: Option<usize>,
    max_len: Option<usize>,
    /// How far outside the region primers may start (default 0).
    search: Option<usize>,
    /// Pairs to return (default 5).
    count: Option<usize>,
    #[serde(default)]
    conditions: Conditions,
}

fn design_primers(s: &Session, p: DesignParams) -> Result<Value, CmdError> {
    let d = DesignOptions::default();
    let opts = DesignOptions {
        target_tm: p.target_tm.unwrap_or(d.target_tm),
        min_len: p.min_len.unwrap_or(d.min_len),
        max_len: p.max_len.unwrap_or(d.max_len),
        search: p.search.unwrap_or(d.search),
        count: p.count.unwrap_or(d.count),
        conditions: p.conditions.checked()?,
    };
    let m = s.molecule()?;
    let pairs = design(m, p.range, &opts).map_err(|e| {
        CmdError::new(crate::ErrorCode::InvalidInput, e.to_string())
            .with_hint("select a longer region, widen the length limits or allow a search margin")
    })?;
    let round = |v: f64| (v * 10.0).round() / 10.0;
    let primer = |d: &snappiesnap_bio::design::Designed| {
        json!({
            "residues": d.seq,
            "range": d.range,
            "length": d.seq.len(),
            "tm": round(d.tm),
            "gc_percent": round(d.gc_percent),
            "warnings": d.warnings,
        })
    };
    let pairs: Vec<Value> = pairs
        .iter()
        .map(|p| {
            json!({
                "forward": primer(&p.forward),
                "reverse": primer(&p.reverse),
                "product": p.product,
                "penalty": round(p.penalty),
                "warnings": p.warnings,
            })
        })
        .collect();
    Ok(json!({ "pairs": pairs }))
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct ScreenParams {
    /// The stretch that changed, on the open construct.
    range: Range,
    /// The construct before the edit, as an open document's id: a clone that didn't take gives
    /// its band.
    unedited: Option<u64>,
    /// Templates that must give no band at all — the donor, the empty vector — as open
    /// document ids.
    #[serde(default)]
    must_not_amplify: Vec<u64>,
    /// Bases either side of the change that no primer may touch (default 40).
    flank: Option<usize>,
    /// How far beyond that a primer may be placed (default 300).
    search: Option<usize>,
    /// Band size limits (defaults 200 and 1500).
    min_product: Option<usize>,
    max_product: Option<usize>,
    /// Pairs per junction (default 5).
    count: Option<usize>,
    /// The fraction by which two bands must differ to be told apart (default 0.1).
    resolve: Option<f64>,
    /// Target Tm, °C (default 60).
    target_tm: Option<f64>,
    /// Primer length limits (defaults 18 and 30).
    min_len: Option<usize>,
    max_len: Option<usize>,
    #[serde(default)]
    conditions: Conditions,
}

/// The molecule of an open document, by tab id.
fn template(s: &Session, id: u64) -> Result<snappiesnap_doc::Molecule, CmdError> {
    let doc = s.document_by_id(id).ok_or_else(|| {
        CmdError::new(ErrorCode::NotFound, format!("no open document {id}"))
            .with_hint("`documents` lists the open documents and their ids")
    })?;
    Ok(doc.molecule.clone())
}

fn screening_primers(s: &Session, p: ScreenParams) -> Result<Value, CmdError> {
    let d = screen::Options::default();
    let design = DesignOptions {
        target_tm: p.target_tm.unwrap_or(d.design.target_tm),
        min_len: p.min_len.unwrap_or(d.design.min_len),
        max_len: p.max_len.unwrap_or(d.design.max_len),
        conditions: p.conditions.checked()?,
        ..d.design
    };
    let o = screen::Options {
        flank: p.flank.unwrap_or(d.flank),
        search: p.search.unwrap_or(d.search),
        min_product: p.min_product.unwrap_or(d.min_product),
        max_product: p.max_product.unwrap_or(d.max_product),
        count: p.count.unwrap_or(d.count),
        resolve: p.resolve.unwrap_or(d.resolve),
        design,
    };
    // Every template is fetched before the screen runs, so a bad id is an error and not a
    // half-done answer.
    let mut held = Vec::new();
    if let Some(id) = p.unedited {
        held.push((template(s, id)?, Role::Unedited));
    }
    for id in &p.must_not_amplify {
        held.push((template(s, *id)?, Role::MustNotAmplify));
    }
    let counters: Vec<Counter> = held
        .iter()
        .map(|(m, role)| Counter {
            name: m.name().to_string(),
            molecule: m,
            role: *role,
        })
        .collect();
    let m = s.molecule()?;
    let report = screen::screen(m, p.range, &counters, &o).map_err(|e| {
        CmdError::new(ErrorCode::InvalidInput, e.to_string())
            .with_hint("widen the band limits or the search, or narrow the stretch that changed")
    })?;
    // Primers are written the way every primer command writes them, so one reader handles all.
    let junctions: Vec<Value> = report
        .junctions
        .iter()
        .map(|j| {
            let pairs: Vec<Value> = j
                .pairs
                .iter()
                .map(|p| {
                    json!({
                        "forward": designed(&p.forward),
                        "reverse": designed(&p.reverse),
                        "product": p.product,
                        "bands_here": p.bands_here,
                        "margin": [p.margin.0, p.margin.1],
                        "bands": p.bands,
                        "distinguishes": p.distinguishes,
                        "penalty": round1(Some(p.penalty)),
                        "warnings": p.warnings,
                    })
                })
                .collect();
            json!({
                "name": j.name,
                "spans": j.spans,
                "pairs": pairs,
                "problem": j.problem,
            })
        })
        .collect();
    Ok(json!({
        "region": report.region,
        "junctions": junctions,
        "notes": report.notes,
    }))
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct ScreeningDigestParams {
    /// The forward primer of the screening pair, 5'->3' (whitespace is ignored).
    forward: String,
    /// The reverse primer, 5'->3' as it is ordered.
    reverse: String,
    /// The construct before the edit, as an open document's id.
    unedited: Option<u64>,
    /// Templates that must give no band — the donor, the empty vector — as open document ids.
    /// One with no band is left out of the lanes, with the reason: no band already tells it
    /// apart.
    #[serde(default)]
    must_not_amplify: Vec<u64>,
    /// Agarose, % (default 2, as a band of a few hundred bases is usually run).
    agarose: Option<f64>,
    /// 1 (default): single enzymes only; 2: also double digests.
    max_enzymes: Option<usize>,
    /// Most fragments per lane (default 6).
    max_bands: Option<usize>,
    /// Most suggestions (default 10, at most 20).
    limit: Option<usize>,
    /// Longest band the PCR may make (default 1500).
    max_product: Option<usize>,
    /// Only these enzymes (names); default: the enzymes of `set`, or every commercially
    /// available enzyme when no set is given.
    enzymes: Option<Vec<String>>,
    /// Search only an enzyme set of the user's own (see `enzyme_sets_list`).
    set: Option<String>,
    /// With a `set`, also search outside it, marking those suggestions `in_stock: false`.
    #[serde(default)]
    include_out_of_stock: bool,
}

fn screening_digest(s: &Session, p: ScreeningDigestParams) -> Result<Value, CmdError> {
    let d = screen::RflpOptions::default();
    let agarose = p.agarose.unwrap_or(d.agarose);
    if !agarose.is_finite() || !(0.1..=5.0).contains(&agarose) {
        return Err(CmdError::invalid_params("agarose must be 0.1-5 %"));
    }
    let o = screen::RflpOptions {
        agarose,
        max_enzymes: p.max_enzymes.unwrap_or(d.max_enzymes),
        max_bands: p.max_bands.unwrap_or(d.max_bands),
        limit: p.limit.unwrap_or(d.limit),
        max_product: p.max_product.unwrap_or(d.max_product),
    };
    // Through Seq so a letter that isn't DNA is an error with the same message as everywhere
    // else, rather than a primer that silently binds nothing.
    let forward = Seq::new(Alphabet::Dna, residue_bytes(&p.forward))?;
    let reverse = Seq::new(Alphabet::Dna, residue_bytes(&p.reverse))?;
    let (forward, reverse) = (forward.as_bytes().to_vec(), reverse.as_bytes().to_vec());
    // Every template is fetched before the search runs, so a bad id is an error and not a
    // half-done answer.
    let mut held = Vec::new();
    if let Some(id) = p.unedited {
        held.push((template(s, id)?, Role::Unedited));
    }
    for id in &p.must_not_amplify {
        held.push((template(s, *id)?, Role::MustNotAmplify));
    }
    let counters: Vec<Counter> = held
        .iter()
        .map(|(m, role)| Counter {
            name: m.name().to_string(),
            molecule: m,
            role: *role,
        })
        .collect();
    let Pool {
        pool,
        in_stock,
        missing,
    } = enzyme_pool(
        s,
        p.enzymes.as_deref(),
        p.set.as_deref(),
        p.include_out_of_stock,
    )?;
    let m = s.molecule()?;
    let report = screen::rflp(m, &counters, [&forward, &reverse], &pool, &o).map_err(|e| {
        CmdError::new(ErrorCode::InvalidInput, e.to_string()).with_hint(
            "the pair has to give exactly one band on the open construct: check it with \
                 the pcr command first",
        )
    })?;
    // A suggestion the lab can run comes before a better-scoring one it can't; `rflp` already
    // ordered them, and the sort is stable.
    let runnable = |d: &screen::Digest| {
        d.enzymes
            .iter()
            .all(|n| in_stock.iter().any(|x| x.eq_ignore_ascii_case(n)))
    };
    let mut digests = report.digests;
    if p.set.is_some() && p.include_out_of_stock {
        digests.sort_by_key(|d| !runnable(d));
    }
    let round = |x: f64| (x * 1000.0).round() / 1000.0;
    let suggestions: Vec<Value> = digests
        .iter()
        .map(|d| {
            let mut v = json!({
                "enzymes": d.enzymes,
                "alternatives": d.alternatives,
                "lanes": d.lanes,
                "site_changed": d.site_changed,
                "separation": d.separation.map(round),
                "score": round(d.score),
                "notes": d.notes,
            });
            if let (Some(o), true) = (v.as_object_mut(), p.set.is_some()) {
                o.insert("in_stock".into(), json!(runnable(d)));
            }
            v
        })
        .collect();
    let mut out = json!({
        "amplicons": report.amplicons,
        "enzymes_searched": pool.len(),
        "agarose": agarose,
        "suggestions": suggestions,
        "notes": report.notes,
    });
    if let (Some(o), Some(name)) = (out.as_object_mut(), &p.set) {
        o.insert("set".into(), json!(name));
        o.insert("in_stock_searched".into(), json!(in_stock.len()));
        if !missing.is_empty() {
            o.insert("missing_from_database".into(), json!(missing));
        }
    }
    Ok(out)
}

/// A designed primer as every primer command writes one.
fn designed(d: &snappiesnap_bio::design::Designed) -> Value {
    json!({
        "residues": d.seq,
        "range": d.range,
        "length": d.seq.len(),
        "tm": round1(Some(d.tm)),
        "gc_percent": round1(Some(d.gc_percent)),
        "warnings": d.warnings,
    })
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct ChecksParams {
    /// The oligo, 5'->3' (A, C, G, T; whitespace is ignored).
    residues: String,
    /// Another oligo used in the same reaction, for the cross-dimer.
    #[serde(default)]
    partner: Option<String>,
    #[serde(default)]
    conditions: Conditions,
}

fn dimer_json(d: Option<structure::Dimer>) -> Value {
    d.map_or(Value::Null, |d| {
        json!({
            "dg": round1(Some(d.dg)),
            "pairs": d.pairs,
            "start": d.a_start,
            "partner_start": d.b_start,
            "three_prime": d.a_three_prime || d.b_three_prime,
        })
    })
}

fn primer_checks(_: &Session, p: ChecksParams) -> Result<Value, CmdError> {
    let conditions = p.conditions.checked()?;
    let seq = residue_bytes(&p.residues);
    let plain =
        |s: &[u8]| !s.is_empty() && s.len() <= 200 && s.iter().all(|b| b"ACGTacgt".contains(b));
    if !plain(&seq) {
        return Err(CmdError::invalid_params(
            "the oligo must be 1 to 200 bases of A, C, G, T",
        ));
    }
    let hairpin = structure::hairpin(&seq, &conditions).map_or(Value::Null, |h| {
        json!({
            "dg": round1(Some(h.dg)),
            "stem": h.stem,
            "loop": h.loop_len,
            "start": h.start,
            "end": h.end,
            "three_prime": h.three_prime,
        })
    });
    let (any, three) = structure::dimers(&seq, &seq, &conditions).unwrap_or((None, None));
    let mut warnings = structure::warnings(&seq, &conditions);
    let mut out = json!({
        "hairpin": hairpin,
        "self_dimer": dimer_json(any),
        "self_dimer_3prime": dimer_json(three),
    });
    if let Some(partner) = p.partner {
        let other = residue_bytes(&partner);
        if !plain(&other) {
            return Err(CmdError::invalid_params(
                "the partner must be 1 to 200 bases of A, C, G, T",
            ));
        }
        let (any, three) = structure::dimers(&seq, &other, &conditions).unwrap_or((None, None));
        warnings.extend(structure::pair_warnings(&seq, &other, &conditions));
        if let Some(obj) = out.as_object_mut() {
            obj.insert("cross_dimer".into(), dimer_json(any));
            obj.insert("cross_dimer_3prime".into(), dimer_json(three));
        }
    }
    if let Some(obj) = out.as_object_mut() {
        obj.insert("warnings".into(), json!(warnings));
    }
    Ok(out)
}
