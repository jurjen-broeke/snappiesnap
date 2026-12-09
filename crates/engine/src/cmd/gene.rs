//! Fetching a gene by name: its genomic sequence with the exons, introns and splice variants
//! that are annotated on it.
//!
//! A gene is asked for the way a scientist names it — `STXBP1`, human — and arrives as the
//! annotated stretch of the chromosome it sits on, flanks included, with every transcript the
//! annotation knows about. The work is NCBI's E-utilities, in three steps, each a plain public
//! request carrying nothing but the query and the generic `SnappieSnap-dev` user agent:
//!
//! 1. **esearch** in the Gene database turns a symbol and an organism into gene ids.
//! 2. **esummary** gives each one its description and where it is: the accession of the
//!    sequence that holds it, the span, which strand, and how many exons.
//! 3. **efetch** reads that span of that accession as GenBank, annotations and all, through
//!    [`snappiesnap_io`] like any other file.
//!
//! Nothing is downloaded until a command asks for it, and nothing is kept but the document the
//! user now has open. The records are NCBI's, cited by accession in the document's notes, so
//! what came from where is never in doubt.
//!
//! # Exons, introns and splice variants
//!
//! A RefSeq genomic record annotates each transcript as an `mRNA` feature whose segments are
//! its exons, and its protein as a `CDS` the same way; a gene with several transcripts has one
//! such feature per variant. That is the splice variants, and the exons, already in the file.
//!
//! What is *not* in the file is the introns: they are the gaps, and a GenBank record does not
//! spell them out. SnappieSnap derives them, which is the one piece of annotation here that is
//! ours rather than NCBI's, so it is marked as such on every feature (`/note`) and can be
//! turned off. By default they come from the transcript with the most exons, because one set of
//! introns is readable and ten overlapping sets are not; `introns: "all"` derives them for
//! every transcript, named after it.

use schemars::JsonSchema;
use serde::Deserialize;
use serde_json::{Value, json};
use snappiesnap_doc::{Segment, Strand};

use crate::ncbi::{
    DEFAULT_FLANK, DEFAULT_ORGANISM, Gene, Introns, MAX_CANDIDATES, MAX_FLANK, MAX_INTRONS,
    fetch_url, introns_of, is_uid, parse_search, parse_summary, search_url, summary_url, term,
    transcripts,
};
use crate::{CmdError, CommandSpec, Document, ErrorCode, Level, Session};

pub(super) fn specs() -> Vec<CommandSpec> {
    vec![
        CommandSpec::query(
            "gene_search",
            "Find Gene at NCBI…",
            "Find a gene by name at NCBI, without downloading any sequence: `gene` is a symbol \
             (STXBP1), a name, or an NCBI Gene id, and `organism` a scientific or common name \
             (default \"Homo sapiens\"). Each candidate comes back with its official symbol, \
             description, organism, map location, the accession and span of the sequence that \
             holds it, which strand it reads on, how many exons the annotation gives it, and how \
             many bases `gene_open` would fetch for it. Nothing leaves this machine but the \
             query itself, over a public NCBI address.",
            search,
        )
        .needs_document(false)
        .menu("File/Find Gene at NCBI…")
        .example(json!({"gene": "STXBP1"}))
        .example(json!({"gene": "STXBP1", "organism": "Homo sapiens"})),
        CommandSpec::session(
            "gene_open",
            "Open Gene from NCBI…",
            "Fetch a gene's annotated genomic sequence from NCBI and open it as a new document: \
             the exons and splice variants as the record annotates them (one `mRNA` feature per \
             transcript, its segments the exons, with the matching `CDS`), the gene and its \
             flanks, and the introns derived from the gaps between each transcript's exons. \
             `gene` is a symbol, a name or an NCBI Gene id, `organism` defaults to \"Homo \
             sapiens\", and `flank` is how many bases to take either side (default 2000), so a \
             promoter and the untranslated ends come too. `introns`: \"longest\" (the default: \
             one readable set, from the transcript with the most exons), \"all\" (every \
             transcript's, named after it) or \"none\". A derived intron says on itself that \
             SnappieSnap worked it out rather than NCBI annotating it. When the name matches \
             more than one gene the candidates are listed instead of one being guessed at: \
             `gene_search` shows them, and an NCBI Gene id picks one exactly.",
            open,
        )
        .needs_document(false)
        .menu("File/Open Gene from NCBI…")
        .example(json!({"gene": "STXBP1"}))
        .example(json!({"gene": "STXBP1", "flank": 2000, "introns": "longest"})),
    ]
}

/// Download `url` and read it as JSON, saying which step failed rather than only that one did.
/// Shortest gap between two requests to NCBI.
///
/// E-utilities asks unregistered clients for no more than three requests a second, and answers a
/// fourth with 429 rather than data. One gene takes two or three requests, and a user clicking
/// through a list of candidates takes more, so the gap is kept here rather than hoped for: a
/// request waits out the remainder of it instead of being refused.
#[cfg(not(target_arch = "wasm32"))]
const PACE: std::time::Duration = std::time::Duration::from_millis(400);
/// How long to wait before the one retry a refused request gets.
#[cfg(not(target_arch = "wasm32"))]
const RETRY_AFTER: std::time::Duration = std::time::Duration::from_millis(1_200);

/// When the last request went out, so the next one can wait its turn. One gate for the whole
/// process, because NCBI counts requests per client, not per session.
#[cfg(not(target_arch = "wasm32"))]
static LAST_REQUEST: std::sync::Mutex<Option<std::time::Instant>> = std::sync::Mutex::new(None);

/// Wait until it is this request's turn, going by when the last one actually went out.
#[cfg(not(target_arch = "wasm32"))]
fn wait_turn() {
    // A poisoned lock here means another thread panicked mid-request; the timestamp inside is
    // still good enough to pace by, and failing the request over it would be worse.
    let last = *LAST_REQUEST
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    if let Some(when) = last {
        let since = when.elapsed();
        if since < PACE {
            std::thread::sleep(PACE.saturating_sub(since));
        }
    }
}

/// Note that a request has gone out, so the next one waits for it.
#[cfg(not(target_arch = "wasm32"))]
fn mark_sent() {
    *LAST_REQUEST
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner) = Some(std::time::Instant::now());
}

/// The web build has no fetch at all, so there is nothing to pace.
#[cfg(target_arch = "wasm32")]
fn wait_turn() {}
#[cfg(target_arch = "wasm32")]
fn mark_sent() {}

/// Whether a failed request actually left this machine.
///
/// A platform that cannot download (the web build) or has no answer for this address (tests)
/// fails before anything is sent. Such a failure is NCBI's limit in no sense: waiting for it
/// would pace a request that never happened, and retrying it would fail the same way.
fn reached_the_network(e: &std::io::Error) -> bool {
    !matches!(
        e.kind(),
        std::io::ErrorKind::Unsupported | std::io::ErrorKind::NotFound
    )
}

/// Whether a failed request is worth one more try: NCBI's rate limit answering a burst, or a
/// connection that gave up. A wrong address or a missing network fails the same way twice, and
/// waiting a second and a half to learn that again is a second and a half of the user's time.
#[cfg(not(target_arch = "wasm32"))]
fn worth_retrying(e: &std::io::Error) -> bool {
    if !reached_the_network(e) {
        return false;
    }
    let said = e.to_string().to_ascii_lowercase();
    said.contains("429")
        || said.contains("too many requests")
        || said.contains("timed out")
        || said.contains("timeout")
        || said.contains("operation too slow")
        || said.contains("503")
}

/// Download `url`, waiting its turn first and trying once more if it is refused.
///
/// A refused request is usually NCBI's rate limit answering a burst, which a second attempt a
/// moment later gets through; anything else is reported as it is.
fn fetch_politely(s: &Session, url: &str, step: &str) -> Result<Vec<u8>, CmdError> {
    wait_turn();
    let first = match s.platform().fetch(url) {
        Ok(bytes) => {
            mark_sent();
            return Ok(bytes);
        }
        Err(e) => e,
    };
    if reached_the_network(&first) {
        mark_sent();
    }
    #[cfg(not(target_arch = "wasm32"))]
    if worth_retrying(&first) {
        std::thread::sleep(RETRY_AFTER);
        wait_turn();
        let second = s.platform().fetch(url);
        mark_sent();
        if let Ok(bytes) = second {
            return Ok(bytes);
        }
    }
    Err(CmdError::new(
        ErrorCode::Io,
        format!("the {step} request to NCBI failed: {first}"),
    )
    .with_hint(
        "this needs a network connection, and nothing is cached for it. NCBI allows about three \
         requests a second from one client: if this says 429, wait a moment and ask again",
    ))
}

fn get_json(s: &Session, url: &str, step: &str) -> Result<Value, CmdError> {
    let bytes = fetch_politely(s, url, step)?;
    serde_json::from_slice(&bytes).map_err(|e| {
        CmdError::new(
            ErrorCode::Io,
            format!("NCBI's answer to the {step} request isn't JSON: {e}"),
        )
    })
}

/// Which genes a name stands for, best match first.
fn find(s: &Session, gene: &str, organism: &str) -> Result<Vec<Gene>, CmdError> {
    let gene = gene.trim();
    if gene.is_empty() {
        return Err(CmdError::invalid_params("name a gene to look for")
            .with_hint("a symbol such as STXBP1, a name, or an NCBI Gene id"));
    }
    let ids = if is_uid(gene) {
        vec![gene.to_string()]
    } else {
        let answer = get_json(
            s,
            &search_url(&term(gene, organism), MAX_CANDIDATES),
            "search",
        )?;
        parse_search(&answer)
    };
    if ids.is_empty() {
        return Ok(Vec::new());
    }
    let answer = get_json(s, &summary_url(&ids), "summary")?;
    Ok(parse_summary(&answer))
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct SearchParams {
    /// A gene symbol (STXBP1), a name, or an NCBI Gene id.
    gene: String,
    /// The organism, scientific or common name. Default "Homo sapiens".
    #[serde(default)]
    organism: Option<String>,
    /// Bases either side of the gene, for the sizes reported (default 2000).
    #[serde(default)]
    flank: Option<usize>,
}

fn search(s: &Session, p: SearchParams) -> Result<Value, CmdError> {
    let organism = p
        .organism
        .as_deref()
        .map(str::trim)
        .filter(|o| !o.is_empty())
        .unwrap_or(DEFAULT_ORGANISM)
        .to_string();
    let flank = p.flank.unwrap_or(DEFAULT_FLANK).min(MAX_FLANK);
    let genes = find(s, &p.gene, &organism)?;
    let mut notes = vec![
        "from NCBI Gene and its current annotation of each organism's genome; nothing was \
         downloaded but these summaries"
            .to_string(),
    ];
    if genes.is_empty() {
        notes.push(format!(
            "nothing matched {:?} in {organism}: check the spelling, name another organism, or \
             give an NCBI Gene id",
            p.gene.trim()
        ));
    }
    Ok(json!({
        "gene": p.gene.trim(),
        "organism": organism,
        "flank": flank,
        "found": genes.len(),
        "candidates": genes.iter().map(|g| g.to_json(flank)).collect::<Vec<_>>(),
        "notes": notes,
    }))
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct OpenParams {
    /// A gene symbol (STXBP1), a name, or an NCBI Gene id.
    gene: String,
    /// The organism, scientific or common name. Default "Homo sapiens".
    #[serde(default)]
    organism: Option<String>,
    /// Bases either side of the gene (default 2000).
    #[serde(default)]
    flank: Option<usize>,
    /// Which transcripts get derived introns: "longest" (default), "all" or "none".
    #[serde(default)]
    introns: Option<Introns>,
    /// Open it even if a document of that name is already open.
    #[serde(default)]
    again: bool,
}

fn open(s: &mut Session, p: OpenParams) -> Result<Value, CmdError> {
    let organism = p
        .organism
        .as_deref()
        .map(str::trim)
        .filter(|o| !o.is_empty())
        .unwrap_or(DEFAULT_ORGANISM)
        .to_string();
    let flank = p.flank.unwrap_or(DEFAULT_FLANK).min(MAX_FLANK);
    let introns = p.introns.unwrap_or_default();
    let genes = find(s, &p.gene, &organism)?;
    let gene = match genes.len() {
        0 => {
            return Err(CmdError::new(
                ErrorCode::NotFound,
                format!("nothing matched {:?} in {organism}", p.gene.trim()),
            )
            .with_hint(
                "check the spelling, name another organism, or give an NCBI Gene id; gene_search \
                 lists what a name matches",
            ));
        }
        1 => genes.into_iter().next().ok_or_else(|| {
            CmdError::new(
                ErrorCode::Internal,
                "the only candidate went missing".to_string(),
            )
        })?,
        _ => {
            // More than one gene answers to this name. Guessing would open the wrong gene
            // silently, so the candidates are named and the caller chooses.
            let list = genes
                .iter()
                .take(5)
                .map(|g| {
                    format!(
                        "{} ({}, {}, gene id {})",
                        g.symbol, g.organism, g.map_location, g.uid
                    )
                })
                .collect::<Vec<_>>()
                .join("; ");
            return Err(CmdError::new(
                ErrorCode::InvalidInput,
                format!(
                    "{:?} matches {} genes in {organism}: {list}",
                    p.gene.trim(),
                    genes.len()
                ),
            )
            .with_hint("give the NCBI Gene id of the one you want, or name the organism"));
        }
    };
    if !p.again
        && let Some(doc) = s
            .documents()
            .iter()
            .find(|d| d.name.eq_ignore_ascii_case(&gene.symbol))
    {
        let id = doc.id;
        return Ok(json!({
            "name": gene.symbol,
            "already_open": true,
            "document": id,
            "hint": "pass again: true to fetch it a second time",
        }));
    }
    let (start, stop) = gene
        .region(flank)
        .map_err(|e| CmdError::invalid_params(e).with_hint("ask for fewer flanking bases"))?;
    let url = fetch_url(&gene.accession, start, stop, gene.reverse);
    let bytes = fetch_politely(s, &url, &format!("sequence ({})", gene.accession))?;
    // The answer is a GenBank record, read by the same importer as a file on disk: the gene's
    // annotations come from NCBI, not from anything invented here.
    // Read by the ordinary importer, with the accession as the name hint so the format is
    // detected exactly as it is for a file on disk.
    let imported = snappiesnap_io::import(&format!("{}.gb", gene.symbol), &bytes).map_err(|e| {
        CmdError::new(
            ErrorCode::Io,
            format!(
                "NCBI's record for {} could not be read: {e}",
                gene.accession
            ),
        )
        .with_hint(
            "the answer may be an error message rather than a record; try again, or fetch a \
             smaller region",
        )
    })?;
    for w in &imported.warnings {
        s.log(Level::Warn, "gene", format!("{}: {w}", gene.accession));
    }
    let mut molecule = imported.molecule;
    // The record is named after the chromosome slice; the document is named after the gene the
    // user asked for. A name the document won't take is left as the importer made it.
    if let Err(e) = molecule.rename(&gene.symbol) {
        s.log(
            Level::Warn,
            "gene",
            format!("keeping the record's own name: {e}"),
        );
    }
    let len = molecule.len();
    let variants = transcripts(&molecule);
    let exons: usize = variants.iter().map(|(_, _, s)| s.len()).sum();
    let mut added = 0usize;
    let wanted: Vec<&(String, Strand, Vec<Segment>)> = match introns {
        Introns::None => Vec::new(),
        Introns::Longest => variants.first().into_iter().collect(),
        Introns::All => variants.iter().collect(),
    };
    for (name, strand, segments) in wanted {
        for feature in introns_of(name, *strand, segments, len) {
            if added >= MAX_INTRONS {
                break;
            }
            // A derived feature that the molecule won't take is dropped with a line in the log,
            // never a failed import: the sequence and NCBI's own annotations are the point.
            match molecule.add_feature(feature) {
                Ok(_) => added += 1,
                Err(e) => s.log(
                    Level::Warn,
                    "gene",
                    format!("an intron of {name} could not be added: {e}"),
                ),
            }
        }
    }
    let note = format!(
        "{} ({}): {} {}..{} ({} strand), fetched from NCBI with {flank} bases either side. \
         Exons, transcripts and proteins are the record's own annotation; introns were derived \
         by SnappieSnap from the gaps between each transcript's exons.",
        gene.symbol,
        gene.description,
        gene.accession,
        start,
        stop,
        if gene.reverse { "reverse" } else { "forward" },
    );
    let result = json!({
        "name": gene.symbol,
        "uid": gene.uid,
        "description": gene.description,
        "organism": gene.organism,
        "map_location": gene.map_location,
        "accession": gene.accession,
        "region": {"start": start, "stop": stop, "strand": if gene.reverse { "reverse" } else { "forward" }},
        "flank": flank,
        "length": len,
        "features": molecule.features().len(),
        "transcripts": variants.len(),
        "exons": exons,
        "introns": added,
        "warnings": imported.warnings,
        "notes": [note.clone(), "the sequence and its exons, transcripts and proteins are NCBI's record, cited by accession here; the introns are derived and say so on themselves".to_string()],
    });
    s.open_document(Document {
        molecule,
        // It came from the network, not from a file: there is nowhere to save it back to, and
        // it counts as unsaved work so closing asks.
        path: None,
        dirty: true,
        selection: None,
        source: None,
    });
    // Where this came from belongs with the document, so it is saved into whatever format the
    // user writes it to and is there to read months later.
    if let Some(doc) = s.document_mut() {
        let mut notes = doc.molecule.notes().clone();
        if notes.description.trim().is_empty() {
            notes.description = note.clone();
        } else {
            notes.description = format!("{}\n\n{note}", notes.description);
        }
        if let Err(e) = doc.molecule.set_notes(notes) {
            s.log(Level::Warn, "gene", format!("the note was not kept: {e}"));
        }
    }
    Ok(result)
}

#[cfg(all(test, not(target_arch = "wasm32")))]
mod tests {
    use std::io::{Error, ErrorKind};

    use super::*;

    /// Pacing and retrying are for requests that actually went to NCBI. A platform that cannot
    /// download at all, or has no answer for an address (the web build, tests), fails before
    /// anything is sent, and neither waiting nor trying again would mean anything.
    #[test]
    fn only_a_request_that_went_out_is_paced_or_retried() {
        let never_sent = [
            Error::new(ErrorKind::Unsupported, "this platform can't download files"),
            Error::new(ErrorKind::NotFound, "https://example.test/x: not found"),
        ];
        for e in &never_sent {
            assert!(!reached_the_network(e), "{e}");
            assert!(!worth_retrying(e), "{e}");
        }
        // What NCBI's rate limit looks like through curl, and a connection that gave up.
        for said in [
            "download failed: curl: (22) The requested URL returned error: 429",
            "download failed: curl: (28) Operation timed out after 300000 milliseconds",
            "download failed: curl: (22) The requested URL returned error: 503",
        ] {
            let e = Error::other(said);
            assert!(reached_the_network(&e), "{said}");
            assert!(worth_retrying(&e), "{said}");
        }
        // A real answer that simply isn't what we asked for is not retried: it would be
        // refused again, and the user would wait for nothing.
        let e = Error::other("download failed: curl: (22) The requested URL returned error: 400");
        assert!(reached_the_network(&e));
        assert!(!worth_retrying(&e));
    }
}
