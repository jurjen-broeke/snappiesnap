//! The CFD off-target weights, which the user installs themselves.
//!
//! CFD (Doench J. G. et al. (2016) Nat. Biotechnol. 34:184-191) is a measured table, not an
//! equation: one weight for every substitution at every spacer position, plus one per PAM
//! dinucleotide. The copy that circulates with other tools is an unlicensed binary, and the
//! Broad's own scoring page offers it under terms that do not allow commercial use, so
//! **SnappieSnap ships no CFD weights**. [`snappiesnap_bio::crispr::cfd`] holds the algorithm;
//! these commands let a user install the table from the paper's supplementary material on their
//! own machine, where it stays. `crispr_offtargets` then reports a CFD score per hit, naming the
//! matrix it used. See `plan/adr/0009-crispr-scoring-sources.md`.
//!
//! The table is kept verbatim, exactly as the user supplied it, beside a small record of where
//! it came from and when: nothing is re-encoded, so what is scored with is what they installed.

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use snappiesnap_bio::crispr::cfd::{CFD_LEN, CfdMatrix};

use crate::{CmdError, CommandSpec, ErrorCode, NoParams, Session};

/// The folder inside the data folder that holds the user's weights.
const CFD_DIR: &str = "cfd";
/// The table as the user gave it, byte for byte.
const MATRIX_FILE: &str = "cfd/matrix.txt";
/// Where it came from and when.
const RECORD_FILE: &str = "cfd/matrix.json";
/// Longest table accepted, in bytes: a complete one is a few kilobytes.
const MAX_BYTES: usize = 4 << 20;

/// What the user said about the matrix they installed, so every score can name its provenance.
#[derive(Serialize, Deserialize, Clone, Default)]
struct Record {
    /// Where the weights came from, in the user's own words.
    source: String,
    /// The date they were installed, if the platform has one.
    #[serde(default)]
    installed_on: String,
    /// The file they were read from, if a file was named.
    #[serde(default)]
    file: String,
}

pub(super) fn specs() -> Vec<CommandSpec> {
    vec![
        CommandSpec::session(
            "crispr_cfd_install",
            "Install CFD Matrix…",
            "Install the CFD off-target weights of Doench et al. 2016 from your own copy, as \
             `path` (a text, CSV or TSV file) or `text` pasted in. SnappieSnap ships no CFD \
             weights: they are a measured dataset whose licence is unsettled, so the table is \
             yours, installed on this machine only, and `crispr_offtargets` names it beside \
             every score it produces. The format is the published key naming, one weight a \
             line, fields separated by commas, tabs, semicolons or spaces: `rU:dG,13,0.33` for \
             a mismatch (guide U facing target G, 13 bases from the spacer's 5' end) and \
             `GG,1.0` for a PAM, keyed on its last two bases. `#` starts a comment and a first \
             line of column headings is passed over; any later line that cannot be read is an \
             error naming it, rather than a table read half way. `source` records where the \
             weights came from, for the note printed beside the scores. The reply says how much \
             of a complete table is there and what is missing.",
            install,
        )
        .needs_document(false)
        .menu("Experiments/Install CFD Matrix…")
        .example(
            json!({"text": "rU:dG,13,0.33\nGG,1.0\n", "source": "Doench 2016 supplementary table"}),
        )
        .example(json!({"path": "cfd_weights.csv"})),
        CommandSpec::query(
            "crispr_cfd_status",
            "CFD Matrix",
            "Whether a CFD matrix is installed on this machine, where it came from, and how \
             much of a complete table it holds (12 substitutions at each of the 20 spacer \
             positions, plus 16 PAM dinucleotides). SnappieSnap ships none, so without one \
             `crispr_offtargets` reports mismatch counts, positions and MIT/Hsu scores and says \
             CFD was not computed.",
            status,
        )
        .needs_document(false)
        .example(json!({})),
        CommandSpec::session(
            "crispr_cfd_remove",
            "Remove CFD Matrix",
            "Delete the CFD weights installed on this machine. Off-target reports go back to \
             saying CFD was not computed.",
            remove,
        )
        .needs_document(false)
        .example(json!({})),
    ]
}

/// The data folder, or an error saying why there isn't one (the web build has none).
fn data_dir(s: &Session) -> Result<String, CmdError> {
    s.platform()
        .data_dir()
        .map(|d| d.trim_end_matches(['/', '\\']).to_string())
        .ok_or_else(|| {
            CmdError::new(
                ErrorCode::Unsupported,
                "this build has no data folder, so a CFD matrix can't be kept".to_string(),
            )
            .with_hint(
                "off-target reports still give mismatch counts, positions and MIT/Hsu scores",
            )
        })
}

/// The installed table and the words to describe it, or `None` when the user has installed
/// none. A table that no longer parses is treated as absent: a report then says CFD was not
/// computed, which is true, rather than failing a search that asked about something else.
pub(crate) fn installed(s: &Session) -> Option<(CfdMatrix, String)> {
    let dir = data_dir(s).ok()?;
    let path = format!("{dir}/{MATRIX_FILE}");
    if !s.platform().exists(&path) {
        return None;
    }
    let bytes = s.platform().read(&path).ok()?;
    if bytes.len() > MAX_BYTES {
        return None;
    }
    let text = String::from_utf8_lossy(&bytes);
    let (matrix, _) = CfdMatrix::parse(&text).ok()?;
    Some((matrix, source_line(s)))
}

/// How a score names the matrix it came from: the user's own words and the date, where there
/// are any.
fn source_line(s: &Session) -> String {
    let record = record(s);
    let source = match record.source.trim() {
        "" => "a matrix you installed".to_string(),
        text => text.to_string(),
    };
    match record.installed_on.trim() {
        "" => source,
        date => format!("{source}, installed {date}"),
    }
}

/// What was recorded about the installed table. A missing or damaged record is empty rather
/// than an error: the weights are what matter.
fn record(s: &Session) -> Record {
    let Ok(dir) = data_dir(s) else {
        return Record::default();
    };
    let path = format!("{dir}/{RECORD_FILE}");
    if !s.platform().exists(&path) {
        return Record::default();
    }
    s.platform()
        .read(&path)
        .ok()
        .and_then(|b| serde_json::from_slice::<Record>(&b).ok())
        .unwrap_or_default()
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
struct InstallParams {
    /// A text, CSV or TSV file of weights to read.
    #[serde(default)]
    path: Option<String>,
    /// The weights themselves, as text, in place of a file.
    #[serde(default)]
    text: Option<String>,
    /// Where these weights came from, for the note printed beside every score.
    #[serde(default)]
    source: Option<String>,
}

fn install(s: &mut Session, p: InstallParams) -> Result<Value, CmdError> {
    let dir = data_dir(s)?;
    let (text, from_file) = match (p.path.as_deref(), p.text.as_deref()) {
        (Some(path), _) if !path.trim().is_empty() => {
            let bytes = s
                .platform()
                .read(path)
                .map_err(|e| CmdError::new(ErrorCode::Io, format!("cannot read {path}: {e}")))?;
            if bytes.len() > MAX_BYTES {
                return Err(CmdError::new(
                    ErrorCode::InvalidInput,
                    format!("{path} is larger than {MAX_BYTES} bytes: this is not a CFD table"),
                ));
            }
            (
                String::from_utf8_lossy(&bytes).to_string(),
                Some(path.to_string()),
            )
        }
        (_, Some(text)) if !text.trim().is_empty() => {
            if text.len() > MAX_BYTES {
                return Err(CmdError::invalid_params(format!(
                    "more than {MAX_BYTES} bytes of weights: this is not a CFD table"
                )));
            }
            (text.to_string(), None)
        }
        _ => {
            return Err(CmdError::invalid_params(
                "give the weights as `path` (a file) or `text`",
            )
            .with_hint(
                "the format is the published key naming, one weight a line: rU:dG,13,0.33 for a \
                 mismatch and GG,1.0 for a PAM",
            ));
        }
    };
    // Parsed before it is kept, so a table that cannot be read is never installed.
    let (matrix, notes) = CfdMatrix::parse(&text).map_err(|e| {
        CmdError::new(ErrorCode::InvalidInput, format!("{e}")).with_hint(
            "one weight a line, in the published naming: rU:dG,13,0.33 for a mismatch, GG,1.0 \
             for a PAM. `#` starts a comment",
        )
    })?;
    let coverage = matrix.coverage(CFD_LEN);
    let folder = format!("{dir}/{CFD_DIR}");
    if !s.platform().exists(&folder) {
        // A data folder with no CFD folder yet is the normal first run.
        let _ = s.platform().create_dir(&folder);
    }
    let path = format!("{dir}/{MATRIX_FILE}");
    // Kept byte for byte, so what is scored with is what the user installed.
    s.platform()
        .write(&path, text.as_bytes())
        .map_err(|e| CmdError::new(ErrorCode::Io, format!("cannot write {path}: {e}")))?;
    let installed_on = s
        .platform()
        .today()
        .map(|(y, m, d)| format!("{y:04}-{m:02}-{d:02}"))
        .unwrap_or_default();
    let record = Record {
        source: p.source.unwrap_or_default().trim().to_string(),
        installed_on,
        file: from_file.unwrap_or_default(),
    };
    // The record is a convenience: failing to write it must not lose the weights themselves.
    if let Ok(bytes) = serde_json::to_vec_pretty(&record) {
        let record_path = format!("{dir}/{RECORD_FILE}");
        if let Err(e) = s.platform().write(&record_path, &bytes) {
            s.log(
                crate::Level::Warn,
                "cfd",
                format!("cannot write {record_path}: {e}"),
            );
        }
    }
    let mut value = describe(&coverage, &record, true);
    if let Some(o) = value.as_object_mut() {
        o.insert("read_notes".to_string(), json!(notes));
        if !coverage.complete {
            o.insert(
                "hint".to_string(),
                json!(
                    "the weights that are missing have no score: every hit that needs one is \
                     reported without a CFD number, and the report names the keys"
                ),
            );
        }
    }
    Ok(value)
}

/// One answer about the installed table, shared by install and status.
fn describe(
    coverage: &snappiesnap_bio::crispr::cfd::Coverage,
    record: &Record,
    installed: bool,
) -> Value {
    json!({
        "installed": installed,
        "source": record.source,
        "installed_on": record.installed_on,
        "file": record.file,
        "coverage": coverage,
        "reference": "Doench J. G., Fusi N., Sullender M. et al. (2016) Nat. Biotechnol. 34:184-191",
        "note": "SnappieSnap ships no CFD weights: this table is yours, on this machine only",
    })
}

fn status(s: &Session, _: NoParams) -> Result<Value, CmdError> {
    let dir = data_dir(s)?;
    let path = format!("{dir}/{MATRIX_FILE}");
    if !s.platform().exists(&path) {
        return Ok(json!({
            "installed": false,
            "reference": "Doench J. G., Fusi N., Sullender M. et al. (2016) Nat. Biotechnol. 34:184-191",
            "note": "SnappieSnap ships no CFD weights: they are a measured dataset whose licence is unsettled",
            "hint": "crispr_cfd_install installs your own copy; without one, off-target reports give mismatch counts, positions and MIT/Hsu scores and say CFD was not computed",
        }));
    }
    let bytes = s
        .platform()
        .read(&path)
        .map_err(|e| CmdError::new(ErrorCode::Io, format!("cannot read {path}: {e}")))?;
    let text = String::from_utf8_lossy(&bytes);
    let record = record(s);
    match CfdMatrix::parse(&text) {
        Ok((matrix, notes)) => {
            let coverage = matrix.coverage(CFD_LEN);
            let mut value = describe(&coverage, &record, true);
            if let Some(o) = value.as_object_mut() {
                o.insert("read_notes".to_string(), json!(notes));
            }
            Ok(value)
        }
        // A table that no longer reads is reported as such, with the file named, rather than
        // being silently treated as absent here: this command's whole job is to say what is there.
        Err(e) => Ok(json!({
            "installed": false,
            "unreadable": format!("{e}"),
            "file": path,
            "hint": "install it again with crispr_cfd_install, or remove it with crispr_cfd_remove",
        })),
    }
}

fn remove(s: &mut Session, _: NoParams) -> Result<Value, CmdError> {
    let dir = data_dir(s)?;
    let path = format!("{dir}/{MATRIX_FILE}");
    if !s.platform().exists(&path) {
        return Ok(json!({"removed": false, "note": "there was no CFD matrix installed"}));
    }
    s.platform()
        .remove(&path)
        .map_err(|e| CmdError::new(ErrorCode::Io, format!("cannot delete {path}: {e}")))?;
    let record_path = format!("{dir}/{RECORD_FILE}");
    if s.platform().exists(&record_path) {
        // The weights are gone either way; a leftover record is harmless and logged.
        if let Err(e) = s.platform().remove(&record_path) {
            s.log(
                crate::Level::Warn,
                "cfd",
                format!("cannot delete {record_path}: {e}"),
            );
        }
    }
    Ok(json!({
        "removed": true,
        "note": "off-target reports now say CFD was not computed",
    }))
}
