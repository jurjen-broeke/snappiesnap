//! Secondary structure of primers and guides: hairpins and dimers, by free energy.
//!
//! # DNA
//!
//! Stacks use the nearest-neighbour ΔH/ΔS of [`crate::tm`] (SantaLucia 1998) with its salt
//! correction, evaluated at 37 °C: ΔG = ΔH − T·ΔS. Duplexes between two strands (dimers) add the
//! terminal-pair initiation terms of the same paper. Hairpins add a loop penalty instead (DNA
//! hairpin loop ΔG°37 of SantaLucia J., Hicks D. (2004) "The thermodynamics of DNA structural
//! motifs", Annu. Rev. Biophys. Biomol. Struct. 33:415-440, Table 4, with its logarithmic
//! extrapolation for longer loops).
//!
//! # RNA
//!
//! A guide RNA is RNA, and DNA parameters are the wrong ones for it: an RNA helix of the same
//! sequence is markedly more stable, and RNA pairs G with U where DNA does not. [`hairpin_rna`]
//! and [`dimers_rna`] therefore use the RNA model instead, so a number reported for a guide is
//! not a DNA approximation standing in for one. See [`rna`] for the parameters and their
//! sources (Xia 1998 for the helix, Mathews 2004 for the loop), and for what the RNA model here
//! leaves out.
//!
//! # What this is, and what it is not
//!
//! Only ungapped, perfectly paired stretches are considered (no internal mismatches, bulges or
//! loops inside a stem), so values are those of the most stable simple structure: a fast
//! screening estimate in the spirit of the checks oligo suppliers recommend, not a full
//! folding prediction. A structure prediction program that explores every fold will report a
//! lower free energy for the same sequence.

use serde::Serialize;

use crate::tm::TmConditions;

/// Which nucleic acid a sequence is, and so which nearest-neighbour parameters apply.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Polymer {
    #[default]
    Dna,
    Rna,
}

/// 37 °C in kelvin.
const T37: f64 = 310.15;
/// Gas constant, kcal/(K·mol).
const R_KCAL: f64 = 0.001_987;

/// Shortest stem or duplex reported.
pub const MIN_PAIRS: usize = 3;
/// Shortest hairpin loop.
pub const MIN_LOOP: usize = 3;
/// Longest primer analysed.
const MAX_LEN: usize = 200;

/// Warning thresholds (kcal/mol), as commonly recommended for PCR primers.
pub const DIMER_WARN: f64 = -9.0;
pub const DIMER_3PRIME_WARN: f64 = -5.0;
pub const HAIRPIN_WARN: f64 = -3.0;
pub const HAIRPIN_3PRIME_WARN: f64 = -2.0;

/// Threshold for flagging the fold of a guide RNA's spacer (kcal/mol, ΔG°37 by the RNA model).
///
/// Unlike the primer thresholds above, this one is **not** a published cutoff: no reference
/// checked in development gives a free energy beyond which a spacer is known to fail. It is set
/// where it is because an RNA helix is more stable than the DNA helix of the same sequence, so
/// the primer threshold of −3 kcal/mol would flag spacers that work. Treat it as a flag for a
/// human to look at, not as a prediction.
pub const RNA_HAIRPIN_WARN: f64 = -4.0;

/// Nearest-neighbour parameters for RNA, at 37 °C in 1 M NaCl.
///
/// # Sources
///
/// The Watson-Crick and GU helix stacking free energies, the intermolecular initiation term and
/// the terminal AU/GU penalty are those of Xia T., SantaLucia J. Jr., Burkard M. E., Kierzek R.,
/// Schroeder S. J., Jiao X., Cox C., Turner D. H. (1998) "Thermodynamic parameters for an
/// expanded nearest-neighbor model for formation of RNA duplexes with Watson-Crick base pairs",
/// Biochemistry 37:14719-14735. The hairpin loop initiation terms are those of Mathews D. H.,
/// Disney M. D., Childs J. L., Schroeder S. J., Zuker M., Turner D. H. (2004) PNAS
/// 101:7287-7292. The numbers used are the machine-readable Turner 2004 tables published in the
/// Mathews lab's Nearest Neighbor Database (`turner_2004_watson_crick_stack_dg.txt` and
/// `turner_2004_loop_dg.txt`, NNDB 2024-05-04), which is why they carry one decimal place.
///
/// # What is left out, deliberately
///
/// The full Turner model has terms this module does not use, because it only ever evaluates a
/// perfectly paired stem: the hairpin terminal-mismatch stack, the UU/GA and GG first-mismatch
/// bonuses, the special triloop, tetraloop and hexaloop tables, the all-C loop penalty, the
/// special GU closure, and the 5'GGUC/3'CUGG tandem-wobble correction. Every one of those is a
/// bonus or a penalty on a loop or mismatch this module does not model in the first place. The
/// practical effect is that the stated ΔG is a little less negative than a full prediction
/// would give, so a fold this flags is real and a fold it misses may not be.
///
/// There is no salt correction: the Turner parameters are for 1 M NaCl and the model publishes
/// none, so [`TmConditions`] does not enter an RNA number. A DNA one is salt-corrected.
pub mod rna {
    /// The canonical RNA pairs, in table order: the top-strand base first.
    pub const PAIRS: [(u8, u8); 6] = [
        (b'A', b'U'),
        (b'C', b'G'),
        (b'G', b'C'),
        (b'G', b'U'),
        (b'U', b'A'),
        (b'U', b'G'),
    ];

    /// ΔG°37 (kcal/mol) of stacking one pair on another: `STACK_DG[p][q]` is the 5'→3' stack
    /// whose 5'-most pair is `PAIRS[p]` and whose next pair is `PAIRS[q]`, as in
    /// 5'`PAIRS[p].0 PAIRS[q].0`3' / 3'`PAIRS[p].1 PAIRS[q].1`5'.
    ///
    /// The two positive entries are real: the tandem wobbles 5'GG3'/3'UU5' and 5'GU3'/3'UG5'
    /// destabilise a helix.
    const STACK_DG: [[f64; 6]; 6] = [
        //        AU     CG     GC     GU     UA     UG
        /* AU */
        [-0.9, -2.2, -2.1, -0.6, -1.1, -1.4],
        /* CG */ [-2.1, -3.3, -2.4, -1.4, -2.1, -2.1],
        /* GC */ [-2.4, -3.4, -3.3, -1.5, -2.2, -2.5],
        /* GU */ [-1.3, -2.5, -2.1, -0.5, -1.4, 1.3],
        /* UA */ [-1.3, -2.4, -2.1, -1.0, -0.9, -1.3],
        /* UG */ [-1.0, -1.5, -1.4, 0.3, -0.6, -0.5],
    ];

    /// Intermolecular initiation, paid once by a duplex of two separate strands (Xia 1998).
    /// A hairpin is one molecule and does not pay it.
    pub const INIT_DG: f64 = 4.09;
    /// Paid once for each end of a helix closed by an A·U or G·U pair (Xia 1998).
    pub const END_PENALTY_DG: f64 = 0.45;
    /// Paid by a self-complementary duplex (Xia 1998).
    pub const SYMMETRY_DG: f64 = 0.43;

    /// Hairpin loop initiation ΔG°37 (kcal/mol) for loops of 3 to 9 unpaired nucleotides
    /// (Mathews 2004). The nearest-neighbour rules forbid a loop shorter than 3.
    const HAIRPIN_INIT_DG: [f64; 7] = [5.4, 5.6, 5.7, 5.4, 6.0, 5.5, 6.4];

    /// Gas constant, kcal/(K·mol), and 37 °C in kelvin, for the long-loop extrapolation.
    const R_KCAL: f64 = 0.001_987;
    const T37: f64 = 310.15;

    /// Which of [`PAIRS`] `a` over `b` is, or `None` if they do not pair in RNA.
    pub fn pair(a: u8, b: u8) -> Option<usize> {
        PAIRS.iter().position(|&(x, y)| x == a && y == b)
    }

    /// Whether `a` over `b` is a canonical RNA pair: Watson-Crick, or a G·U wobble.
    pub fn pairs_with(a: u8, b: u8) -> bool {
        pair(a, b).is_some()
    }

    /// ΔG°37 of stacking `PAIRS[q]` 3' of `PAIRS[p]`.
    pub fn stack_dg(p: usize, q: usize) -> Option<f64> {
        STACK_DG.get(p)?.get(q).copied()
    }

    /// Whether a helix end closed by this pair pays [`END_PENALTY_DG`]: A·U, U·A, G·U or U·G.
    pub fn end_penalty(p: usize) -> f64 {
        match PAIRS.get(p) {
            Some((b'C', _) | (b'G', b'C')) => 0.0,
            Some(_) => END_PENALTY_DG,
            None => 0.0,
        }
    }

    /// Hairpin loop initiation ΔG°37 for a loop of `n` unpaired nucleotides.
    ///
    /// Tabulated for 3 to 9; beyond that, the extrapolation the model states:
    /// ΔG°37(n) = ΔG°37(9) + 1.75·R·T·ln(n/9).
    pub fn hairpin_init_dg(n: usize) -> Option<f64> {
        if n < super::MIN_LOOP {
            return None;
        }
        if let Some(dg) = HAIRPIN_INIT_DG.get(n - super::MIN_LOOP) {
            return Some(*dg);
        }
        let last = *HAIRPIN_INIT_DG.last()?;
        let longest = super::MIN_LOOP + HAIRPIN_INIT_DG.len() - 1;
        Some(last + 1.75 * R_KCAL * T37 * (n as f64 / longest as f64).ln())
    }
}

/// A duplex between two primers (or a primer and itself).
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Dimer {
    /// ΔG°37, kcal/mol.
    pub dg: f64,
    /// Paired stretch on the first primer, `a_start..a_start + pairs` (5'->3' indices).
    pub a_start: usize,
    /// Paired stretch on the second primer, `b_start..b_start + pairs`.
    pub b_start: usize,
    pub pairs: usize,
    /// The first primer's 3' base is paired, so the dimer can be extended.
    pub a_three_prime: bool,
    /// The second primer's 3' base is paired.
    pub b_three_prime: bool,
}

/// A hairpin: `stem` bases at `start` pair with `stem` bases ending at `end` (exclusive),
/// around a loop.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct Hairpin {
    pub dg: f64,
    pub start: usize,
    pub end: usize,
    pub stem: usize,
    pub loop_len: usize,
    /// The primer's 3' end is in the stem (it can extend on itself).
    pub three_prime: bool,
}

/// Upper-case `seq` in the polymer's own alphabet (T for DNA, U for RNA), or `None` if it is
/// too long or holds anything but the four bases.
fn norm(seq: &[u8], p: Polymer) -> Option<Vec<u8>> {
    let (from, to, ok) = match p {
        Polymer::Dna => (b'U', b'T', &b"ACGT"[..]),
        Polymer::Rna => (b'T', b'U', &b"ACGU"[..]),
    };
    let s: Vec<u8> = seq
        .iter()
        .map(|b| match b.to_ascii_uppercase() {
            x if x == from => to,
            o => o,
        })
        .collect();
    (s.len() <= MAX_LEN && s.iter().all(|b| ok.contains(b))).then_some(s)
}

/// Whether `a` pairs with `b`: Watson-Crick for DNA, and also G·U for RNA.
fn pairs_with(a: u8, b: u8, p: Polymer) -> bool {
    match p {
        Polymer::Dna => matches!(
            (a, b),
            (b'A', b'T') | (b'T', b'A') | (b'C', b'G') | (b'G', b'C')
        ),
        Polymer::Rna => rna::pairs_with(a, b),
    }
}

/// ΔH (kcal/mol) and ΔS (cal/(K·mol), 1 M Na+) of the stacks along `s` (one strand of a
/// perfectly paired stretch), without initiation.
fn stacks(s: &[u8]) -> Option<(f64, f64)> {
    let (mut dh, mut ds) = (0.0, 0.0);
    for w in s.windows(2) {
        let (h, e) = crate::tm::nn_pair(*w.first()?, *w.get(1)?)?;
        dh += h;
        ds += e;
    }
    Some((dh, ds))
}

fn salt_ds(pairs: usize, c: &TmConditions) -> f64 {
    let na = crate::tm::sodium_equivalent(c);
    if na > 0.0 && na.is_finite() && pairs > 1 {
        0.368 * (pairs - 1) as f64 * na.ln()
    } else {
        0.0
    }
}

/// ΔG°37 of a perfectly paired duplex whose one strand is `s` (with initiation).
fn duplex_dg(s: &[u8], c: &TmConditions) -> Option<f64> {
    let (mut dh, mut ds) = stacks(s)?;
    for end in [s.first()?, s.last()?] {
        let (h, e) = crate::tm::nn_init(*end);
        dh += h;
        ds += e;
    }
    ds += salt_ds(s.len(), c);
    Some(dh - T37 * ds / 1000.0)
}

/// ΔG°37 of the stacks of a perfectly paired RNA stem, plus the penalty for each of its two
/// ends, and intermolecular initiation if the two strands are separate molecules.
///
/// `top` runs 5'→3'; `bottom[i]` is the base paired with `top[i]`, so `bottom` runs 3'→5'.
/// `None` if any position is not a canonical RNA pair.
fn rna_stem_dg(top: &[u8], bottom: &[u8], intermolecular: bool) -> Option<f64> {
    if top.is_empty() || top.len() != bottom.len() {
        return None;
    }
    let pairs: Option<Vec<usize>> = top
        .iter()
        .zip(bottom)
        .map(|(&a, &b)| rna::pair(a, b))
        .collect();
    let pairs = pairs?;
    let mut dg = 0.0;
    for w in pairs.windows(2) {
        dg += rna::stack_dg(*w.first()?, *w.get(1)?)?;
    }
    dg += rna::end_penalty(*pairs.first()?) + rna::end_penalty(*pairs.last()?);
    if intermolecular {
        dg += rna::INIT_DG;
    }
    Some(dg)
}

/// ΔG°37 of a perfectly paired stem, by polymer. `intermolecular` marks a duplex of two
/// separate strands, which pays an initiation the stem of a hairpin does not.
fn stem_dg(
    top: &[u8],
    bottom: &[u8],
    p: Polymer,
    c: &TmConditions,
    intermolecular: bool,
) -> Option<f64> {
    match p {
        Polymer::Rna => rna_stem_dg(top, bottom, intermolecular),
        Polymer::Dna if intermolecular => duplex_dg(top, c),
        // A DNA hairpin stem: the stacks and the salt term, with the loop penalty added by the
        // caller in place of a duplex initiation.
        Polymer::Dna => {
            let (dh, ds) = stacks(top)?;
            Some(dh - T37 * (ds + salt_ds(top.len(), c)) / 1000.0)
        }
    }
}

/// The loop penalty of a hairpin with `n` unpaired bases, by polymer.
fn loop_penalty(n: usize, p: Polymer) -> Option<f64> {
    match p {
        Polymer::Dna => Some(loop_dg(n)),
        Polymer::Rna => rna::hairpin_init_dg(n),
    }
}

/// Hairpin loop ΔG°37 (SantaLucia & Hicks 2004, Table 4), interpolated between listed sizes and
/// extrapolated beyond 30 with 2.44·R·T·ln(n/30).
fn loop_dg(n: usize) -> f64 {
    const TABLE: [(usize, f64); 15] = [
        (3, 3.5),
        (4, 3.5),
        (5, 3.3),
        (6, 4.0),
        (7, 4.2),
        (8, 4.3),
        (9, 4.5),
        (10, 4.6),
        (12, 5.0),
        (14, 5.1),
        (16, 5.3),
        (18, 5.5),
        (20, 5.7),
        (25, 6.1),
        (30, 6.5),
    ];
    if n > 30 {
        return 6.5 + 2.44 * R_KCAL * T37 * (n as f64 / 30.0).ln();
    }
    let mut prev = (3, 3.5);
    for &(size, dg) in &TABLE {
        if n == size {
            return dg;
        }
        if n < size {
            let f = (n - prev.0) as f64 / (size - prev.0) as f64;
            return prev.1 + f * (dg - prev.1);
        }
        prev = (size, dg);
    }
    6.5
}

/// The most stable DNA dimer between `a` and `b` (both 5'->3'), and the most stable one that
/// pairs a 3' end of either. `None` if no stretch of [`MIN_PAIRS`] pairs or the sequences
/// aren't plain DNA.
pub fn dimers(a: &[u8], b: &[u8], c: &TmConditions) -> Option<(Option<Dimer>, Option<Dimer>)> {
    dimers_in(a, b, c, Polymer::Dna)
}

/// As [`dimers`], with RNA parameters: for two guide RNAs, or a guide against itself.
pub fn dimers_rna(a: &[u8], b: &[u8], c: &TmConditions) -> Option<(Option<Dimer>, Option<Dimer>)> {
    dimers_in(a, b, c, Polymer::Rna)
}

/// The most stable dimer between `a` and `b` (both 5'->3'), and the most stable one that pairs
/// a 3' end of either. `None` if no stretch of [`MIN_PAIRS`] pairs or the sequences aren't
/// plain bases of `p`.
pub fn dimers_in(
    a: &[u8],
    b: &[u8],
    c: &TmConditions,
    p: Polymer,
) -> Option<(Option<Dimer>, Option<Dimer>)> {
    let (a, b) = (norm(a, p)?, norm(b, p)?);
    let (na, nb) = (a.len(), b.len());
    if na == 0 || nb == 0 {
        return Some((None, None));
    }
    let mut best: Option<Dimer> = None;
    let mut best3: Option<Dimer> = None;
    // Antiparallel: a[i] pairs with b[j] where i + j = d (a runs 5'->3', b runs 3'->5').
    for d in 0..(na + nb).saturating_sub(1) {
        let mut i = d.saturating_sub(nb - 1);
        let last = d.min(na - 1);
        while i <= last {
            let j = d - i;
            if !a
                .get(i)
                .zip(b.get(j))
                .is_some_and(|(&x, &y)| pairs_with(x, y, p))
            {
                i += 1;
                continue;
            }
            // A maximal run starting at i (j decreasing as i increases).
            let mut k = 0;
            while i + k <= last
                && j >= k
                && a.get(i + k)
                    .zip(b.get(j - k))
                    .is_some_and(|(&x, &y)| pairs_with(x, y, p))
            {
                k += 1;
            }
            // The partner of a[i + m] is b[j - m], so the stem's lower strand read 3'->5' is
            // b[j + 1 - k .. j + 1] reversed.
            let partner: Vec<u8> = (0..k).filter_map(|m| b.get(j - m).copied()).collect();
            if k >= MIN_PAIRS
                && let Some(seg) = a.get(i..i + k)
                && let Some(dg) = stem_dg(seg, &partner, p, c, true)
            {
                let dimer = Dimer {
                    dg,
                    a_start: i,
                    b_start: j + 1 - k,
                    pairs: k,
                    a_three_prime: i + k == na,
                    b_three_prime: j + 1 == nb,
                };
                let three = dimer.a_three_prime || dimer.b_three_prime;
                if best.as_ref().is_none_or(|x| dg < x.dg) {
                    best = Some(dimer.clone());
                }
                if three && best3.as_ref().is_none_or(|x| dg < x.dg) {
                    best3 = Some(dimer);
                }
            }
            i += k.max(1);
        }
    }
    Some((best, best3))
}

/// The most stable DNA hairpin of `s` (5'->3'), if any has a stem of [`MIN_PAIRS`] or more.
pub fn hairpin(s: &[u8], c: &TmConditions) -> Option<Hairpin> {
    hairpin_in(s, c, Polymer::Dna)
}

/// As [`hairpin`], with RNA parameters: how a guide RNA folds on itself.
pub fn hairpin_rna(s: &[u8], c: &TmConditions) -> Option<Hairpin> {
    hairpin_in(s, c, Polymer::Rna)
}

/// The most stable hairpin of `s` (5'->3'), if any has a stem of [`MIN_PAIRS`] or more.
pub fn hairpin_in(s: &[u8], c: &TmConditions, p: Polymer) -> Option<Hairpin> {
    let s = norm(s, p)?;
    let n = s.len();
    let mut best: Option<Hairpin> = None;
    // Stem: s[i..i+k] pairs with s[j-k..j] reversed, loop = (j - k) - (i + k).
    for i in 0..n {
        for j in (i + 2 * MIN_PAIRS + MIN_LOOP)..=n {
            let mut k = 0;
            while i + k < j.saturating_sub(k + 1)
                && s.get(i + k)
                    .zip(s.get(j - 1 - k))
                    .is_some_and(|(&x, &y)| pairs_with(x, y, p))
            {
                k += 1;
            }
            // Keep a loop of at least MIN_LOOP.
            while k > 0 && (j - k).saturating_sub(i + k) < MIN_LOOP {
                k -= 1;
            }
            if k < MIN_PAIRS {
                continue;
            }
            let loop_len = (j - k) - (i + k);
            let Some(arm) = s.get(i..i + k) else { continue };
            // The partner of s[i + m] is s[j - 1 - m].
            let partner: Vec<u8> = (0..k).filter_map(|m| s.get(j - 1 - m).copied()).collect();
            let (Some(stem), Some(penalty)) = (
                stem_dg(arm, &partner, p, c, false),
                loop_penalty(loop_len, p),
            ) else {
                continue;
            };
            let dg = stem + penalty;
            if best.as_ref().is_none_or(|h| dg < h.dg) {
                best = Some(Hairpin {
                    dg,
                    start: i,
                    end: j,
                    stem: k,
                    loop_len,
                    three_prime: j == n,
                });
            }
        }
    }
    best
}

/// Plain-language problems with a primer's structure (empty if none).
pub fn warnings(seq: &[u8], c: &TmConditions) -> Vec<String> {
    let mut out = Vec::new();
    if let Some(h) = hairpin(seq, c) {
        let limit = if h.three_prime {
            HAIRPIN_3PRIME_WARN
        } else {
            HAIRPIN_WARN
        };
        if h.dg <= limit {
            let at = if h.three_prime { " at the 3' end" } else { "" };
            out.push(format!("hairpin{at}, \u{394}G {:.1} kcal/mol", h.dg));
        }
    }
    if let Some((any, three)) = dimers(seq, seq, c) {
        if let Some(d) = three.filter(|d| d.dg <= DIMER_3PRIME_WARN) {
            out.push(format!(
                "self-dimer at the 3' end, \u{394}G {:.1} kcal/mol",
                d.dg
            ));
        } else if let Some(d) = any.filter(|d| d.dg <= DIMER_WARN) {
            out.push(format!("self-dimer, \u{394}G {:.1} kcal/mol", d.dg));
        }
    }
    out
}

/// Cross-dimer problems between two primers (empty if none).
pub fn pair_warnings(a: &[u8], b: &[u8], c: &TmConditions) -> Vec<String> {
    let mut out = Vec::new();
    if let Some((any, three)) = dimers(a, b, c) {
        if let Some(d) = three.filter(|d| d.dg <= DIMER_3PRIME_WARN) {
            out.push(format!(
                "primers pair at a 3' end, \u{394}G {:.1} kcal/mol",
                d.dg
            ));
        } else if let Some(d) = any.filter(|d| d.dg <= DIMER_WARN) {
            out.push(format!(
                "primers pair with each other, \u{394}G {:.1} kcal/mol",
                d.dg
            ));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn c() -> TmConditions {
        TmConditions::default()
    }

    #[test]
    fn hairpin_by_hand() {
        // GGGG/CCCC stem around a 4-nt loop: three GG/CC stacks (ΔH -8.0, ΔS -19.9 each), the
        // salt term 0.368·3·ln(0.1), and the 4-nt loop's +3.5.
        let h = hairpin(b"GGGGAAAACCCC", &c()).unwrap();
        assert_eq!(
            (h.start, h.end, h.stem, h.loop_len, h.three_prime),
            (0, 12, 4, 4, true)
        );
        let ds = 3.0 * -19.9 + 0.368 * 3.0 * (0.1f64).ln();
        let expected = 3.0 * -8.0 - T37 * ds / 1000.0 + 3.5;
        assert!((h.dg - expected).abs() < 1e-9, "{} vs {expected}", h.dg);
        assert!((h.dg - -1.20).abs() < 0.02);
        // No stem, no hairpin; too short a loop doesn't count.
        assert!(hairpin(b"AAAAAAAAAAAA", &c()).is_none());
        assert!(hairpin(b"GGGCCC", &c()).is_none());
    }

    #[test]
    fn dimers_by_hand() {
        // A palindromic 3' end pairs with itself: GAATTC/GAATTC.
        let (any, three) = dimers(b"TTTTTTGAATTC", b"TTTTTTGAATTC", &c()).unwrap();
        let three = three.unwrap();
        assert_eq!((three.a_start, three.b_start, three.pairs), (6, 6, 6));
        assert!(three.a_three_prime && three.b_three_prime);
        let mut ds = 0.0;
        let mut dh = 0.0;
        for w in b"GAATTC".windows(2) {
            let (h, s) = crate::tm::nn_pair(w[0], w[1]).unwrap();
            dh += h;
            ds += s;
        }
        // Terminal G·C at both ends.
        dh += 0.2;
        ds += -5.6 + 0.368 * 5.0 * (0.1f64).ln();
        assert!((three.dg - (dh - T37 * ds / 1000.0)).abs() < 1e-9);
        assert_eq!(any.unwrap().dg, three.dg);
        // Nothing pairs.
        assert_eq!(dimers(b"AAAAAAAA", b"CCCCCCCC", &c()), Some((None, None)));
    }

    #[test]
    fn warnings_flag_bad_primers() {
        // A strong 3' palindrome.
        let w = warnings(b"ACGTACGTGCGGCCGC", &c());
        assert!(w.iter().any(|x| x.contains("self-dimer")), "{w:?}");
        // A good, unstructured primer.
        assert!(
            warnings(b"GTAAAACGACGGCCAGTG", &c()).is_empty(),
            "{:?}",
            warnings(b"GTAAAACGACGGCCAGTG", &c())
        );
        let w = pair_warnings(b"TTTTTTTTGCGGCCGC", b"AAAAAAAAGCGGCCGC", &c());
        assert!(!w.is_empty());
    }

    /// The RNA helix terms, worked out by hand from the published values. The NNDB's own
    /// worked example (Nearest Neighbor Database, Watson-Crick-Franklin helices, "non-self
    /// complementary duplex") is 5'GCAG3'/3'CGUC5': initiation plus the stacks
    /// (GC followed by CG), (CG followed by AU), (AU followed by CG) and (CG followed by GC),
    /// which it totals as −6.04 kcal/mol from two-decimal parameters. The one-decimal table
    /// this module uses gives −6.01.
    #[test]
    fn rna_helix_by_hand() {
        // The four stacks of 5'GCAG3' over 3'CGUC5', read as pairs: G·C, C·G, A·U, G·C.
        let (gc, cg, au) = (2, 1, 0);
        assert_eq!(rna::pair(b'G', b'C'), Some(gc));
        assert_eq!(rna::pair(b'C', b'G'), Some(cg));
        assert_eq!(rna::pair(b'A', b'U'), Some(au));
        let sum = rna::stack_dg(gc, cg).unwrap()
            + rna::stack_dg(cg, au).unwrap()
            + rna::stack_dg(au, cg).unwrap()
            + rna::stack_dg(cg, gc).unwrap();
        assert!((sum - (-3.4 - 2.1 - 2.2 - 2.4)).abs() < 1e-9, "{sum}");
        let total = rna::INIT_DG + sum;
        assert!((total - -6.01).abs() < 1e-9, "{total}");
        // Both ends are G·C, so no end penalty; an A·U or G·U end pays 0.45.
        assert_eq!(rna::end_penalty(gc), 0.0);
        assert_eq!(rna::end_penalty(cg), 0.0);
        assert_eq!(rna::end_penalty(au), rna::END_PENALTY_DG);
        assert_eq!(rna::end_penalty(rna::pair(b'G', b'U').unwrap()), 0.45);
        // A stack is read the same way round whichever strand you read it from:
        // 5'AG3'/3'UC5' is 5'CU3'/3'GA5' read the other way.
        let ua = rna::pair(b'U', b'A').unwrap();
        assert_eq!(rna::stack_dg(au, gc), rna::stack_dg(cg, ua));
        // The two tandem wobbles that destabilise a helix.
        let (gu, ug) = (
            rna::pair(b'G', b'U').unwrap(),
            rna::pair(b'U', b'G').unwrap(),
        );
        assert_eq!(rna::stack_dg(gu, ug), Some(1.3));
        assert_eq!(rna::stack_dg(ug, gu), Some(0.3));
        // G does not pair with U in DNA, and does in RNA.
        assert!(!pairs_with(b'G', b'T', Polymer::Dna));
        assert!(pairs_with(b'G', b'U', Polymer::Rna));
    }

    #[test]
    fn rna_hairpin_by_hand() {
        // GGGG/CCCC stem around a 4-nt loop: three GG/CC stacks at −3.3 each, no end penalty
        // (both ends are G·C), and the 4-nt loop's +5.6.
        let h = hairpin_rna(b"GGGGAAAACCCC", &c()).unwrap();
        assert_eq!(
            (h.start, h.end, h.stem, h.loop_len, h.three_prime),
            (0, 12, 4, 4, true)
        );
        let expected = 3.0 * -3.3 + 5.6;
        assert!((h.dg - expected).abs() < 1e-9, "{} vs {expected}", h.dg);
        // The same sequence as DNA is markedly less stable, which is the whole point of
        // having RNA parameters at all.
        let dna = hairpin(b"GGGGAAAACCCC", &c()).unwrap();
        assert!(h.dg < dna.dg - 2.0, "rna {} dna {}", h.dg, dna.dg);
        // T is read as U, so the same spacer written either way folds the same.
        assert_eq!(hairpin_rna(b"GGGGTTTTCCCC", &c()).map(|x| x.stem), Some(4));
        // A stem a DNA model cannot see, because it rests on G·U wobbles.
        let wobble = hairpin_rna(b"GUGUGAAAAUGUGU", &c());
        assert!(wobble.is_some(), "{wobble:?}");
        assert!(hairpin(b"GTGTGAAAATGTGT", &c()).is_none());
    }

    #[test]
    fn rna_loop_initiation() {
        // Tabulated for 3 to 9 (Mathews 2004).
        assert_eq!(rna::hairpin_init_dg(2), None);
        assert_eq!(rna::hairpin_init_dg(3), Some(5.4));
        assert_eq!(rna::hairpin_init_dg(6), Some(5.4));
        assert_eq!(rna::hairpin_init_dg(9), Some(6.4));
        // Beyond 9, the model's own extrapolation, which the published table rounds to 6.5 at
        // 10 and 7.7 at 30.
        let ten = rna::hairpin_init_dg(10).unwrap();
        assert!((ten - 6.5).abs() < 0.05, "{ten}");
        let thirty = rna::hairpin_init_dg(30).unwrap();
        assert!((thirty - 7.7).abs() < 0.05, "{thirty}");
        assert!(rna::hairpin_init_dg(10_000).unwrap() > thirty);
    }

    #[test]
    fn rna_dimers_and_hostile_input() {
        // A palindrome pairs with itself: 5'GCGC3' over 3'CGCG5', so the stacks are
        // (GC followed by CG), (CG followed by GC), (GC followed by CG), plus initiation.
        let (any, three) = dimers_rna(b"AAAAGCGC", b"AAAAGCGC", &c()).unwrap();
        let three = three.unwrap();
        assert_eq!(three.pairs, 4);
        let expected = rna::INIT_DG + -3.4 + -2.4 + -3.4;
        assert!((three.dg - expected).abs() < 1e-9, "{} ", three.dg);
        assert_eq!(any.unwrap().dg, three.dg);
        for s in [
            &b""[..],
            b"A",
            b"NNNN",
            b"ACG-U",
            &[0xff; 5],
            &vec![b'G'; 500],
        ] {
            let _ = hairpin_rna(s, &c());
            let _ = dimers_rna(s, b"ACGU", &c());
        }
    }

    #[test]
    fn loops() {
        assert_eq!(loop_dg(4), 3.5);
        assert!((loop_dg(11) - 4.8).abs() < 1e-9);
        assert!(loop_dg(60) > 6.5);
    }

    #[test]
    fn hostile_inputs() {
        for s in [
            &b""[..],
            b"A",
            b"NNNN",
            b"ACG-T",
            &[0xff; 5],
            &vec![b'G'; 500],
        ] {
            let _ = hairpin(s, &c());
            let _ = dimers(s, b"ACGT", &c());
            let _ = warnings(s, &c());
        }
        let long: Vec<u8> = (0..200).map(|i| b"ACGT"[i % 4]).collect();
        assert!(hairpin(&long, &c()).is_some());
    }
}
