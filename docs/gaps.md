# Gaps

**Updated:** 2026-12-09

Known shortfalls, ranked. Pick work from the top. Remove or update a row when the work lands, and record the date.

| Rank | Gap | Dimension | Milestone | Notes |
|---|---|---|---|---|
| 1 | No methylation sensitivity (dam/dcm/CpG) | enzymes | M4 | Sensitivity needs a per-enzyme dataset (the source is still to be chosen) |
| 2 | Built-in DNA elements lack promoters, origins and polyA signals (their source records annotate them only as points or not at all) | features | — | 42 elements plus 976 FPbase proteins. Literature boundaries allowed; T7 promoter and the eight Gateway att sites done, more to add. Vector library download landed (system curl for HTTPS). Next: more literature-boundary elements |
| 6 | Derived caches in `.dna` (e.g. packet 0x03, `translationMW`, notes `LastModified`) aren't updated after edits | file formats | M2/M4 | Primer binding sites are rewritten since 2026-10-24 |
| 3 | CRISPR scoring ships no published dataset: CFD needs a matrix the user installs, and on-target scoring is rule-based (no Doench model) | crispr | M10 | Phases 1-4 landed 2026-12-07/09 (design, scoring, naming, oligos; the break and its repair; off-target search with bulges; MMEJ deletions; base and prime editing; screening primers and the screening digest; a persistent guide index; RNA folding for the guide; Cas13; CFD scoring from a matrix the user installs). Both remaining gaps are one decision, recorded in `plan/adr/0009-crispr-scoring-sources.md`: CFD's weights and Doench 2014's coefficients are measured supplementary datasets with unsettled terms, so SnappieSnap ships the algorithm and the user brings the numbers. Reopen if either is published under terms we can redistribute. Plan: `plan/crispr.md` |
| 10 | No SBOL 3; a read opened from .ab1/.scf loses its chromatogram when saved as .dna; overlapping reads aren't assembled into a consensus | file formats / alignment | M2/M7 | EMBL, GFF3 and SBOL 2 done 2026-10-24. ABIF/SCF reads open, show and trim since 2026-11-02; reads matched to constructs in .dna (ZTR) are read since 0.11.0. Writing traces into .dna needs a ZTR writer and a check in the reference app |

## Revision history

- 2026-12-09: A menu bar, derived from the command registry: every command that names a menu path is in it with its own label, shortcut and description, so the menus cannot drift from what the app can do and a new command needs no second list to be added to. An entry whose command has a panel opens that panel (CRISPR, Primers, Features, Align, Notes, the Gene window; the cloning commands start a cloning experiment with their technique chosen); anything else that needs input asks for it in a dialog generated from the command's own JSON Schema, with the selection filled into a range. Programmatic calls still never open a dialog.
- 2026-12-09: A gene by name from NCBI (`gene_search`, `gene_open`, and the Gene window): the symbol resolved at NCBI Gene, the annotated stretch of the chromosome fetched with its flanks, and every transcript the annotation gives it, so a gene arrives with its exons and splice variants rather than as bare sequence. The introns between one transcript's exons (or every transcript's) are derived by SnappieSnap and say so on themselves; the record, its accession and the span are recorded in the document's notes. Requests are paced to NCBI's three a second and carry nothing but the query.
- 2026-12-09: CRISPR CFD scoring (phase 4, rest): the algorithm, with the weights left to the user. SnappieSnap ships no CFD matrix - it is a measured dataset whose licence is unsettled - so `crispr_cfd_install` takes the table from the user's own copy in the published key naming, keeps it verbatim in the data folder, and every off-target report names the matrix it scored with. Without one, reports say CFD was not computed and why. A partial table scores the hits it covers and names the keys it lacks rather than standing 1.0 in for a missing weight.
- 2026-12-08: Guide index (phase 4, part): an off-target index built once from a FASTA or GenBank file and kept in the data folder, so repeated searches against one genome skip the reading and the PAM-finding (about 150x per guide on a 5 Mb sequence). It is exact — the seed narrows the candidates but is never required to match, so a seed mismatch is found like any other — and it is used only while the file is unchanged byte for byte.
- 2026-12-08: Screening digest (phase 4, part): the screening band cut with a restriction enzyme, so a single-base edit that leaves both bands the same length can still be read on a gel; a suggestion whose cut count differs between the templates is marked as reading a site the edit changed and sorted first, an uncut lane is flagged as indistinguishable from a failed digest, and the enzyme pool is the one Diagnostic Digest uses (commercial, a given list, or the lab's own set).
- 2026-12-08: Screening primers (phase 4, part): a PCR across the stretch that changed, with both primers clear of it, run in simulation against the construct before the edit and against the donor, so a pair that amplifies the donor or gives the same band as the parent is reported rather than offered; a long insert is screened at each junction.
- 2026-12-08: CRISPR RNA folding, bulges and Cas13 (phase 4, rest): the guide's own fold by RNA nearest-neighbour parameters; off-target sites reached by looping one base out of either strand; three type VI nucleases and guide design against a transcript, with every omission stated.
- 2026-12-08: CRISPR prime editing (phase 4, part): the pegRNA worked out from the edit asked for — primer binding site, RT template, 3' extension and the new flap — on either strand and across the origin, with PE3 and PE3b second-nick guides and the re-nick check.
- 2026-12-07: CRISPR base editing (phase 4, part): BE3 and ABE7.10 as data rows with checked windows, every change in the window with its codon and amino acid, and the product as a new construct.
- 2026-12-07: CRISPR end-joining prediction (phase 4, part): the deletions microhomology makes likely at a break, deduplicated to one per annealing event, with the frameshift share and a way to apply one.
- 2026-12-07: CRISPR off-target search (phase 3): a space the user names (open tabs or a FASTA/GenBank file), mismatch positions from both ends, the PAM-proximal seed, MIT/Hsu scoring and aggregate specificity, each report naming what was searched.
- 2026-12-07: CRISPR edit simulation (phase 2): the break as fragments with their ends, paired nickases as one break, rejoin/indel/excision/HDR repair with the arms verified, and the re-cut check.
- 2026-12-07: CRISPR guide design (phase 1): 11 nucleases as data, guides found and scored on either strand and across the origin, kept as `gr`-named features, with the oligos to order.
- 2026-11-13: the Cloning experiment builds from the constructs open in tabs, so the web build can clone and an edited tab needs no saving first.
- 2026-11-13: the cloning experiment's enzyme fields offer what the lab holds, and say when a typed enzyme isn't in the set or in the database.
- 2026-11-02: near-match feature detection allows inserted and missing bases.
- 2026-11-02: maps exported as SVG (vector) and PNG.
- 2026-11-02: sequencing reads matched to a construct in its .dna file are read and checked.
- 2026-11-02: primer binding sites that match only at the 5' end.
- 2026-11-02: Check Reads: several reads against a construct, with the traces at each difference.
- 2026-11-02: diagnostic digest designer in the Experiments menu.
- 2026-11-02: go to a position or range by its numbers; the status bar describes the selection (GC %, Tm, molecular weight).
- 2026-11-02: gel experiments are saved to and reopened from `.ssexp` files (format documented for other applications).
- 2026-11-02: sequencing reads (.ab1, .scf) open with their chromatogram in a Trace tab; low-quality ends are trimmed (also before aligning to the construct).
- 2026-11-05: the cloning experiment: technique, vector, insert and product in four steps, from files, with the product opened as a new construct (the Cloning tab is gone).
- 2026-11-06: a folder of one-primer files imports into the oligo library, each named after its file (how labs keep cloning primers).
- 2026-11-06: Diagnostic Digest searches the chosen enzyme set (what the lab holds), so suggestions are runnable; widening is explicit and marks what the set hasn't got.
- 2026-11-05: the eight Gateway att sites detected out of the box (attB1/2, attL1/2, attR1/2, attP1/2); promoters, origins and polyA signals still open.
- 2026-10-29: lab oligo library: import a list once, find the oligos that bind a construct, add them as primers.
- 2026-10-28: feature colours set with a colour picker, and shown (stored colours, from the picker or `.dna` files, now win over the automatic colour by name and type); map/sequence background in Preferences.
- 2026-10-28: gel experiments: one gel across several open constructs, each lane with its own method.
- 2026-10-28: the map and sequence view can draw their enzymes from an enzyme set of the user's own (imported from a text file, kept between sessions).
- 2026-10-24: SBOL 2 (open, save, convert).
- 2026-10-24: EMBL and GFF3 (open, save, convert; GFF3 annotations onto an open sequence).
- 2026-10-24: user-started vector library download (HTTPS via the system curl).
- 2026-10-24: users add their own and designed features to their library.
- 2026-10-24: 14 more built-in elements (markers, regulators, CMV enhancer, ccdA/B, gIII).
- 2026-10-24: FPbase fluorescent proteins detected by translation.
- 2026-10-24: near-match feature detection (substitutions, default 2%).
- 2026-10-24: built-in features from public records (exact detection); near matches and a larger set still open.
- 2026-10-24: MCP attaches to the running app (`mcp --attach PORT`).
- 2026-10-24: undo keeps only the changed residues per step (10 Mb, 100 edits: 1.05 GB to 70 MB).
- 2026-10-24: map zoom (pinch, Cmd/Ctrl+scroll, buttons; linear maps along the sequence) and two documents side by side on the map.
- 2026-10-24: saving without construction history (a copy, or removing it from the document).
- 2026-10-24: primers and notes are edited and saved into `.dna` (binding sites follow sequence edits); confirmed in the reference application.
- 2026-10-24: the enzymes shown on the map and in the sequence view can be chosen; methylation remains.
- 2026-10-24: find in the sequence view; the copy/paste/find row is closed.
- 2026-10-24: copy, cut and paste in the sequence view; find remains.
- 2026-10-24: closed feature colours (colours must stay stable through processing rather than match the reference app; file colours are carried and our maps colour by name and type) and new-file confirmation (files built from scratch, with and without history, open in the reference app).
- 2026-10-24: save-without-history option added to the list.
- 2026-10-23: several documents open in tabs.
- 2026-10-23: sites and translations in the sequence view; methylation noted.
- 2026-10-23: `.dna` primers are imported and their binding sites computed.
- 2026-10-22: GenBank and FASTA landed; added feature colours and remaining formats.
- 2026-10-22: M3 landed (UI); reranked.
- 2026-10-22: `.dna` read/write landed; reranked file-format gaps.
- 2026-10-21: M1 done. Infrastructure and MCP gaps closed; added snapshot-undo and single-document gaps.
- 2026-10-21: page created (M0).
