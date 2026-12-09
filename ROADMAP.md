# SnappieSnap roadmap

**Stage:** M7 done (DNA, protein and multiple alignment; chromatograms: .ab1/.scf reads, Trace tab, quality trimming); M6 cloning done (restriction, Gateway, Gibson/In-Fusion, Golden Gate, mutagenesis, TA/TOPO; history read, shown, recorded and written to .dna, checked in the reference app); M4 done except methylation (deferred by owner); M5 done · **Updated:** 2026-12-09

| Parity | Value | Source |
|---|---|---|
| Version | 0.58.0 (0.x.y: features raise x, fixes raise y; see AGENTS.md › Versioning) | `Cargo.toml`, [CHANGELOG.md](CHANGELOG.md) |
| Overall parity (weighted) | 57.5% | [docs/target-app-parity.md](docs/target-app-parity.md) |
| Byte-exact round trip (open → save) | 8 / 8 local corpus files (.dna, GenBank, FASTA) | `cargo xtask corpus-test` (local corpus) |

## Milestones

| | Milestone | State |
|---|---|---|
| M0 | Workspace, never-crash lints, layering, licence/asset/wasm gates, CI | done (licence files wait on the licence decision) |
| M1 | Sequence model, command registry, undo, panic guard, **MCP**, CLI, hostile-input and scenario tests | done (control channel arrives with the app in M3) |
| M2 | File formats: **`.dna` byte-exact**, GenBank, EMBL, FASTA, GFF3 | done for `.dna`, GenBank, EMBL, GFF3, SBOL 2 and FASTA (open, save, convert); GFF3 annotations onto an open sequence |
| M3 | Desktop UI: sequence view, circular/linear maps, panels, session recording | done: shell, maps, sequence view with editing, features/history panels, control channel with `ui.render`, CLI image export, `--record` |
| M4 | Enzymes and digests, ORFs, translation | nearly done: enzymes, digests, REBASE, map labels, Enzymes view, translation (NCBI codes), ORFs, protein properties; sites in the sequence view; left: methylation sensitivity (needs a dataset decision) |
| M5 | Primers, Tm, PCR | done: binding sites, Tm, hairpins/dimers, design, PCR simulation; saving primers into `.dna` waits on a check in the reference app |
| M6 | Cloning simulation, history tree, gel simulation | done: restriction cloning, Gateway (checked against the reference app), Gibson/In-Fusion, Golden Gate and mutagenesis done; gel done; construction history read, recorded and written to `.dna` (opens in the reference app); TA/TOPO. Open: primers of earlier steps in written histories |
| M7 | Alignment, chromatograms | done: DNA and protein alignment, alignment to the construct, multiple alignment; chromatograms from .ab1 and .scf with a Trace tab, quality trimming and reads aligned to the construct. Later: traces under alignments, assembling several reads |
| M8 | Web build, performance budgets, installers | in progress: web version runs in the browser with file open and download (docs/web.md, 0.15.0); packaging on GitHub Actions (docs/packaging.md): Linux .deb/.rpm, Windows .exe/.msi, the web archive and a universal macOS .dmg, published from a version tag (unsigned until certificates are set up) |
| M9 | Parity long tail ([docs/gaps.md](docs/gaps.md)) | in progress: saving without construction history, map zoom and side-by-side maps, features table and editor, feature detection (own files and a built-in set from public records, near matches, FPbase proteins by translation), fetching a gene from NCBI by name with its exons, splice variants and derived introns, and a menu bar built from the command registry (every command with a menu path, each needing input asked for it in a dialog generated from its own parameter schema), done |
| M10 | CRISPR: guide design, editing simulation, off-targets | in progress: phase 1 done (nuclease table of 14 variants, guide design and scoring, naming, ordering oligos, CRISPR tab); phase 2 done (the break as fragments with their ends, paired nickases, rejoin/indel/excision/HDR repair, the re-cut check, the product as a new document with its history); phase 3 done (off-target search over open tabs or a FASTA/GenBank file, mismatch positions and seed, MIT/Hsu scoring and specificity). phase 4 in progress (the deletions microhomology predicts; base editing with bystanders and their protein consequences; prime editing, with the pegRNA worked out from the edit you ask for and PE3/PE3b second nicks; screening primers, checked by running the PCR on the parent and the donor; the screening digest, which cuts that band when its size says nothing; a persistent guide index, so one genome is read once and searched many times; RNA nearest-neighbour parameters for the guide's own fold; bulges in the off-target search; Cas13, which knocks a transcript down rather than editing DNA; CFD scoring, computed from a matrix the user installs, since its weights are a dataset SnappieSnap may not ship). Phase 4 is complete; what is left is a dataset decision recorded in `plan/adr/0009-crispr-scoring-sources.md`. See `plan/crispr.md` |

## Planned

| Item | Notes |
|---|---|
| CRISPR scoring datasets | CFD is computed from a matrix the user installs; Doench 2014 Rule Set 1 is not implemented. Both are measured supplementary datasets with unsettled terms: SnappieSnap ships the algorithm, not the numbers (`plan/adr/0009-crispr-scoring-sources.md`). |
| More experiment designs | The Experiments menu holds Simulate Gel, Diagnostic Digest and Check Reads. Any workflow for one construct run across several files or constructs belongs here. |
