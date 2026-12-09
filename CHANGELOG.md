# Changelog

What each version of SnappieSnap added and fixed, newest first.

Versions are numbered 0.x.y. A version that adds features raises x. A version that only fixes things raises y. Each entry lists **Added** (new features) and **Fixed** (things that were broken or didn't work) separately.

## 0.58.0 (2026-12-09)

### Added

- **A gene by name, from NCBI.** *Gene* in the toolbar asks for a gene the way you would say it — `STXBP1`, human — and shows what the name matches before anything is downloaded: each candidate's description, where it sits on which chromosome, how long it is, how many exons it has and how many bases would be fetched. Open one and the annotated stretch of the chromosome arrives as a new document: the gene, every splice variant as its own `mRNA` with its exons, the proteins, the regulatory features, and the flanks (2000 bases either side by default) so a promoter and the untranslated ends come too. STXBP1, for instance, opens as 88,118 bases with 12 transcripts across 237 exons.
- **The introns too, marked as ours.** A GenBank record spells out exons, not introns, so SnappieSnap derives them from the gaps between a transcript's exons and names them after it (`NM_001374307.2 intron 8`). Every derived intron says on itself that we worked it out and NCBI did not annotate it. By default they come from the transcript with the most exons, because one readable set beats twelve overlapping ones; you can ask for every transcript's, or for none.
- **What came from where is kept with the document**: the accession, the exact span, the strand and the flank are written into the notes, so the file still says where it came from months later.
- **Polite and private by default.** Nothing is downloaded until you ask; requests carry the query and nothing else — no name, no address, no identifier — and are paced to the three a second NCBI asks of unregistered clients, with one retry when a burst is refused. A gene that would be longer than 5 Mb is refused rather than quietly started.
- **Also available headless** as the `gene_search` and `gene_open` commands, over MCP and the control channel like every other command.
- **A menu bar, with every command in it.** Above the document tabs there is now a menu bar: File, Edit, Sequence, Actions, Features, Primers, Experiments, View and Help. It is not a second list of features kept by hand — it is built from the command registry, so every command that names a menu path is in it with that command's own label, keyboard shortcut and description (hover an entry to read what it does), and a command added later appears in it by itself. Choosing an entry runs exactly the command an agent would run over MCP; nothing in the bar can do something the protocol can't.
- **An entry that needs something leads somewhere that can give it.** A command with a panel of its own opens that panel: guide design and off-targets in the CRISPR tab, primer design and screening in Primers, feature detection and the libraries in Features, the two alignments in Align, the notes in Notes, and both gene entries in the Gene window. The cloning commands start a cloning experiment with their technique already chosen. Everything else that needs input asks for it in a dialog built from the command's own parameter schema — a field per parameter, with the parameter's description beside it and the current selection filled into a range — and everything that needs nothing runs at once. An entry that needs an open document, or something to undo, is greyed out until there is one.
- **File** holds New, Open…, Save, Close, Rename…, the two NCBI gene entries and Open Experiment…; **Experiments** holds Simulate Gel, Cloning and Check Reads beside the CRISPR commands; **View** switches view, turns the map layers and the file sidebar on and off and opens Preferences; **Help** has Check for Updates and About SnappieSnap, which says what this build is and that SnappieSnap is an independent project, not affiliated with SnapGene or Dotmatics.
- Nothing changes for agents: `engine.execute` runs a command with its defaults and never opens a dialog. Only menu and toolbar invocation does.

## 0.57.0 (2026-12-09)

### Added

- **CFD off-target scoring, with the weights you bring.** CFD (Doench et al. 2016) is the number most guide-design tools print beside a mismatch count, but it is not an equation: it is a table of measured activities that comes with the paper, and the copy that circulates with other tools has no licence beside it. SnappieSnap therefore ships no CFD weights at all. *Install CFD matrix…* in the CRISPR tab's off-target block takes the table from your own copy, in the naming the paper uses (`rU:dG,13`), from a file or pasted text, and keeps it on this machine only. Off-target reports then carry a CFD score per hit and a CFD specificity for the guide, and every one of them names the matrix it used.
- **A partial table is used for what it covers.** The reply to an install says how much of a complete table is there — 12 substitutions at each of the 20 spacer positions, plus 16 PAM dinucleotides — and names what is missing. A hit whose weight the table lacks is reported without a CFD number, with the key named, rather than having 1.0 stand in for a measurement that isn't there; and there is no guide-level CFD specificity unless every off-target found could be scored, because a partial sum flatters a guide.
- **Nothing is implied by its absence.** Without a matrix, every off-target report says CFD was not computed and why, so a blank column is never read as a clean result. Mismatch counts, mismatch positions and MIT/Hsu scores need no dataset and are reported either way. The guide-level CFD aggregate is `100/(1 + Σ CFD)`, the form SnappieSnap already uses for MIT/Hsu: the paper publishes per-site weights and no aggregate, and the report says so.
- **Also available headless** as `crispr_cfd_install`, `crispr_cfd_status` and `crispr_cfd_remove`, with `cfd` on every off-target hit and `cfd_specificity` on the report.

## 0.56.0 (2026-12-08)

### Added

- **Guides are folded as RNA, because a guide is RNA.** The free energy of a spacer folding on itself was computed with DNA parameters and labelled as an approximation. It now uses RNA nearest-neighbour parameters (Xia et al. 1998 for the helix, Mathews et al. 2004 for the loop), which means G pairs with U as it really does and an RNA stem is rated as stable as it really is. The threshold a spacer is flagged against is a screening cutoff of ours, not a published one, and says so.
- **Off-target search finds bulges.** Cas9 also cuts sites that differ from the guide by a single inserted or deleted base, not just by substitutions (Lin et al. 2014). Tick *and bulges* in the off-target block and the search also finds sites one base longer than the spacer (an extra base in the DNA) and one base shorter (a base of the guide looping out), with their own mismatch budget beside them. Each hit says which strand carries the looped-out base and where it sits. A bulged hit carries no MIT/Hsu score: those weights are for substitutions, and stretching them to a gapped alignment would invent a number.
- **Cas13: knock a transcript down.** Three type VI nucleases — LwaCas13a, PspCas13b and RfxCas13d (CasRx) — join the table. They bind and cut RNA, so they leave the construct alone, and the new *Knock a transcript down* block in the CRISPR tab designs guides against a message: there is no PAM, so every window along it is a candidate, ranked by GC, by runs that a U6 cassette would stop at, and by how hard the spacer and the target window fold. You say which strand is the message; nothing guesses it.
- **What Cas13 is not told to do is written down beside the answer**: no flanking-site preference is applied (the reported ones disagree between sources), no cut position is claimed, no direct repeat sequence is supplied, and neither knockdown efficiency nor collateral activity is modelled. A type VI nuclease is refused where DNA guides, breaks, repairs and base or prime edits are designed, rather than quietly producing a break that does not happen.
- **Also available headless** as the `crispr_rna_guides` command, with `bulges` and `bulge_mismatches` on `crispr_offtargets`, and `targets_rna`, `pam_required` and `pam_text` on every row `crispr_nucleases` lists.

## 0.55.0 (2026-12-08)

### Added

- **A guide index: search one genome again and again without reading it again.** Off-target searches against a FASTA or GenBank file spend most of their time reading the file and finding the PAMs, and that work is the same every time. Build Guide Index, beside the new file field in the CRISPR tab's off-target block, does it once; after that a search of that file goes through the index by itself. On a 5 Mb sequence a search drops from about 77 ms to about 0.5 ms, with the index built in under a tenth of a second and read back in a hundredth.
- **It finds exactly what a scan finds.** Candidates are narrowed by the PAM-proximal seed but never required to match it: the search visits every seed within its mismatch budget, so an off-target with a mismatch in the seed — the one the usual trick silently loses — is found like any other. The report says it went through an index, what that index was built from and when.
- **It knows when it is out of date.** An index is used only while the file it was built from is unchanged, byte for byte; after that the file is scanned and the report says why. Indexes are kept in the app's data folder, listed by Guide Indexes, and deleted by Delete Guide Index. Nothing is downloaded: the file is one you already have.
- **Also available headless** as the `crispr_index_build`, `crispr_indexes` and `crispr_index_remove` commands, with `crispr_offtargets` taking `index` to require or refuse one.

## 0.54.0 (2026-12-08)

### Added

- **Screening digest: cut the band when its size says nothing.** A single-base edit gives a band the same length in every clone, so the gel cannot read it. The new Cut the band button, beside each pair in the Screen clones block, searches for a restriction enzyme whose digest of that band tells the clones apart, and shows the lanes you will see: this clone 502 bp uncut, the parent 351 + 151 bp.
- **The site the edit itself changed comes first.** A suggestion that cuts the templates a different number of times is marked as reading a changed site and sorted above the rest: that read-out holds whatever the band's length, unlike one that depends only on the sizes. An uncut lane is also what a failed digest looks like, and the suggestion says so rather than leaving it to be found out at the bench.
- **Only enzymes you can run.** The search uses the same enzyme pool as Diagnostic Digest: every commercially available enzyme, a list of your own, or an enzyme set of the lab's, so nothing is suggested that the freezer hasn't got.
- **Also available headless** as the `screening_digest` command, for MCP and the control channel.

## 0.53.0 (2026-12-08)

### Added

- **Screening primers: the PCR that tells an edited clone from an unedited one.** Select the stretch that changed — a knock-in cassette, a CRISPR indel, a prime edit, a ligation junction — and the new Screen clones block in the Primers tab designs a band across it, with both primers clear of the change by a margin you set, so the band covers the new sequence and can be sequenced over it.
- **The band is checked, not assumed.** The pair is run, in simulation and with the same code as the PCR tool, against every other template that will be in the tube: the construct before the edit and the donor plasmid, each picked from an open tab. The table then reads like the gel you will run — this clone 666 bp, parent 466 bp, donor no band. The usual advice is to put one primer outside the homology arm; running the PCR on the donor **is** that check, so a pair that would amplify the donor is found rather than hoped against.
- **A pair that proves nothing is said to prove nothing.** One that amplifies the donor, gives more than one band, or gives a band the same size as the unedited construct is reported with the reason and sorted below the pairs that work. A single-base change never alters the band size, and the report says so and asks for sequencing instead of pretending a gel could see it. With no other template given at all, the notes say the band was checked against nothing.
- **Two junctions when one band won't do.** A cassette too long to sit inside one amplicon is screened at each end instead, which is how the two junctions of an insert are checked at the bench anyway.
- **Also available headless** as the `screening_primers` command, for MCP and the control channel, with the templates given as open document ids.

## 0.52.0 (2026-12-08)

### Added

- **Prime editing: write a short new sequence in, with no break and no donor.** A prime editor is a Cas9 nickase fused to a reverse transcriptase, guided by a pegRNA. Say what you want — where, how many bases to replace, what to put there — and the pegRNA comes back: the primer binding site that pairs with the 3' end the nick frees, the reverse transcriptase template the polymerase copies, the 3' extension to append to your scaffold, and the new flap written out so the product can be read straight off. Any small substitution, insertion, deletion or replacement is the same shape. The product opens as a new construct with the edit in its construction history.
- **The design is checked, not fudged.** An edit behind the nick is refused, naming the problem, because the polymerase writes only away from the nick. A template that would run off the end of a linear molecule is refused. The two design rules from the paper are reported as warnings: a primer binding site pairing with a stretch outside 40-60% GC, and a 3' extension whose first base is C. If the product still carries the spacer and its PAM, the panel says so, because the editor can come back and nick it again.
- **Second-nick guides come with it.** PE3 guides on the unedited strand 40-90 bases downstream, and PE3b guides whose spacer exists only once the edit is in — found by searching the product and keeping only spacers the starting construct doesn't carry, so they cannot nick before the edit is made. Each one reports where it nicks and how far that is from the pegRNA's own nick.
- **Either strand, either topology, one code path.** The geometry is worked out along the strand that is actually edited, so a guide on the bottom strand of a circular plasmid whose edit crosses the origin gives exactly the pegRNA a guide on the top strand of the same sequence would.
- **What is not modelled is said, not left to be assumed.** Editing efficiency, flap equilibration, mismatch repair, indel by-products and pegRNA structure are not predicted; the product is the intended one. The PE3 40-90 window is quoted from the prime editing patent literature rather than from Anzalone et al. 2019 itself, and the note says so. As elsewhere, the constant scaffold is not supplied: use the one your vector or supplier specifies.

## 0.51.1 (2026-12-07)

### Fixed

- **A restriction site's hover card stays readable when many enzymes cut the same way.** Some sites are cut identically by a long list of enzymes — with a REBASE set loaded, ClaI has dozens — and that list used to run across the overhang text. The card is now titled with the one enzyme name, and the others follow on their own wrapped line, six at most, with "and N more" for the rest.

### Added

- **Blunt and sticky ends have their own colours.** The kind of end an enzyme leaves — blunt, a 5' overhang or a 3' overhang — now has a distinct colour in both themes, on the site hover card and in the Ends column of the digest's fragment table, so a blunt digest is told apart from a sticky-ended one without reading the words.

## 0.51.0 (2026-12-07)

### Added

- **Change a single base, without a break.** A base editor is a Cas9 nickase fused to a deaminase: the guide opens an R-loop and the deaminase acts on the displaced strand over a short window, turning C into T (BE3) or A into G (ABE7.10). No break, no indel, no donor. The product opens as a new construct the same length as the original, with every feature exactly where it was and the edit in its construction history.
- **Every bystander is shown.** An editor cannot be aimed at one base inside its window: *every* target base in there changes, and the extra ones are the usual reason a base edit gives the wrong protein. The panel lists all of them, and for each one the codon and amino acid it would make in any coding feature it falls in — so a C→T that turns a glutamine into a stop codon says exactly that. Name the base you wanted and the rest are marked bystanders.
- **Two editors with checked windows**, each carrying the paper its window comes from: BE3 at protospacer positions 4–8 (Komor et al. 2016) and ABE7.10 at 4–7 (Gaudelli et al. 2017), counted from the PAM-distal end of the spacer. For an editor with a different window, name the nearest and give your own; the report always says which window it used.
- **The window is a stated range, not a prediction.** Editing falls off towards the edges, varies with sequence and cell type, and a base just outside is sometimes edited too. Efficiency, indels from the nick and off-target deamination are not modelled, and the report says so rather than letting their absence read as a clean result.

## 0.50.0 (2026-12-07)

### Added

- **See what end joining will probably leave before you order the oligos.** When a break is resected, two identical short stretches flanking it can anneal and the DNA between them is lost — which is why clones from one guide so often carry the *same* deletion. The new panel lists each predicted deletion with its microhomology, how much is lost, how long the product would be, and whether the reading frame shifts. For a knockout that last column is the whole question, and `frameshift_share` answers it for the guide as a whole.
- **Carry a predicted deletion through into a product.** Press Simulate on any row (or use `crispr_edit` with a repair of kind `mmej`) and the construct opens as a new document with the deletion applied and the edit in its construction history, just like any other repair.
- **One annealing event, one row.** Sliding both copies of a repeat a base towards the break describes the same event and gives an identical product; only the longest member of each is listed, so the table shows the handful of real outcomes instead of dozens of restatements of them.
- **No efficiency score is invented.** The published scoring equation could not be checked against its source, and a number made up here would be read as a prediction of which deletion you will get. The rows are ranked by what the mechanism itself says matters — a longer microhomology, and less resection — and the report says plainly that these are predictions about a repair pathway, not a guarantee.

## 0.49.0 (2026-12-07)

### Added

- **Find where else a guide could cut, in a space you choose.** SnappieSnap ships no genomes and never will, so the search space is always yours to name: this construct, every open tab, or a FASTA or GenBank file you point at — a genome, a transcriptome or a vector set, with every record in it searched under its own name. Every answer prints what was actually searched beside the number, because a specificity measured against one plasmid is not a genome-wide claim.
- **Each hit says what is wrong with it.** Where it is, the protospacer and PAM read on their own strand, how many positions differ from the spacer and *which* ones — counted both from the 5' end and outwards from the PAM — whether any falls in the twelve bases next to the PAM, where Cas9 tolerates a mismatch least, and the features it would cut through. In the CRISPR tab the differing bases are picked out in the protospacer, so you see them without counting.
- **The MIT/Hsu score** (Hsu et al. 2013) for each hit, and an aggregate specificity for the guide, wherever the published weights apply: a 20-base spacer on a nuclease whose PAM sits 3' of the protospacer. Where they don't, the score is left out rather than stretched to fit, and the mismatch count and positions — which depend on no dataset at all — carry the answer. The CFD score is not computed and bulges are not searched; the report says both, so their absence is never read as a clean result.
- **A truncated search gives no specificity.** When the hit list or the space is cut short, the number is withheld instead of flattering the guide with a partial sum.

## 0.48.0 (2026-12-07)

### Added

- **Simulate the cut and its repair, from the CRISPR tab or from a script.** Pick the guides you kept on the construct, pick how the break is repaired, and get the product as a new document with the edit written into its construction history. A circular plasmid cut once comes back linear; cut twice, the piece between the breaks comes out. The fragments are the same kind the restriction tools produce, with their ends and overhangs, so a Cas12a break really does leave a 5-base 5' overhang.
- **Four repair outcomes.** *Rejoined cleanly* puts the ends back as they were. *Indel* deletes a few bases either side of the break and can add some, which is what non-homologous end joining usually does. *Cut out the piece between two breaks* drops the stretch two guides bracket. *Knock in a donor* finds the homology arms in another open document, checks they match in exactly one place each, and replaces the span between them with what the donor carries; the knocked-in stretch is annotated in the product.
- **Paired nickases make one break.** Two guides that nick opposite strands within 100 bases are treated as the single staggered break they are in the lab, with the overhang that leaves; a nick with no partner is reported and leaves the molecule whole.
- **The re-cut check.** After the edit, every guide is tried against the product and any place it would still cut is reported, which is the usual reason a knock-in doesn't stick.
- **Every refusal says why**, in words you can act on: the arms matched in more than one place, the break is outside the stretch the donor covers, an arm is shorter than you asked for, two breaks are needed to cut a piece out.

## 0.47.0 (2026-12-07)

### Added

- **Design guide RNAs for CRISPR work, in a new CRISPR tab.** Pick a nuclease, pick a region (or the whole construct) and get the possible guides, best first: the spacer to order, its PAM, which strand it is on, where each strand is cut and what overhang that leaves, the GC content, the features it falls in, and a score out of 100 with the rules it breaks written out in words. The score is sequence-based only and says so: it makes no claim about chromatin, expression or delivery.
- **Eleven nucleases to design against**, each with the published reference its PAM, spacer length and cut position come from: SpCas9, SpCas9-NG, SpRY, SaCas9, NmeCas9, CjCas9, AsCas12a and LbCas12a, the SpCas9 D10A and H840A nickases, and dSpCas9. Cas12a's 5' PAM, its staggered cut and its 5-base 5' overhang are handled like any other, and so are guides whose protospacer runs across the origin of a plasmid.
- **Keep a guide on the construct as a named feature.** The name starts with `gr` and carries the feature it targets (`grEGFP`) or the position it cuts at (`gr1247`), and it is yours to change in the Features tab like any other feature. Because a guide is an ordinary feature it is drawn on the map and in the sequence view, travels into GenBank, EMBL and `.dna` files, and follows later edits to the sequence.
- **The two oligos to order** for each guide, with the overhangs of the usual U6 guide vectors, and a G added at the 5' end where the spacer hasn't got one (and a note saying so). Copy them straight from the panel.
- **Guides over MCP and the control channel**: `crispr_nucleases`, `crispr_guides`, `crispr_add_guide` and `crispr_guide_oligos`.

## 0.46.0 (2026-11-30)

### Added

- **Closing SnappieSnap with unsaved work asks first: Save, Discard or Cancel.** It lists the constructs and experiments that would be lost. Save writes each to its own file and asks where to put the ones that have none. If a save fails or you cancel it, the window stays open. On a Mac, Cmd+Q and Quit in the menu ask too. Quitting from the Dock or by logging out can't be stopped, so there you can only save or discard. A Cloning experiment's setup has no file to be saved in, so it isn't asked about.
- **`ui.close` on the control channel** closes the window and says what to do with unsaved work. It refuses by default and never opens a dialog. `ui.state` lists what is unsaved.

## 0.45.1 (2026-11-30)

### Fixed

- **Closing the window on a Mac with a Touch Bar no longer ends in a crash report.** macOS said SnappieSnap quit unexpectedly, because of a clash between its Touch Bar support and the accessibility support as the window closed. A setting changed, or an edit recorded with `--record`, in the very last moment before closing is now written too.

## 0.45.0 (2026-11-27)

### Added

- **SnappieSnap tells you when a new version is out.** The installed app looks once, when it starts, at SnappieSnap's GitHub releases page, and nowhere else. If a newer version is there, a small **Update** button appears in the toolbar. It offers the download for your computer (on Linux, the release page, so you can choose the .deb or the .rpm) and the release notes, both opened in your browser. Nothing is installed for you: install the new version the same way you installed this one. Nothing about you is sent, and Preferences > General can turn the check off.

## 0.44.0 (2026-11-27)

### Added

- **The reference sequence in Align with is in bold**, so the construct everything is aligned to stands out from the reads under it. The bases in the pane use the same monospaced font and size as the sequence view above, letter for letter on the same columns.
- **Sequence font size in Preferences** (DNA): 9 to 24 points, 13 by default. It sizes the residues in the sequence view and in the Align with pane together, so the reads stay lined up under the sequence at any size.

### Fixed

- **Differing bases in Align with are easy to read again.** They were red letters on a red box; the red box stays, and the letter is now in the normal text colour (black in the light theme, white in the dark theme).

## 0.43.0 (2026-11-27)

### Added

- **The reads in Align with move with the sequence.** The aligned reads are drawn on the same columns as the one-line sequence above them, so every base of a read sits right under the construct's, and scrolling either one moves both. One navigator along the bottom serves both: it shows the construct's features, where each read lies with its differences marked, and the stretch in view; click or drag it to move there.
- Opening Align with puts the sequence on one line, as the reads need; turning one-line view off closes Align with.

### Fixed

- **The Align with pane no longer drifts.** At some zoom levels (such as a zoomed browser) the pane under the sequence slid down a little with every redraw. The view is now split in fixed halves, sequence above and reads below; only sideways scrolling moves them. When many reads are ticked, their traces get shorter to fit.

## 0.42.1 (2026-11-26)

### Fixed

- **A primer with one mismatch is shown where it binds.** A primer carrying a single changed base, such as a point mutation, often wasn't shown at all: the minimum Tm was checked against only the longest perfectly paired stretch, half the primer, which melts too low. A primer that pairs over at least 15 bases (or its whole length) with one mismatch at least 5 bases from its 3' end now always counts, on short and long sequences alike. The changed base steps out of the primer's row, away from the strand, so it stands out at a glance. A mismatch closer to the 3' end still has to meet the minimum Tm, since it hinders extension the most. PCR simulation still uses only perfectly paired sites by default; when it includes weaker sites, it now primes from these too, as in mutagenesis PCR.

## 0.42.0 (2026-11-26)

### Added

- **Primers in the sequence view sit on their own strand, as outlined arrows.** A forward primer is now drawn just above the top strand and a reverse primer just below the bottom strand, instead of in rows under the features. Each one is outlined (not filled, so it stands apart from the features) with the arrowhead at its 3' end, showing the way it extends. A base that doesn't pair still steps out of the row, now away from the strand, with the outline stepping around it. Restriction site names move up to make room above the forward primers.

## 0.41.1 (2026-11-26)

### Fixed

- **Feature names fit inside their arrows in the sequence view.** The feature bars were so thin that their names were squeezed against the edges. The bars are now taller, so a name has room inside its arrow.

## 0.41.0 (2026-11-26)

### Added

- **A navigator under the one-line sequence view.** When the sequence runs along one line, a strip along the bottom of the view shows the whole molecule: every feature as a bar in the same colour as in the sequence, your selection, and a box marking the stretch on screen. Click or drag in it to move the view there, and hover over it to see the position and the names of the features under the pointer. It shows the construct only; sequences aligned in the Align with pane are left out.

## 0.40.2 (2026-11-26)

### Fixed

- **The Align with pane no longer creeps up over the sequence.** Every time the mouse moved, the pane under the sequence grew a little taller, until it pushed the sequence view above it out of sight. It now keeps the height you give it.

## 0.40.1 (2026-11-26)

### Fixed

- **On Windows, `SNAPPIESNAP_DATA` and `SNAPPIESNAP_SETTINGS` were ignored when set to a path starting with `/`** (such as `/data/snappiesnap`), and SnappieSnap quietly used its usual folder in `%APPDATA%` instead. Such a path is rooted, not relative, and is now honoured as the documentation says.

## 0.40.0 (2026-11-25)

### Added

- **Check for updates now works.** The button in Preferences asks the project's release page for the newest version and says whether you are up to date, instead of reporting that no release has been published. Nothing is checked automatically, and nothing about you is ever sent.

## 0.39.0 (2026-11-25)

### Added

- **Align reads under the sequence.** The sequence view has an **Align with** panel (the new button under the layer toggles, or *Align reads under the sequence…* in the Align tab). List the reads and sequences to align there: add them with **Add files…**, pick one already open with **From a tab**, or drop files on the panel (traces dropped anywhere on the sequence view while it is open land there too). Reads stored in the `.dna` file are listed by themselves. Tick, untick and reorder them with **Up** and **Down**.
- **The whole alignment under the sequence**, in a pane you can make taller or shorter: the construct, then every ticked read in the list's order with its mismatches boxed, poor calls faint, its strand, its length, the part that aligned and its counts of mismatches and gaps.
- **Each read's trace under its own bases.** The chromatogram is stretched column by column, so every peak sits under the base it was called as — reverse reads drawn as the top strand reads them. Click a read's name to fold its trace away and keep one line of bases.
- **A navigator for the whole construct** at the bottom: where each read lies, its differences, and the stretch in view. Click or drag it to move there; swipe sideways or Shift-scroll in the pane to scroll along.
- Clicking a column selects that base in the sequence above, and a selection made above brings the alignment to it.

## 0.38.0 (2026-11-17)

### Fixed

- **A primer with changes designed into it is no longer cut short.** A repair or mutagenesis oligo carries the very differences it is meant to make, and the binding rule used to stop at the first one and report everything beyond it as a 5' tail that hangs free. A 100-base repair oligo carrying three changes showed only its last 49 bases. It now pairs along its whole length, across any number of single changed bases, as long as its 3' end — the part that decides priming — still pairs cleanly.
- A primer that pairs along its whole length is drawn as its real binding site rather than greyed out as a weak one. PCR is unchanged: polymerase still only extends from a site that pairs exactly, so no new products are invented.

### Added

- **A base that doesn't pair steps up out of the row**, with the row stepping around it, so a primer still reads as one piece and its changes stand out where they are.

## 0.37.0 (2026-11-17)

### Added

- **The sequence on one line.** The sequence view can run the whole molecule along a single line that scrolls sideways instead of wrapping it into rows (the ↔ button beside the other layer toggles). A ruler of positions runs along the top, and the row labels stay against the left edge as the residues scroll past. For following a feature, a primer or a read along the sequence, nothing wraps out from under you.
- **The read check's alignment has the same choice** — tick **One line** above it, and the construct and every read run along together.
- Only the residues in view are drawn, so one line of a 40 kb molecule costs no more than one line of a plasmid.
- **A selection that lands off screen brings itself into view.** Go to, Find, and commands an agent runs now scroll the sequence view to what they selected; a selection made with the pointer is on screen already, so the view stays where you put it.

## 0.36.0 (2026-11-16)

### Added

- **Reads can be tabs.** Check Reads lists the constructs and traces already open in tabs, to tick as reads beside any files. A trace dropped on the page or opened to look at its chromatogram can be checked straight away, and its own trace still shows under the differences it covers.
- **The Align tab puts the alignment beside the inputs** on a wide page, instead of squeezing it under them with the rest of the page empty — the same layout Check Reads got, for both To this sequence and Multiple.
- **Alignments use the width they are given** everywhere they are written out: a block is as many residues as there is room for rather than always 60, so there is less to scroll through on a wide window.

### Fixed

- **Add read files… did nothing in the web version**, which left no way to add a read at all and no way past the first step. It now opens the browser's file picker and takes several traces at once.

## 0.35.0 (2026-11-16)

### Added

- **Check Reads puts the alignment in a column of its own.** On a wide page the summary — how the reads cover the construct, how each one lies, and every difference — stays on the left, and the reads themselves are written out on the right, with the chromatograms of the chosen difference under them. The page's width is used instead of squeezing the alignment under everything else. A narrow window still stacks them.
- **The alignment uses the width it is given**, fitting as many columns to a block as there is room for (90 instead of 60 on a wide page), so fewer blocks to scroll through.

## 0.34.0 (2026-11-16)

### Added

- **Align a sequence that is already open.** Both alignments now take their sequences from the other open tabs: **To this sequence** has a **From a tab** choice beside From a file and Paste, and **Multiple** lists the other tabs to tick. No saving, copying or pasting to align two constructs you already have in front of you.
- **Load alignment files with a picker.** **Multiple** has an **Add files…** button that takes several files at once, and the pairwise alignment has **Choose…** for one. The files you load are listed beside any from the open folder.
- This matters most in the browser, where a page is given no folder to browse: until now the only way to align a file there was to open it, copy it and paste it in, one at a time.
- Agents get the same: `align_to_reference` takes a `document` (an open tab's id) in place of `file` or `residues`, and `align_sequences` takes `documents`.

## 0.33.0 (2026-11-16)

### Added

- **Check Reads lays the reads out under the construct**, column by column in blocks of 60, each read's bases written as they pair with the construct's top strand, so several reads of the same stretch can be read down the page. A base that differs from the construct stands out, and so does a gap where a read is missing one; extra bases in a read are marked on the join rather than pushing the other reads out of step.
- **A poor call is drawn faint.** Anything called below Q20 is dimmed, so the noise that survives trimming near a read's ends looks like noise and a well-called difference in the middle stands clear of it.
- **Everything points at the same difference.** Clicking a column of the alignment, a tick on the coverage map, or a row of the difference list picks that difference everywhere: the alignment moves to its block, the column is marked, and the chromatograms of every read covering it appear below.
- Only the stretch the reads actually lie on is drawn, so reads of one small region of a long construct don't leave screens of empty columns to scroll through.
- Agents get the same layout: `check_reads` takes `rows`, and each placed read then carries a `row` against the construct, a `row_quality` beside it, and `row_insertions` for the columns it has extra bases before.

## 0.32.0 (2026-11-16)

### Added

- **The product step shows the plan as well**, under the product's map, so the same picture of the reaction runs through every step: the vector it started from, the piece that went in, and the product as a circle whose black and red arcs are the backbone and the insert in their real proportion.
- **The plan warns you when something is open to doubt.** If both ends of the piece take the same cut it can go in either way round, so the plan says to expect both orientations and screen for the one you want. If the ends don't match the backbone at all, it says that before you run anything. And if the enzymes cut the vector into more than two pieces, it says the reaction keeps the largest, so you can check that is the backbone you meant.

## 0.31.0 (2026-11-16)

### Added

- **The plan under each cloning step now draws the pieces the step actually makes.** A plasmid is a circle; cutting it with two enzymes leaves a circle with a gap, with the small piece taken out drawn in that gap, between the two cut ends and to the same scale. A single cut simply breaks the circle open. A linear insert cut at both ends keeps its middle, with the flanks it loses shown greyed and set apart. The sizes come from the digest itself, so they are the pieces the reaction will really produce, and each one says how many base pairs it is.

## 0.30.0 (2026-11-16)

### Added

- **Point at an enzyme's name in the sequence view to see where it cuts.** Its cut through both strands is drawn as a thick line in a highlight colour, and its name turns the same colour, so it's easy to tell which cut belongs to which name when several sit close together. This works in document tabs and in the Cloning experiment's sequence view.

## 0.29.0 (2026-11-16)

### Added

- **Double-click an enzyme's name in the sequence view to add it to the cut list** in the Cloning experiment, just as on the map. In a document tab a double-click on an enzyme does nothing new.

### Fixed

- **A CDS's translation could be hard or impossible to read in the sequence view**, because the amino acids were drawn inside the feature's arrow, where its colour and its name covered them. Each translation now has a row of its own directly above its feature, in the text colour, and the features come straight under the two strands with the reading frames below them.

## 0.28.0 (2026-11-13)

### Added

- **Each cloning step shows its construct the way a document tab does.** The layer toggles are down the left edge, the Map / Sequence switch, the map's zoom (−, %, +, Fit, with pinch and drag) and the Auto / Circular / Linear choice are above it, and the sequence view shows the reading frames and genetic code you have chosen. The only difference is that it is read-only: you can look, select and copy, but a construct is changed in its own tab.
- **Pick from the construct instead of typing.** Double-click an enzyme to add it to that side's cut list, or a primer to put it in the forward or reverse field — by the strand it binds, since a pair is one primer on each strand, and choosing one sets the side to *as a PCR product*. Clicking a feature selects it, as in a document tab. The **Add…** list and the fields are still there for typing.

## 0.27.0 (2026-11-13)

### Added

- **Every enzyme that cuts the construct is on the map in the Cloning experiment**, not a shortlist, and the ones you have named for the step are drawn larger and in the accent colour. They also keep their labels when the map runs out of room, so the enzymes the step is about can't be crowded out by the others.
- **Double-click an enzyme on the map to add it to the cut list.** The **Add…** list is still there; this is the quicker way to pick from what the construct actually offers. Naming the same enzyme twice doesn't double it up.

### Fixed

- **The Back and Continue buttons stayed below the window** on a large display: the two columns took the full height and pushed the step's buttons off the bottom. They now keep their room.
- **ORFs and primer binding sites didn't show in the Cloning experiment.** The toggles were there from 0.26.0 but nothing was behind them: the pane passed empty lists. It now finds both for the construct it is showing.

## 0.26.1 (2026-11-13)

### Fixed

- **Selecting and copying work in the Cloning experiment's sequence view.** The pane is read-only, but it was refusing everything: a selection is now kept (per construct, since a range means nothing in another molecule) and Copy, Copy as FASTA and Copy reverse complement put the same text on the clipboard that the Copy command does. Only changes — typing, cut, paste — are refused, and the note now says what does work.
- **The plan shows only the step you are on.** It was drawing the whole reaction at every step; that picture belongs to the last one. Step 2 shows the vector and what cutting it gives, step 3 the piece that goes in and how it is prepared, and the product step the whole reaction as before. Row names widen their column instead of running over the drawing.

## 0.26.0 (2026-11-13)

### Added

- **The Cloning experiment shows a construct the way a document tab does.** Every step now has **Map** / **Sequence** buttons and the same layer toggles — features, restriction sites, primer binding sites, ORFs and the ruler — so you can read the sequence of the vector or the insert, with its features and cut sites, without leaving the experiment. The toggles are the ones the document views use, so a layer means the same thing wherever you switch it on.
- **The product step gets the same treatment**: the full width of the window, the view switch, the layers and the enzymes that cut the product, instead of the small fixed map it had.
- **The plan says whether each piece is circular or linear.** The vector, what goes into it and the product each carry the word at the end of their row, and a circular piece is drawn with its ends joined. A construct that hasn't been read yet says nothing either way rather than guessing.

## 0.25.0 (2026-11-13)

### Added

- **The Cloning experiment is laid out like the gel experiment.** The choices sit in a column on the left (a third of the window) and the construct fills the rest, so the map is big enough to work from. **The enzymes are drawn on it**: the ones you typed in the fields, or — before you have typed any — the unique cutters you are most likely to own, up to twelve of them, so the map helps you choose instead of burying you in labels.
- **A plan under the map** shows what the reaction will do: the vector as a black line, everything going into it in red, drawn to scale from the real lengths, with the ends named by the enzymes that make them and the product closing into a circle. It follows the technique: Gateway names att sites rather than enzymes, mutagenesis has no insert row, and an assembly's extra parts each get their own piece. A construct that hasn't been read yet is drawn as an outline rather than at a made-up size.

## 0.24.0 (2026-11-13)

### Added

- **Build your own enzyme set inside the app.** Tick enzymes in the Enzymes tab, give the set a name and press **Save as set** — no file, no dialog, so it works in the **browser** as well as on the desktop. **Tick all** fills the ticks from whatever the table is showing, so an existing set is edited by listing it, changing the ticks and saving it under the same name (the button says **Replace set**, and names the set it would replace). The new set becomes the one the map and the sequence view draw from.
- **The browser can import an enzyme set file too**, through its own file picker (**Import a set…** in the Enzymes tab). Sets made or imported in the browser last for the visit — a web page cannot write files that outlive it — and the tab says so.
- An enzyme your set names that the database doesn't have is kept in the set and reported rather than dropped, so a lab that owns a discontinued or unusual enzyme can still name it; downloading REBASE makes it usable.

### Fixed

- The Enzymes tab no longer says "587 enzymes (587 commercially available)": the built-in set is every enzyme a supplier sells, so it now reads "all sold by a supplier". The count still appears for REBASE, which holds research enzymes nobody sells.

## 0.23.0 (2026-11-13)

### Added

- **A cloning experiment you can run with nothing of your own open.** The Cloning experiment's first step has a **Try it with the sample constructs** button: it opens pSample and demoInsert and fills in a restriction clone with EcoRI and BamHI, so you can step through the vector, the insert and the product and open a real construct. This is the whole of a first try in the **web version**, where a browser page has no files to choose from.
- **pSample has a polylinker.** The sample plasmid gained a 38 bp polylinker with six enzymes that cut it exactly once — EcoRI, BamHI, SalI, XhoI, NotI and PstI — written over a stretch that held nothing, so the plasmid is still 3,200 bp and every feature is where it was. The new **demoInsert** is a 762 bp fragment with EcoRI and BamHI ends that drops into it, giving a 3,950 bp product with the insert in the polylinker and every original feature carried over.
- `sample_open` opens the samples for agents and scripts too (`which`: `plasmid`, `insert` or `cloning`). Like every other command, it refuses to replace unsaved work unless asked.

## 0.22.0 (2026-11-13)

### Added

- **The built-in enzymes now cover everything a supplier sells.** The set grew from 260 to 587: the rule was "sold by at least two suppliers", which quietly dropped the single-supplier catalogue names labs actually buy, so an imported enzyme set lost them unless REBASE had been downloaded. Of the 84 enzymes in a real lab's set, 83 now resolve straight away (the one left, BlnI, is a name REBASE lists with no supplier at all; AvrII and XmaJI are the sold names for its site). Names such as MscI, HindII, MunI, KspI, AflIII, BsiWI, SexAI, XcmI and Hpy188III are built in.
- **One name per site on maps.** Where several enzymes cut a site the same way, the map and the sequence view now label it with a single name — the one your own enzyme set uses, otherwise the one most suppliers sell — and the hover card lists the other names. Labels stay short as the enzyme set grows, and they speak your lab's vocabulary.

## 0.21.0 (2026-11-13)

### Added

- **Clone from the constructs you have open.** Every step of the Cloning experiment can take a construct straight from an open tab, listed under **Open now** in its picker above the files of the open folder. This is what the **web version** needs: a browser gives the page no file paths, so until now the Cloning experiment had nothing to choose from there and could not be used at all. It also means a construct you have just edited, or a product of an earlier reaction, is cloned as it now stands, without saving it first; edit it in its tab and the experiment follows. The commands do the same for agents: `restriction_clone`, `gateway_clone`, `assemble`, `topo_clone` and `mutagenesis` take `vector_document`, `insert_document`, `acceptor_document`, `donor_document`, `template_document` or a part's `document` — an open document's id, from `documents` — instead of a file.

- **The cloning experiment offers the enzymes you have.** Every enzyme field in the Cloning experiment (the vector's and insert's enzymes for restriction cloning, the enzymes a part is cut with for Gibson and In-Fusion, and Golden Gate's Type IIS enzyme) now has an **Add…** list of the enzymes that cut *that* construct, fewest cuts first, with the number of sites. When an enzyme set of your own is chosen, the list holds only what the set has, so the reaction you design is one you can run; without a set, every commercial enzyme is offered and the field says so. Typing is never restricted: an enzyme the set hasn't got is accepted and marked *you'd have to buy or borrow it*, and a name the enzyme database doesn't know is reported before the reaction is run, with a pointer to downloading REBASE.

## 0.20.0 (2026-11-06)

### Added

- **Diagnostic Digest searches the enzymes you have.** An enzyme set of your own is an inventory of the fridge, so when one is chosen the designer searches only it, and every digest it offers is one you can run today. Tick **Include enzymes I haven't got** to search everything: those suggestions are marked *not in your set* and listed after the ones you can run. Enzymes in your set that the enzyme database doesn't know are named, with a pointer to downloading REBASE, instead of quietly dropping out of the search. `diagnostic_digest` takes `set` and `include_out_of_stock`.

## 0.19.0 (2026-11-06)

### Added

- The oligo library imports a whole folder at once. A file holding nothing but a sequence is named after the file, which is how a lab keeps its cloning primers: one file per primer, the name in the file name. Lists and FASTA files in the folder are read too, and anything else there is left alone. The Lab Oligos section has an **Import folder…** button beside **Import oligo list…**, and the status line says how many files were read and how many held no oligos.

## 0.18.1 (2026-11-05)

### Fixed

- Gateway no longer simulates reactions that cannot happen. attB, attL, attR and attP all share the same core, so until now any two constructs carrying att sites could be "recombined" — an entry clone with an expression clone, say — and the result looked convincing. Which kind each site is, is now read from the arms around its core: LR needs an entry clone (attL) and a destination vector (attR), BP an attB insert and a donor vector (attP), and anything else is refused with a message naming what each construct carries and what the reaction needs. Handing the two over the wrong way round says so. Sites whose arms are too unusual to name are still simulated, with a warning that the reaction wasn't checked.

## 0.18.0 (2026-11-05)

### Added

- **Cloning is now an experiment of its own**, in the Experiments menu, built in four steps: the technique (restriction, Gateway LR and BP, Gibson/HiFi, In-Fusion, Golden Gate, TA and TOPO, site-directed mutagenesis), the vector, the insert, and the product. Both constructs are picked from the folder you have open (and its subfolders) or from disk, and each is shown as a map before you go on, so no construct has to be open first. Step 3 runs the reaction as you set it up and says whether the two fit, or what is wrong, before you commit to it. Step 4 shows the product and opens it as a new construct with its construction history. An assembly can take more than two parts, and mutagenesis takes its two primers in step 3 instead of a second construct. This replaces the Cloning tab, which is gone.
- Site-directed mutagenesis can work on a plasmid in a file (`template`), not only on the open document.
- A new `file_info` command reports what a sequence file holds — name, length, topology, how many features and primers, and the molecule itself for a map — without opening it as a document.

## 0.17.0 (2026-11-05)

### Added

- Simulate Gel is now one item in the Experiments menu, covering both kinds of gel. It opens on a new first step that asks what you want to simulate: a gel of several constructs, or a diagnostic digest. The steps after it follow your choice, and you can go back to it from the constructs step without losing the constructs you picked. Diagnostic Digest no longer needs a menu item of its own; Check Reads keeps one, since it runs no gel.

## 0.16.0 (2026-11-05)

### Added

- The eight Gateway recombination sites are detected out of the box: attB1 and attB2, attL1 and attL2, attR1 and attR2, attP1 and attP2. Detect Features now names them in entry clones, donor and destination vectors, and expression clones, with no feature library of your own. Each site is cut from an academic laboratory's vector record, at the place that record's own annotation gives, and an added feature names the record it came from.

## 0.15.1 (2026-11-05)

### Fixed

- In the browser, Preferences → Files and tabs no longer offers a folder panel switch that did nothing. It explains that a web page can't see your folders.

## 0.15.0 (2026-11-05)

### Added

- SnappieSnap runs in the browser. The web version is the same app compiled to WebAssembly: a folder of static files that any web server can host, with nothing to install for users (see docs/web.md).
- Open files with the browser's file picker, or drop them on the page. Everything runs on your computer; files are never uploaded.
- Save downloads the file. Save As, Save Copy without History, experiments and map export ask for a file name and then download it.
- The browser asks before you close or reload the page while something is unsaved.

## 0.14.0 (2026-11-02)

### Added

- The Sequence view writes each primer out base by base against the strand it pairs with: forward primers 5'→3' under the top strand, reverse primers 3'→5' under the bottom one, so every base sits over its partner. Mismatched bases are shown in red, bases that don't pair in lowercase grey, and overlapping primers stack in rows of their own.
- A 5' tail (a restriction site or overlap added to a primer) is shown as a small loop with its length, or written out in full: Preferences > Primers > Sequence view.
- For agents: `ui.set` takes `primer_tails` (`simplified` or `full`).

## 0.13.0 (2026-11-02)

### Added

- Feature detection now also finds copies with inserted or missing bases, not only substituted ones, within the same allowance (2% of a feature's length by default). The Features tab says how each near match differs, and a feature added from it gets a note such as "3 of 861 bases differing (2 inserted, 1 missing)".
- For agents: `detect_features` and `add_detected_features` take `indels` (default true; false for substitutions only) and list `substitutions`, `insertions` and `deletions` for each find.

## 0.12.0 (2026-11-02)

### Added

- Export maps: the Export… button in the Map view saves the whole map as SVG, vector graphics for papers and posters, or as a PNG image at twice the size. The map is saved exactly as shown (layers, enzymes, colours and background) but unzoomed and without the selection; in SVG files the labels stay editable text. Circular maps are saved square, linear maps wide.
- `snappiesnap-cli render file.dna map.svg` saves the map as SVG without opening a window.
- For agents: `ui.export_map`.

## 0.11.0 (2026-11-02)

### Added

- Sequencing reads matched to a construct in SnapGene are now read from its .dna file: traces and plain sequences such as whole-plasmid assemblies. Opening such a file says how many reads it has.
- Check Reads can include these reads ("Include the reads stored with …"); they are used as trimmed in SnapGene. Every read in the results has an Open button that opens it in a tab of its own, traces with their chromatogram in the Trace tab.
- The differences of a read check can be limited to those seen in calls of quality 20 or better, which hides most of the noise at the ends of reads.
- For agents: `matched_reads`, `open_matched_read`, and `check_reads` with `matched`.

## 0.10.1 (2026-11-02)

### Fixed

- The construction history of some .dna files couldn't be shown ("the two lengths in the sequence header differ"). These files store earlier steps that contain unknown bases (N) in a form SnappieSnap didn't read yet; such histories now open, with the N bases in place. Histories that SnappieSnap writes can now hold N bases too.
- Steps that SnapGene keeps hidden in a history, without a sequence of their own, no longer stop the rest of the history from being read.

## 0.10.0 (2026-11-02)

### Added

- Primer sites that match only at the 5' end: where a primer's first bases (15 by default) pair with the sequence but its 3' end doesn't, the primer can anneal but can't be extended. These sites now show on the map and in the sequence view, and their hover card draws the paired 5' part and the unpaired 3' end. Turn them off, or change the number of bases, in Preferences › Primers.
- For agents: `primer_binding` takes `five_prime_on` and `five_prime_matched`, and `primer_sites` marks such sites `five_prime_only`.

## 0.9.0 (2026-11-02)

### Added

- Check Reads (Experiments menu): choose a construct and its sequencing reads (.ab1, .scf, FASTA or GenBank files, or every trace in the folder at once). Each read is trimmed of its poor ends and placed on the construct, on either strand. The results show a map of what the reads cover, with the stretches no read covers in red, and a table of the reads with their strand, place, identity and the part kept.
- Every difference from the construct is listed once for all reads: confirmed (every read covering it shows it, and at least two do), disputed (other reads show the construct's base) or seen in one read, with the quality of each read's call. Click a difference, or its mark on the map, to see the trace of every read covering it, drawn as the construct's top strand reads. The first disputed difference opens by itself.
- Read checks are saved and reopened like other experiments (.sslab); the read files are kept as links, not copies.
- For agents: `check_reads`.

## 0.8.0 (2026-11-02)

### Added

- Diagnostic Digest (Experiments menu): choose the constructs to tell apart, such as a clone and its empty vector, and SnappieSnap suggests restriction enzymes, alone or in pairs, whose digests give clearly different bands on a gel. With one construct it suggests digests whose pattern confirms it. Each suggestion lists the fragment sizes of every construct and what to watch out for (faint small fragments, a buffer for double digests). Use digests every lane and shows the simulated gel.
- Enzymes that cut the same way are listed once, under the most specific recognition site and the name your lab uses (from your enzyme sets) or most suppliers sell; the others are shown on hover.
- Saved experiments remember that they are a diagnostic digest.
- For agents: `diagnostic_digest`.

## 0.7.0 (2026-11-02)

### Added

- Go to a position or range: press Cmd+L (Ctrl+L on Windows and Linux) in the Map or Sequence view, or click Go to… in the status bar, and type a number such as 1200 or a range such as 100-250. On a circular molecule a range like 4000-200 runs across the origin.
- The status bar describes the selection, or the whole molecule when nothing is selected: GC content, the Tm of stretches of 8 to 60 bases (worked out as for primers), and the molecular weight of one strand or of both. Proteins show their mass.
- For agents: `go_to` and `sequence_info`.

### Fixed

- The status bar of a protein gave its length and selection in bp; it now says aa.

## 0.6.1 (2026-11-02)

### Fixed

- Experiment files now end in .sslab ("SnappieSnap lab") instead of .ssexp. The format is unchanged, and .ssexp files saved by 0.6.0 still open.

## 0.6.0 (2026-11-02)

### Added

- Save experiments: an experiment tab has Save and Save As… buttons that write a SnappieSnap experiment file (.ssexp). The file holds the experiment's name, gel settings and lanes with their methods. Each construct is stored as a link to its file and as a copy, so the experiment can be moved or shared.
- Open experiments with Experiments › Open Experiment…, the Open button, the folder panel or by dropping a .ssexp file on the window. Each construct opens from its own file when that file is found and unchanged; otherwise the copy saved in the experiment opens, and the status bar says why. Constructs that are already open are reused.
- The status bar of an experiment tab shows whether it is saved or has unsaved changes.
- The .ssexp format is documented in docs/experiment-format.md, so other software can read and write it.
- For agents: `experiment_save` and `experiment_open`, and in the app `ui.open_experiment` and `ui.save_experiment`.

### Fixed

- The status bar of an experiment tab counted lanes as constructs; it now counts each construct once.

## 0.5.0 (2026-11-02)

### Added

- Sequencing reads: open .ab1 (Applied Biosystems) and .scf files. The read opens in a new Trace tab that shows the four dye signals, each base above its peak, and a bar for each base's quality. Low-quality bases are dimmed, and the poor ends of the read are shaded. Width and Height buttons zoom the trace.
- Select bases by clicking or dragging in the Trace tab; the selection is shared with the Sequence view. Bases you type in are marked with a dot because no peak backs them. Reverse-complementing a read flips its trace.
- Trim ends (Trace tab, or Actions › Trim Low-Quality Ends) deletes the shaded low-quality ends of a read in one undoable step.
- Align to This Sequence trims a read's low-quality ends before aligning it, so a read file can be checked against its construct directly.
- Saving an edited read asks for a new file (.dna, GenBank or FASTA). These keep the sequence but not the chromatogram, and the app says so. An unchanged read saves back to its original file exactly.
- For agents: `trace_info` (read quality, the stretch trimming keeps, and each base's call and signal) and `trace_trim`.

## 0.4.3 (2026-10-30)

### Fixed

- Circular maps: labels no longer run off the top of the map when one side has many of them; in the sample plasmid, "marker" and the enzymes near it were drawn outside the window. Labels now always stay within the map. When there are more than fit, some enzyme labels are left out (feature labels last), and a line at the bottom says how many.
- Circular maps: long labels are no longer cut off at the left and right edges. The map leaves room beside the circle, and a label that still doesn't fit is shortened with "…".

## 0.4.2 (2026-10-30)

### Fixed

- Primer binding rules now depend on the length of the sequence the primer binds to, not on the primer's length: one set of rules for short sequences and one for long sequences such as chromosomes (long from 1,000,000 bp by default). Defaults: short sequences 10 matched bases with an isolated mismatch allowed; long sequences 15 matched bases with no mismatch; at least 40 °C for both.
- "Allow isolated mismatches" now allows one mismatch, not one per 10 bases.
- Rules saved by 0.4.0 or 0.4.1 go back to the defaults once.

## 0.4.1 (2026-10-30)

### Fixed

- Primer binding rules: short and long primers now each have their own matched bases, isolated-mismatch setting and minimum Tm, instead of sharing the mismatch and Tm settings. Rules saved by 0.4.0 go back to the defaults once.

## 0.4.0 (2026-10-30)

### Added

**Primer binding rules (Preferences > Primers)**
- Set how many bases at a primer's 3' end must pair with the template, separately for short and long primers, and from what length a primer counts as long (defaults: 10 bases, and 15 bases from 25 bases on).
- Allow single isolated mismatches: one mismatched base with pairing bases on both sides, at most one per 10 bases and never in the last 3 bases (on by default).
- A minimum Tm for binding sites, on at 40 °C by default. Weak sites whose paired stretch melts lower are no longer shown.
- The rules apply to the map and sequence view, the Primers tab, the lab oligo search, and PCR when it also uses weaker sites. Exact sites over 15 bases or more (or the whole primer) always count. The rules are remembered between sessions.

## 0.3.0 (2026-10-30)

### Added

**Preferences**
- Files and tabs: show the folder panel (moved here from General) and choose its folder.
- DNA: what the map and sequence view show (features, restriction sites, primer binding sites, cut positions, ruler, reading frames), what the ORF layer shows, and the genetic code. The reading-frame choice and the genetic code are now remembered between sessions.
- Enzymes: which enzymes the map and sequence view show (all or one of your enzyme sets, how often they cut, site length, commercially available only), which enzymes the Enzymes tab lists, the enzyme database (download REBASE or go back to the built-in enzymes), and your enzyme sets (import or remove).
- General, Updates: a "Check for updates" button. SnappieSnap only looks for a new version when you press it. Until releases are published, it says there is nothing to check against yet.

## 0.2.0 (2026-10-30)

### Added

**Preferences**
- A new Preferences window: categories in a list on the left (General, Files and tabs, Export, DNA, RNA, Gels, Enzymes, Primers) and the chosen category's settings on the right, in groups. Preferences reopens on the category you last used.
- General, Window: the interface size (75 % to 200 %, also with Ctrl/Cmd + and -), showing the folder panel, and reopening the window at the size it had last time (on by default).
- General, Colour theme and background: the theme (like the system, light or dark) and the Map and Sequence background for each theme.
- General, Updates: shows the version you are running. Checking for new versions comes later.
- The other categories are in place, and their settings will follow in later versions.

## 0.1.0 (2026-10-29)

The first numbered version. It covers everything built so far.

### Added

**Version number**
- The window title shows the version, for example "pSample — SnappieSnap 0.1.0".

**Files and documents**
- Open and save SnapGene `.dna` files. A file opened and saved without changes stays byte for byte identical, and edits change only what they touch.
- Open, save and convert GenBank, EMBL, GFF3, SBOL 2 and FASTA files. GFF3 annotations can be added onto an open sequence.
- Several documents open at once, in tabs; each tab remembers how it was being viewed.
- A folder panel to browse, open, rename, move and copy sequence files.
- Save with or without the construction history.
- All of SnappieSnap's own files (settings, libraries, downloads) are kept in a folder of the user's own.

**Editing**
- Type, select, copy, cut and paste in the sequence view, also across the origin of circular molecules.
- Find sequences (both strands, IUPAC codes, up to 3 mismatches) and feature or primer names.
- Undo and redo with a named history; reverse complement.

**Maps and the sequence view**
- Circular and linear maps with features, restriction sites, primers, ORFs and a ruler, each switchable.
- Map zoom, and two documents side by side.
- The sequence view shows both strands, features, restriction sites, CDS translations and reading-frame translations.
- Preferences (gear in the toolbar): a background colour for the Map and Sequence views, one for each theme.
- A colour picker to give a feature its own colour. A feature's stored colour, set in SnappieSnap or read from a `.dna` file, is what the map and views show.

**Features**
- A Features tab with a sortable, searchable table and a feature editor.
- Feature detection: from a library learned from your own files, a built-in set from public INSDC/RefSeq records, fluorescent proteins from FPbase, and near matches that differ by a few bases.
- A vector feature library that can be downloaded from NCBI on request.

**Restriction enzymes**
- A built-in set of 260 commercially available enzymes, and the full REBASE database downloaded on request.
- Choose which enzymes the map and sequence view show: unique, 1–2 or 1–3 cutters, minimum site length, sold only, or a list of names.
- Lab enzyme sets: import the lab's own enzyme list (as exported from SnapGene) and show only those enzymes on the map and in the sequence view. The Enzymes tab lists the lab set by default, and the choice is remembered.
- An Enzymes tab with every enzyme's cuts and digests of the ticked ones.

**Primers and PCR**
- Primers from `.dna` files and where they bind; primers and notes can be edited and saved into `.dna` files.
- Melting temperatures, primer design for a selected region, and hairpin and dimer checks.
- PCR simulation; a product opens as a new document.
- A lab oligo library: import the lab's oligo list once, see which oligos bind the open construct, and add the ones you tick as primers.

**Cloning and construction history**
- Restriction cloning, Gateway, Gibson/In-Fusion, Golden Gate, site-directed mutagenesis, and TA/TOPO cloning.
- The construction history of `.dna` files is shown as a list or a diagram. Products made in SnappieSnap record their own history, which is written into `.dna` files.

**Gels and experiments**
- Simulated agarose gels for restriction digests and PCR products, with ladders.
- Experiments (toolbar): Simulate Gel puts several constructs side by side on one gel, each lane with its own method (uncut, digest or PCR). Each experiment opens in a tab of its own.
- Save a gel as a PNG or JPEG image, as shown or inverted (dark bands on white), with a legend naming every lane.

**Alignment and BLAST**
- DNA and protein alignment (BLOSUM62), alignment of sequences to the open construct, and multiple sequence alignment.
- BLAST a selection at NCBI in the browser.

**Agent control**
- An MCP server and a JSON control channel: every command, the document, the window state, offscreen renders and gel images are available to agents and scripts. Sessions can be recorded and replayed.

**Desktop**
- An application icon for Windows, macOS, Linux and the web.
- Drafts of the installers: Linux `.deb` and `.rpm`, Windows `.exe` and `.msi`, and a macOS `.dmg`.

### Fixed

- A feature's colour no longer changes between a construct, its PCR products and its history steps. It used to depend on the feature's position in the list.
- Features made from `.dna` inputs keep their colour when saved. They used to lose it, and showed grey in SnapGene.
- Undo uses far less memory on large sequences: 100 edits on a 10 Mb sequence went from about 1 GB to 70 MB.
- Find: a mixed-case query such as "attB" now searches names only, instead of also matching hundreds of sequence hits.
- GenBank import gives non-coding features (promoters, origins and the like) the same direction SnapGene does, and reads the `/direction` qualifier.
- GenBank import hides only the record-level `source` feature, not other `source` annotations. Editing a file keeps the spacing of its LOCUS line.
- `.dna` files: line breaks and tabs inside feature values are saved correctly, and saving a document with a description (for example one converted from GenBank) no longer fails.
- EMBL: a record without a sequence block no longer gains one when saved.
