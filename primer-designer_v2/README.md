# Lab Primer Designer — offline cloning primer design

Local-only primer and cloning design for the lab SOP in
`Lab_Primer_Designer_Offline_WASM_PRD_v1.6.md`. Every calculation is a
deterministic formula evaluated in a Rust/WASM engine running inside one
browser tab. Nothing is sent anywhere, and no AI or external service is
involved at runtime.

## Build

A Rust toolchain is never installed on your machine; it lives in a container.

```sh
tools/build.sh          # tests, wasm build, module inspection, bundle
tools/verify_offline.sh # the security checks, see below
```

The output is a **single self-contained file**, `dist/index.html` (~275 KB),
with the WASM engine embedded as base64. Open it directly, or serve it from
`127.0.0.1` for the stricter deployment:

```sh
python3 -m http.server 8787 --bind 127.0.0.1 --directory dist
```

Individual commands run through the container too:

```sh
tools/dbuild.sh test --workspace
tools/dbuild.sh clippy --all-targets
```

## Why it cannot leak a sequence

Four independent controls, strongest first. The first is the one that matters.

1. **The engine imports nothing.** A WASM module can only reach the outside
   world through a function the host supplies in its import section. This
   module's import section is empty, verified by `tools/wasm_inspect.py` on
   every build. It has no network, filesystem, clock or randomness access —
   not by policy, but because no such capability exists in the module.
2. **The bundle is self-contained.** `tools/bundle.py` refuses to write a
   bundle containing `fetch`, `XMLHttpRequest`, `WebSocket`, `EventSource`,
   `sendBeacon`, a worker, a dynamic import, `innerHTML`, `eval`, or any
   external URL. The scan understands string literals, so a URL hidden inside
   a string is caught rather than mistaken for a comment.
3. **Content-Security-Policy `connect-src 'none'`.** Possible only because the
   WASM is inlined and never fetched. Verified live in Chrome: fetch, XHR,
   WebSocket, EventSource, sendBeacon and iframes all raise `connect-src` or
   `frame-src` violations. (`sendBeacon` returns `true` even when blocked —
   that means "queued", not "sent" — so trust the violation event.)
4. **No persistence.** Sequences live in WASM linear memory only.
   `localStorage` holds one thing: the light/dark preference. There is no
   IndexedDB and no automatic save.

**Zero crates.io dependencies.** SHA-256, CRC-32, JSON and the thermodynamics
are implemented in this repository, so there is no third-party runtime code to
audit and `cargo build --offline` works. This closes the supply-chain gap the
PRD calls out in section 11.

**What none of this covers:** a compromised OS, a malicious browser extension,
local malware, or physical access to the machine. Endpoint security is a
separate control, and Rust/WASM cannot substitute for it.

## Accuracy

Melting temperatures are checked against **Primer3's `ntthal`**, the reference
the PRD names, over 93 synthetic sequences spanning 8–40 nt and 0–100% GC:

| | |
|---|---|
| mean deviation | +0.074 °C |
| standard deviation | 0.033 °C |
| worst case | 0.170 °C |

The reference values are frozen in `test-fixtures/tm_ntthal_reference.tsv`, so
`cargo test` enforces this agreement without needing Docker or primer3.

Parameters are **SantaLucia (1998)** nearest-neighbour values, matching
`ntthal`, SnapGene and IDT OligoAnalyzer. The later 2004 revision differs only
in AA/TT (−7.6 vs −7.9 kcal/mol) but shifts AT-rich oligos ~0.5 °C, enough to
move a borderline primer across a tier boundary.

Regenerate the comparison with `tools/check_tm_vs_ntthal.sh` (needs the
reference container; uses synthetic sequences only).

## Layout

```
crates/
  dna-core/       IUPAC bases, topology, circular coordinates, features, ORFs
  primer-thermo/  nearest-neighbour Tm, hairpin, dimer
  specificity/    binding-site search, exhaustive product enumeration
  primer-design/  candidate search, A/B/C/D tiers, Gate 1
  sequence-diff/  source→target comparison, ORF summary, method routing
  repeat-analysis/ tandem/near-exact/inverted repeats, unique-flank map
  strategy/       hard constraints, Pareto rank, the three answers
  guided/         the nine named edit operations, round lineage, undo
  protocol/       50 µL reaction composition, thermal profiles, readiness
  freeze/         FrozenDesignSnapshot, canonical digest, workbook contents
  xlsx/           OOXML/ZIP writer, written here (no spreadsheet library)
  cloning/        the three methods: SDM, In-Fusion, Inverse PCR
  reaction-sim/   Gate 2, forwards from the primers
  product-validator/ Gate 3, backwards from the junctions
  pipeline/       runs all three gates and combines their verdicts
  fileio/         FASTA and GenBank
  jsonio/         JSON, insertion-ordered for stable digests
  digest/         SHA-256, CRC-32
  wasm-api/       the WASM boundary (the only `unsafe` in the workspace)
web/              UI; holds no biology, calls the engine for everything
                  (library.js holds the encrypted-library format)
tools/            build, bundle, inspection, verification
                  (check_workbook.sh reads the .xlsx back with Python)
```

Coordinates are **0-based half-open** internally and **1-based inclusive** at
the UI and in GenBank output, converted only at the boundary.

## What works today

- FASTA / GenBank / raw import, with topology read from `LOCUS` and warnings
  when topology, a feature location or ambiguity would otherwise be guessed at
- Circular-aware binding-site search on both strands, including sites and
  products that cross the origin
- Exhaustive PCR product enumeration — competing bands are never filtered out
- A/B/C/D tier grading on the **3′ annealing core only**, with the specificity
  verdict as an independent axis: a grade-A pair with a perfectly-primed
  off-target is blocked
- Gate 1 (sequence, thermodynamics, rules) with hard/soft findings
- **Guided manual mode**: nine named edit operations across rounds, with every
  intermediate plasmid built and digested, no target required, and undo/redo
  over whole plans
- **A repeat map of every molecule loaded**, shown before a primer is placed
  rather than after a design fails: exact and near-exact tandem arrays with
  their period, copy count, variant positions and entropy; duplicated
  segments; inverted repeats and palindromes with their loop; single-base
  runs; and motifs too frequent to list, which are summarised rather than
  dropped
- Checking primers you already have, re-validated from their sequence with the
  5′ tail split off automatically
- **The three cloning methods**, on equal footing with no built-in preference:
  - **SDM** by Liu–Naismith partial overlap. The amplicon is the target plus a
    duplicated overlap, carrying a direct terminal repeat that circularises to
    exactly the target. The edit rides on the primer tails, so both 3′ cores
    still anneal to the *unmutated* source — which is what is in the tube.
  - **In-Fusion** with 1, 2 or 3 inserts, giving 2, 3 or 4 fragments and the
    same number of circular junctions. The backbone opens by restriction digest
    or by inverse PCR; neither is a method of its own. Homology arms collapse
    during assembly, so they add no length to the product.
  - **Inverse PCR**, which linearises and nothing more. Without a validated
    recircularization the result is `LINEAR_PRODUCT_ONLY`; asking for a circular
    plasmid anyway yields `NO_ASSEMBLY_ROUTE` and blocks. T4 ligation is never
    offered as the way out.
  - `RE_T4_LIGATION` and friends resolve to `UNSUPPORTED_METHOD`. A legacy
    project stops and asks; it is never silently converted, and no primer is
    carried over.
- **All three validation gates**, reported separately so you can see which one
  objected:

  | Gate | Question | Direction |
  |---|---|---|
  | 1 | Are the primers and rules self-consistent? | the oligos alone |
  | 2 | What could this reaction produce? | forwards from the primers |
  | 3 | Does rebuilding the construct give the target? | backwards from the junctions |

  Gate 2 models cycle-1 annealing on the 3′ core only while still counting the
  tails in the product length, enumerates competing bands, and flags ambiguous
  homology arms that could misassemble. Gate 3 rebuilds the molecule from the
  junctions and compares base by base — rotation is allowed, a single changed
  base is not, including a synonymous one.

## Gate independence

The three gates are only worth having if they can disagree. Two things enforce
that:

- `product-validator` **cannot depend on** `reaction-sim`. The dependency is
  deliberately absent from its manifest, so Gate 3 physically cannot call Gate
  2's simulator and confirm a bug with itself.
- The gates run in opposite directions, as the table above shows.

`every_injected_corruption_is_caught_by_at_least_one_gate` proves it the hard
way: it takes a design that passes cleanly, injects six different corruptions
(a changed base, a broken terminal repeat, a replaced junction arm, an
unprimable core, a flipped primer, a truncated amplicon), and requires each one
to be caught. Two further tests show Gate 2 failing something Gate 3 accepts,
and the reverse.

## Source → target comparison

Give it the original and the intended final sequence and it reports exactly
what changed, at the level the change deserves.

- **Exact blocks** are the truth: precise coordinates, exact replacement bases,
  and a property test over 120 random edits requiring that applying the diff's
  own edits reproduces the target.
- **The ORF layer is a summary on top**, because a 1.2 kb domain swap reported
  as 1,200 base differences tells a researcher nothing. A small change reads as
  "point mutation at 701 (missense)"; a large one as "reading frame replaced at
  501-1100: 301 aa becomes 0 aa, 0% identical". The summary never replaces the
  exact diff and never relaxes it.
- **Consequences** are classified: synonymous, missense, frameshift, premature
  stop, in-frame indel, frame lost, frame gained. A clean three-codon deletion
  is an in-frame indel, not a truncation — the test is whether the protein is
  shorter *than the indel accounts for*, which is what makes linker-length
  changes report correctly.
- **A different origin is not a difference.** The rotation that minimises the
  edit is chosen by actually diffing each candidate, not by counting k-mer
  votes: with an indel present, vote counting picks whichever side of the
  insertion is longer, which is usually the wrong frame.
- **Repeats are reported, not resolved.** An edit that could be described at
  several positions is flagged, with the alternatives listed. The test is
  outcome equivalence — a position only counts as an alternative if applying
  the edit there gives the *same molecule*, so a chance copy of the same motif
  elsewhere is correctly not an alternative. Because every listed alternative
  is equivalent, this does not block a method; it marks a repetitive
  neighbourhood, and Gate 1 decides whether a primer can bind uniquely there.
- **All three methods are always assessed**, feasible or not, each with a
  stated reason. A point mutation routes straight to SDM; a 400 bp insertion
  says SDM cannot carry it ("400 bp but the 15 bp overlap can carry at most
  13") and names what In-Fusion would need instead. Identical sequences offer
  no route at all (PRD T32).

## Guided manual edits

The automatic mode takes a target and derives the edits. This mode is the other
way round: the researcher supplies only the source plasmid and says what to
change, round by round, and **the target is derived** — then confirmed by the
researcher, because the engine has worked it out, not verified that it is what
they meant.

Nine named operations: point mutation, insertion, substitution, deletion,
inversion, domain swap, fusion, repeat copy change, add tag. They all end up as
a span and the bases that replace it, so why name them? Because the name
carries intent that a span has thrown away, and intent is what makes a refusal
possible. "Replace 1200-1218 with these 19 bases" can always be done; it is a
splice. "Make this array seven copies instead of nine" can be impossible — if
the copies are not identical, which two to drop changes the answer, and the
right response is to refuse and say so. Compiling the named operation in the
engine is what lets that refusal exist. Had the page computed the replacement
bases itself, the engine would only ever have seen a splice it could carry out.

What the operations refuse:

- **Nothing to change is a refusal.** An inversion of a palindrome, a point
  mutation to the base already there, a copy change to the count already
  present: each returns the molecule it started from, and a round that claimed
  to have done something would be a lie in a lab record.
- **An expectation is checked, not trusted.** Every operation may carry the
  bases the researcher believes are there. This is the guard against a stale
  coordinate, which is this mode's characteristic error: after an earlier round
  inserts 30 bp, position 1200 is not the position that was typed.
- **A frame problem is reported, and for a tag it is refused.** A tag is never
  something anyone wants out of frame, so given the reading frame the engine
  refuses one whose length is not a multiple of three, one off a codon
  boundary, and one containing a stop. N- and C-terminal positions are worked
  out *from* the frame rather than taken from the caller — and a terminal tag
  without a frame is refused, because guessing which ORF was meant is guessing
  where the protein starts.

**Each round edits the previous round's product.** Intermediate plasmids are
real values with their own digests, and a round's `input_sha256` is the
previous round's `product_sha256`, so the lineage is checkable rather than
assumed.

**Branches are not resolved by picking one.** Two rounds may both build on
Round 1, which is how routes get compared. When several products are possible
the engine reports every terminal, **refuses to name a final molecule**, and
attaches a sequencing checkpoint to each branch — assuming a clone succeeded is
exactly what PRD §10-B forbids.

`+Round`, `Move earlier/later`, `Split`, `Merge` and `Branch` edit the plan, and
the plan is a value: undo and redo are a stack of whole plans, so neither can
leave one half-changed, and re-running always gives the same molecules. The
engine deliberately does *not* adjust coordinates when a round moves. Moving a
round earlier is precisely what invalidates the coordinates inside it, and
shifting a number the researcher typed would be a guess about what they meant —
so the move is allowed, and the build reports what broke.

## Choosing between strategies

Ranking is mostly a list of things it must not do.

**Hard constraints exclude, they do not score down.** A strategy that would not
produce the approved molecule, needs a plasmid the lab does not have, fails any
of the three gates, or lands in the replan tier is put in a separate `excluded`
list with its reason. Nothing in that list can win anything, however good its
numbers look. The alternative — a bad score in the same table — invites a
hurried reader to pick it.

**The rank is a Pareto front, not a league table.** The eight axes PRD §10
names trade against each other: fewer PCRs usually means longer ones, less
synthesis usually means more junctions. A single weighted score would hide that
and would smuggle in a weighting nobody chose, so the engine reports which
strategies are not beaten on every axis at once.

**Then it answers three questions**, because a Pareto front is not an answer at
the bench: *most likely to succeed*, *cheapest*, *fastest*. Each comes with why
it won, what it gives up against the others on each axis, and what it was
actually ranked by. The lab's own objective (reagent cost, shorter primers,
repeat stability, fewest steps) is answered alongside them when one is stated.

Four things it refuses to pretend:

- **Cost is money only when someone supplied prices.** Without a price profile
  the cheapest answer ranks by synthesis length, oligo length and reaction
  count, and says so. The engine does not invent prices.
- **"Fastest" is not a duration.** It is ranked by rounds, synthetic orders and
  bench steps, because elapsed time depends on the lab's schedule and a
  vendor's lead time.
- **A tie is reported as a tie.** Ties are broken by name so the result is
  reproducible, and that is exactly why the tie is declared: presenting an
  alphabetical coin-toss as a preference would claim more than was measured.
- **A pin is never quietly overridden.** A fixed primer, junction, method,
  round limit or Tm grade that a strategy does not honour excludes it, with the
  pin named — the engine does not adjust the pin to fit. Pinning grade D is
  refused outright, since it would be pinning a refusal.

Specificity leads and the Tm grade comes third, which is PRD §10's stated
order, so a clean grade-B strategy beats a risky grade-A one and grade A is
never forced. In manual mode everything is measured and nothing is
recommended. A recommendation only orders what the gates already passed; there
is no path that turns a block into a pass.

The comparison travels into sheet 12 with the export — the same computation,
recomputed from the same strategies rather than copied from the screen — and
the sheet states that a measurement is not anyone's approval.

## Protocol, freezing and the workbook

**Protocol Builder.** The lab's 50 µL reaction is locked: 2× master mix 25,
forward 2, reverse 2, template 1–2, water making up the remainder (20 or 19).
Extension is 40 s/kb by default and 45 s/kb for a difficult template, rounded
up to the cycler's step — 8.2 kb gives 328 s → 330 s, or 369 s → 370 s at
45 s/kb. 60 s/kb is not representable in the policy type at all, which is
stronger than filtering it out later. Both settings are *longer* than either
manufacturer specifies, so every protocol says so and names the vendor figure
it departs from. Each enzyme keeps its own temperatures and they are never
blended.

Nothing is estimated. A missing primer stock still shows the 2 µL, but the
final concentration reads `UNKNOWN` and the reaction is not ready.

**Freezing** re-runs all three gates from the original inputs. The verdicts
from browsing candidates are not accepted (`LOCK-003`) — `freeze` takes inputs,
not results, so a page cannot hand in a verdict and have it believed. A
snapshot is a value: it holds copies of every sequence, primer and volume, and
a SHA-256 over a canonical serialisation whose key order is fixed by
construction. An unchanged design hashes identically; one added base to one
primer breaks the digest. That is tamper *evidence*, not tamper proofing, which
would need a signature and a trusted key.

A missing reagent figure gives `FROZEN_WITH_PROTOCOL_HOLD` rather than a
refusal: the oligo sequences are fixed either way, so they stay orderable while
the bench checklist reads NOT READY.

**The workbook** is built in the browser, byte by byte — ZIP container, OOXML
parts, stored entries, inline strings. A cell starting `=`, `+`, `-` or `@` is
prefixed with an apostrophe so a sample name can never become a formula
(T65). A design that will not freeze exports a sheet marked
`DRAFT - NOT FOR ORDER` with no manifest (`LOCK-001`).

All twenty sheets of the PRD template are written. Three rules shape them:

- **A sheet with no data says so.** The bench-supplied sheets — reagents,
  change log, alternatives, source catalogue — print `NOT RECORDED` and name
  what is missing. A blank sheet in a lab record reads as "nothing to report",
  which is a different claim from "nobody wrote this down".
- **Design-stage and post-selection checks are never merged.** Sheet 06 is the
  initial screening and sheet 15 the re-verification, and the PRD is explicit
  that they are not the same evidence. Where no screening record was kept,
  sheet 06 prints the freeze-time verdict with its provenance in its own
  column and states the absence outright, rather than manufacturing a history.
- **Nothing is invented to fill a cell.** No volume, incubation time, molar
  ratio or vendor SKU appears unless it was supplied. The bench protocol
  (sheet 14) describes what each step *is* and what goes wrong if it is
  skipped, and says the vector-to-insert ratio is a bench figure it does not
  compute.

Sheet 10 is derived from the protocol constants, so the locked 50 µL
composition, the 40/45 s/kb policy and the rule that 60 s/kb is never selected
automatically are printed rather than remembered. Sheet 18 prints the method
registry with its three levels, so a restriction digest cannot be mistaken for
a route and a retired name is listed as refused rather than quietly absent.
Sheet 06 carries the repeat map, computed by the engine during export rather
than accepted from the page, and a truncated search is marked as a lower bound
so it can never read as "no repeats".

The output is verified against an independent reader — `tools/check_workbook.sh`
writes a filled workbook and reads it back with Python's `zipfile` and
`ElementTree`: every member's CRC, every part as XML, every sheet's row count,
and that no cell survives as a live formula. The writer asserting things about
its own output could not establish that the file opens.

## The encrypted local library

One file you choose the location of. The header is plaintext (salt, KDF
iterations, version) because a reader needs it; everything else is AES-GCM
ciphertext with a key derived by PBKDF2-SHA256 at 600,000 iterations.

Crypto is **WebCrypto, never hand-written** — a hand-rolled AES would have
timing side channels a browser's native implementation does not, and WebCrypto
is a local primitive with no network involvement. The zero-dependency rule
applies to the biology code, not to browser primitives.

It records which oligos have already been ordered, so the same tube is not
bought twice, and stores each design by reference (id, revision, snapshot
digest) so an order row can always be traced back. **Nothing is written
automatically.** A library puts sequence on disk, where backups and search
indexing reach it; that is why it is encrypted, why every save is a button
press, and why the passphrase cannot be recovered.

## Not built yet

- Codon diversification as an alternate target molecule
- A sequence viewer to click a region in, so guided coordinates are typed
  rather than selected
- Primer design *per guided round*. The wizard builds the molecules and the
  lineage; designing primers for each round still goes through the Design
  panel against the confirmed target.
- Sequencing primer *design*. Sheet 07 plans what has to be read — every
  junction with its coordinate, repeat arrays flank to flank, homopolymers —
  but a verification primer has to be designed and checked for specificity
  like any other, so none is suggested.
- Vendor lead times and lab scheduling, so "fastest" is ranked by rounds,
  synthetic orders and bench steps rather than by elapsed time.
- Divergent primers for an In-Fusion backbone opened by inverse PCR. The
  preparation is planned and the plan says the pair is not designed; it has to
  be designed as its own inverse PCR.

A Gate 1 pass is an in-silico result about internal consistency. It is not a
prediction of wet-lab success, and the researcher remains the approver.

## Tests

454 tests, all deterministic, no network, synthetic sequences only.

Notable ones, because they encode decisions rather than just behaviour:

- `tm_agrees_with_primer3_ntthal_reference` — the external accuracy anchor
- `nn_table_matches_primer3_reference_values` — pins all 16 doublets
- `exact_search_agrees_with_a_brute_force_oracle` — 400 random templates
- `circular_sites_are_invariant_under_rotation` — 200 random plasmids
- `a_perfect_off_target_blocks_even_a_good_tier` — tier and specificity are
  independent axes
- `tail_does_not_affect_annealing_tm` — the core-only Tm rule
- `hostile_annotation_text_cannot_break_the_output_structure` — injection via
  an imported file
- `search_on_a_plasmid_sized_template_stays_interactive` — guards the
  per-core site cache against returning to per-pair scanning
- `every_injected_corruption_is_caught_by_at_least_one_gate` — six corruptions,
  each required to be caught
- `sdm_amplicon_circularises_to_the_intended_target` — the terminal-repeat
  round trip that defines the method
- `a_synonymous_substitution_is_still_a_mismatch` — a silent codon change is
  still a change
- `the_two_copies_of_a_pair_never_overlap` — the circular repeat bug: on a
  doubled buffer a pair can form between position *p* and position *q + n*,
  the same two bases measured the long way round the circle, and a 19 bp
  period inside a 172 bp array came out as a 153 bp "repeat" of itself
- `a_tandem_array_is_one_finding_not_one_per_period_multiple` — an array
  contains a pair at every multiple of its period, which buried the one
  finding that mattered under seven that said the same thing
- `random_sequence_has_no_long_repeats` — four 4 kb templates; the repeat map
  is worthless if random sequence looks repetitive
- `design_stage_qc_is_never_presented_as_a_screening_record_it_does_not_have`
  — sheet 06 may not reprint the freeze-time verdicts as a screening history
- `a_sheet_with_no_data_says_so_rather_than_being_blank` — a blank sheet in a
  lab record reads as "nothing to report"
- `a_failed_hard_constraint_excludes_rather_than_penalises` — a strategy with
  attractive numbers and a failed gate must not be recommendable at all
- `a_clean_grade_b_beats_a_risky_grade_a` — specificity outranks the Tm grade,
  so grade A is never forced
- `a_tie_is_declared_rather_than_hidden_behind_the_name_tie_break` —
  determinism is not honesty: an alphabetical coin-toss is reported as a tie
- `a_violated_pin_excludes_the_strategy_and_is_never_adjusted` — a fixed primer
  is not quietly altered to make a strategy fit
- `every_amplified_fragment_has_exactly_one_primer_pair` — the invariant Gate 1's
  template indexing and the PCR count both depend on
- `a_digested_backbone_is_not_a_pcr_product` — it is the largest piece in an
  In-Fusion plan and no PCR makes it
- `a_stale_coordinate_is_caught_by_its_expectation` — the guided mode's
  characteristic error: a coordinate that was right before a round was inserted
- `a_branching_plan_names_no_final_molecule_and_checkpoints_each_branch` — no
  clone is assumed to be the one that worked
- `a_near_exact_array_is_refused_as_ambiguous` — the refusal that only exists
  because the operation is named rather than pre-compiled to a span
- `inverting_a_palindrome_is_refused` — it would change no base
- `an_out_of_frame_tag_is_refused_when_the_frame_is_known` — length, codon
  boundary and an internal stop, each separately
- `a_change_after_an_undo_discards_the_redo_stack` — that future never followed
  from this present
- `an_inverted_insert_is_caught_even_though_the_length_is_right` — why Gate 3
  compares bases rather than lengths
- `inverse_pcr_alone_is_linear_and_cannot_claim_a_circle` — PRD T28
- `diffs_round_trip_over_many_random_edits` — 120 random edits, each required
  to reconstruct its target from the reported diff
- `a_distant_chance_repeat_is_not_treated_as_an_alternative` — ambiguity means
  outcome equivalence, not resemblance
- `both_template_volumes_sum_to_exactly_fifty_microlitres` — the locked
  composition, both template volumes
- `extension_times_match_the_worked_examples` — every worked figure in the spec
- `the_digest_is_stable_and_sensitive` / `tampering_with_a_frozen_primer_is_detected`
- `formula_injection_is_defused` — five hostile cell values
- `a_design_that_cannot_freeze_exports_a_draft` — LOCK-001
