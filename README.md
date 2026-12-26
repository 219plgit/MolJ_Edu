# Molecular Jigsaw Education

Pietro Liò and Maria Teresa Liò contributed equally to this work.

Teaching materials for protein and RNA–protein complexes, generated from an executable assembly model.

Molecular Jigsaw is the teaching software built on Protein Complex Jigsaw (PCJ). It is distributed
as `molecular-jigsaw` and runs as `moljigsaw`. From a table of interfaces and binding rules, it generates a classroom pack with

- pieces to print and cut out, for students and for the teacher;
- a card for a school or outreach session, with notes for the person who leads it;
- an undergraduate worksheet;
- the answer key, in which every number is computed.

The calculation is the exact engine of the research software, included here unchanged (see "Relation to PCJ").
The principle is method → tool → education: what is taught is what is computed.

## Install

Clone the education repository: `git clone https://github.com/219plgit/MolJ_Edu.git` and enter `MolJ_Edu`.

```
python -m pip install .                 # Python 3.9 or later; needs matplotlib
python -m pip install ".[structure]"    # also Biopython, to start from a structure file
```

## Quick start

```
moljigsaw list                            # the built-in models
moljigsaw pack haemoglobin OUT            # pieces, card, worksheet, answer key
moljigsaw answers degron                  # the computed answers, as JSON
moljigsaw hypotheses proteasome_order OUT # test two models against the complexes seen in experiments
moljigsaw check                           # recompute every built-in model and compare with the stored answers
```

A pack holds `pieces_student.pdf`, `pieces_teacher.pdf`, `card.pdf`, `worksheet.pdf`, `answers.pdf` and `answers.json`.

## Evolutionary conservation and binding

```bash
moljigsaw conservation haemoglobin OUT
```

This optional undergraduate activity generates a colour-coded comparison card and an accessible
HTML worksheet in `student/`, plus separate answers and the full alignment/contact report in
`teacher/`. Tile fill indicates whole-chain sequence identity relative to human 2HHB; printed
percentages give the same information. Solid teal connectors identify contacts recorded in all
three selected structures; dashed orange connectors identify those recorded only in a subset.
The original PCJ interface-size table and RCSB PDB entity sequences are bundled in
`src/molecular_jigsaw/models/conservation/`, with their provenance. The Needleman–Wunsch
alignment uses match +1, mismatch −1 and gap −2; ties prefer diagonal/up/left. The cards are
intended to accompany the standard haemoglobin pack. Structural contact retention is not
a phylogenetic conservation estimate, binding affinity, or proof of conserved assembly order.
This command-line activity is included in the v1.2 source package.

## Two halves

A pack is written in two folders, so that a teacher can hand one of them over whole.

| `student/` | `teacher/` |
|---|---|
| `pieces.pdf` — the pieces, marked only as a piece is marked: *waits*, *either / or* | `pieces_with_rules.pdf` — the same pieces with their rules printed on them |
| `card.pdf` — one page for a class | `card_notes.pdf` — the notes for whoever leads the session |
| `worksheet.pdf` | `answers.pdf`, `answers.json`, `spectrum.pdf`, `flow.pdf` |
| `accessible/` — large print, the worksheet to listen to, the pieces in words | `accessible/` — the key, the cutting lines, the solids |
| | `print/` — plates for a 3D printer and the settings |

The same division runs inside the accessible set: the pieces in words say that a piece *waits*, not which
piece it waits for, because finding that is the task. The teacher's copy gives the rules in full.

## The four tasks

Every pack asks the same four things, which follow the cycle of a research analysis.

| Task | What students do | What is computed |
|---|---|---|
| Build | assemble the pieces in an order that connectors and rules allow | the allowed binding orders from a nucleus; the assembly trees |
| Predict | say beforehand whether a partial complex can occur | its number of orders and trees, or that it cannot exist |
| Remove | take away a piece or cut a connector | the largest complexes that still form |
| Explain | name what stops a complex from forming | the rule or the missing interface, in a sentence |

## The four stages

The four tasks stay the same throughout; what rises is the kind of question. `--stage` writes the sheets up
to one stage, with the answer key that belongs to them, so a class is handed the tasks of the stage it has
reached and nothing beyond it. The stages are cumulative, and `--stage 4` is the default and the whole sheet.

```
moljigsaw pack vamp2 OUT --stage 1        # counting only
```

| Stage | The question | What appears |
|---|---|---|
| 1 | what can happen | build the complex and count the ways; what the model leaves out |
| 2 | what the evidence forbids | predict whether a partial complex can occur, and name the rule that stops it |
| 3 | what a perturbation changes, and what is likely | remove a piece, cut each connector in turn, weigh the interfaces |
| 4 | judging an answer | identical pieces and the number an experiment sees; the spectrum, against a simple sampler |

## The pieces

A piece is a subunit. Every accepted interface is one connector with a number and a shape: one piece carries it as a
tab, its partner as a socket, so a tab fits only its true partner. A network of interfaces with loops needs nothing
special; a piece carries one connector for each of its interfaces.

A rule is printed only when the model declares it:

- a binding dependency appears on the piece that has to wait ("after X");
- partners that compete for one site of a third piece share one socket of that piece, so only one can be seated;
- other competitions are printed as "never with X".

Student pieces show names, connectors and the marks "waits" and "either / or". Teacher pieces add the partner on each
connector, the rules, and a page with the key and the evidence for each interface.

## Testing hypotheses

```
moljigsaw hypotheses eif3_interfaces OUT
moljigsaw hypotheses custom OUT --model proteasome --model proteasome_textbook --observed 13S+beta1
```

A hypothesis is a model. Each model says which complexes can exist, and a complex that experiments have observed and
that a model forbids rejects that model. The command compares several models of one complex with the observed
complexes and writes a worksheet, its answer key (PDF, and HTML for a screen reader) and `hypotheses.json`:

- which observed complexes each hypothesis allows, and the rule or missing interface behind each one it forbids;
- which hypotheses are rejected, and which survive;
- for two surviving hypotheses, the complexes that only one of them allows: what to look for next;
- the assembly score of the research software for the surviving hypotheses.

Three sets are built in: `grb2_recruitment` (a rule on the reader, or the phosphate as a bridge piece),
`proteasome_order` (the textbook order, or none) and `eif3_interfaces` (interfaces from mass spectrometry, from
AlphaFold predictions, and with one misplaced). A surviving hypothesis is not proved; the worksheet says so.

## Pieces for a 3D printer

```
moljigsaw pack degron OUT --solid
```

adds a folder `print/` with

- `plate_1.3mf` and any further plates: every piece of the model arranged on a bed, as one file. 3MF carries its
  own unit, so a slicer opens it at the right size without being told. `--bed 256x256` sets the bed; the default
  is `220x220`, and the eight pieces of the SNARE model fit one such plate.
- `stl/`: one solid per piece, for reprinting a single piece.
- `PRINTING.md`: layer height, orientation, supports, infill, and the fit — the outline is extruded to 4 mm and
  each socket is 0.25 mm wider than its tab on every side. It also gives the `prusa-slicer` and `CuraEngine`
  command lines for slicing without opening a window.

No printer profile is shipped: a profile belongs to one machine and one filament, and an untested one is worth
less than the printer's own default. A printed set lasts beyond one class and can be handled by a whole table at
once. `--accessible` writes the solids too, in its own folder.

## Pieces for touch and low vision

```
moljigsaw pack degron OUT --accessible
```

adds a folder `accessible/` in which shape carries what colour and small print carry in the standard pieces:

- every interface has a key of its own: a combination of shape (round, square, triangle, dovetail), width (narrow,
  wide) and number of bumps (one, two), sixteen keys that differ to the touch; a tab fits only its own socket;
- the kind of a piece is its outline: square corners for a protein, cut corners for a modification, rounded corners for
  a drug, the largest piece for a precursor or a whole complex;
- a piece that has to wait carries a raised bar; partners that compete for one site share one socket;
- every piece carries a letter in large print and in Braille. When the model supplies a PDB ID and the tile has room,
  a second Braille line gives the first ID in lowercase. The large-print sheet, key and screen-reader pages list all supplied IDs.

| File | For |
|---|---|
| `pieces_large_print.pdf` | printing, also on swell paper: thick black outlines, large type, Braille dots at their true size |
| `pieces_to_cut.svg` | a laser cutter or a cutting plotter: the outlines as cutting lines |
| `stl/*.stl` | a 3D printer: one solid for each piece, 4 mm thick, with raised Braille and bar |
| `worksheet.html`, `answers.html`, `key.txt` | a screen reader: headings, and the model described in words |

Each outline is computed once as a polygon and written in the three forms. For printing in 3D the socket is 0.25 mm
larger than its tab on every side (`CLEARANCE` in `accessible.py`; change it to suit the printer). Up to sixteen
interfaces and twenty-six pieces are supported in this set.

The set is designed for students with low vision or blindness. It has not yet been tried with them, and its sizes
have not been checked against the standards for tactile graphics; treat it as a starting point to adapt with a
teacher of visually impaired students.

## Post-translational modifications, drugs and missing subunits

A modification is a small piece of its own kind. Three built-in models cover the common cases:

| Model | Case | Encoding |
|---|---|---|
| `phosphotyrosine` | a modification that is read (receptor, Grb2, Sos) | the phosphate is a bridge piece between receptor and reader |
| `4ebp1_switch` | a modification that blocks a partner (4E-BP1, eIF4E, eIF4G) | two competitions |
| `degron` | modifications in sequence (IκBα, E3 ligase, ubiquitin, proteasome) | two binding dependencies |

`phosphotyrosine_rule` is a first encoding of the first case that excludes a complex known to exist; comparing the two
is an exercise in revising a model. A drug is a piece that competes for a site (`mtorc1`). A deletion is a piece taken
away, and a variant that abolishes an interface is a connector cut off; both are in the "Remove" tasks.

These are teaching models: one piece stands for a modification that may involve several sites. Each pack ends with
the question "What does this model leave out?" and its answer.

## The name and the structure on each piece

A piece carries the name of its protein and, where `pieces.csv` gives one in the column `pdb`, the code of a
structure in the Protein Data Bank that holds it, printed as `PDB 1KIL` under the name. A student can type the
code at rcsb.org and see the molecule the piece stands for. In the built-in models a piece has a code only
where the sources of the model name the structure: the SNARE pieces carry 1KIL, 5W5C and 3C98, haemoglobin
2HHB, the proteasome precursors 9RLA and 9RM0, the U1 snRNP 4PJO (minimal particle) and 4PKD (U1-70K/U1-A RNA-binding subcomplexes), the riboswitch 3Q50 and 3Q51. A piece with
no code, such as synaptophysin, has no structure among the sources.

## Taking a complex apart

Some experiments take a complex apart and weigh what leaves. Two models put that question to the pieces.
`citrate_synthase_hexamer` is three identical dimers in a ring: there are three ways to build it and one way
to cut it, a dimer on one side and a tetramer on the other. `citrate_synthase_18mer` is three such rings joined
in a triangle (Sendker et al. 2024). Its nine pieces can be cut so that one, two, three or four dimers come
off, nine cuts of each kind, yet 77% of the 29,472 ways of building end with a single dimer joining. Mass
photometry of single complexes sees parts of two, four, six and eight chains leave, a dimer most often
(O'Shea et al. 2026). The comparison reads the last join backwards as the first loss; the pieces are dimers,
so a single chain leaving is outside the model, and the shares are counts of ways, not rates.

## Your own model

A model is a directory:

```
interfaces.csv    protein_a, protein_b            one interface per row; optional columns score, source
pieces.csv        name, kind, note, pdb           optional; kind is protein, modification, drug, precursor or complex;
                                                  pdb is the code of a structure that holds the piece, printed under its name
rules.csv         rule, first, second, reason     optional; rule is dependency or competition
model.json        optional: title, nucleus, ask, remove, same, take_apart, background, left_out
```

In `rules.csv`, `dependency,A,B` means A must be bound before B, and `dependency,A|C,B` that at least one of A and C
must be; `competition,A,B` means A and B are never in the same complex. In `model.json`, `ask` lists the complexes to
ask about (`"A+B"`), `remove` the pieces to take away, and `same` the groups of identical pieces. `"take_apart": true` adds one task to the third stage: cut the finished complex
in two allowed parts, and count the ways of building that end with each cut.

```
moljigsaw pack path/to/model OUT
```

## From a structure or from AlphaFold predictions

```
moljigsaw from-structure 2HHB.cif OUT --names A=alpha1,B=beta1,C=alpha2,D=beta2
moljigsaw from-table eif3_af3_interactions.csv OUT --nucleus Prt1
```

`from-structure` reads the interfaces between the chains of a deposited structure or of a predicted model (mmCIF or
PDB; heavy atoms within 5 Å, at least three residues in contact on each chain) and writes the model and its pack.
Give the biological assembly when it differs from the asymmetric unit. `from-table` starts from a table of interfaces
that already exists, for example the interfaces found in several AlphaFold predictions.

A structure gives interfaces only. Binding dependencies and competitions come from other evidence: add them to
`rules.csv` in the model directory that the command writes, and run `moljigsaw pack` again. A predicted interface is
evidence to be accepted or not; the built-in model `eif3_alphafold` is an exercise on this.

## Relation to PCJ

`src/molecular_jigsaw/engine/analyse.py` and `contacts.py` are the files of PCJ
(https://github.com/219plgit/protein-complex-jigsaw), copied without change. Molecular_Jigsaw is versioned and released on
its own and does not follow PCJ releases. A test compares their checksums with the values recorded in the package, and other tests hold the answers to the numbers of the research paper (for
example 252 of 5,040 binding orders and 536 assembly trees for the SNARE machinery around VAMP2). Molecular_Jigsaw adds the
teaching models, the pieces, the cards and worksheets, and the commands above; it does not change the calculation.

## What the material does not say

The models say which complexes can exist and in which orders pieces can be added. They have no rates, amounts or
affinities, and a piece, once added, does not leave. Counts are exact for the declared model; they are not measured
frequencies in the cell. The software establishes that the teaching material and the calculation agree; it does not
measure what students learn.

## Tests

```
python -m pip install ".[structure,test]"
python -m pytest
```

## Citation and licence

Please cite the Molecular_Jigsaw paper and the PCJ paper (see `CITATION.cff`). MIT licence.

## Desktop interface (v1.2)

Install with `python -m pip install ".[gui,structure,test]"` and launch `moljigsaw-gui`.
The desktop tabs provide model inspection, sequential assembly by selecting pieces, exact answers and hypothesis exports, structure/table imports, teaching packs, and a Probability tab. The Build view is a graph, not a physical drag-and-drop puzzle. Imported models are written to disk; editing and loading custom models in the GUI are future work. The Qt interface has passed an offscreen smoke test; native desktop testing is still needed.

### Advanced probability exercises (1.2)

`moljigsaw probability quality_control` or `moljigsaw probability grb2` returns JSON with reference and alternative outcome probabilities and exact Shapley parameter attributions. Override an alternative parameter with `--set degradation=0.5` (quality control). Values are hypothetical, not calibrated rates. The implementation uses finite binary trees and rational arithmetic, inspired by probability-tree reasoning (Genewein et al., 2020); it does not incorporate their original code or implement formal causal counterfactual inference. The existing assembly engine is unchanged. The separate assembly probability adapter below derives trees from exact assembly rules and is also accessible in the desktop GUI.

### Causal probability trees and accessible output (v1.2)
The optional adapter follows [Genewein et al. (2020)](https://arxiv.org/abs/2010.12237) and uses the original user-supplied Genewein-derived `PDT_codes_DEEPMIND.py` (not redistributed; provenance/licence must be checked). Install its dependencies `numpy matplotlib graphviz` and supply the local file explicitly. Only load trusted Python files.

```sh
moljigsaw probability quality_control --library /path/to/PDT_codes_DEEPMIND.py --observe misfolding=yes
moljigsaw probability grb2 --library /path/to/PDT_codes_DEEPMIND.py --intervene phosphorylation=no
moljigsaw probability grb2 --library /path/to/PDT_codes_DEEPMIND.py --observe outcome=Recruited --intervene phosphorylation=no --counterfactual
moljigsaw probability quality_control --out probability_pack
moljigsaw pack haemoglobin haemoglobin_pack --accessible --solid
```
The probability pack contains tactile STL event tokens with raised Braille letter identifiers, a text key, accessible HTML and teacher answers. Duplicate tokens as needed. These are not a connected tree board. The standard molecular pack provides keyed pieces, STL and 3MF plates. Physical printability and Braille usability require specialist evaluation. The adapter exposes the original library's conditioning, intervention and counterfactual operations; it does not establish biological causal validity. Parameter-based Shapley attribution remains separate. The two example models were checked against the supplied library, not independently downloaded upstream code.

Educational settings overlap: Level 1 middle–high school (physical recognition); Level 2 high school–undergraduate (mechanisms and perturbations); Level 3 undergraduate–postgraduate (probability, causal reasoning and attribution). Accessibility applies throughout.

### Probability trees from molecular assembly rules

Choose two non-nucleus partners, for example SNAP25 and synaptophysin in the
eight-piece VAMP2 model. The two order outcomes refer to completed trajectories;
an incomplete trajectory is a separate outcome.

```bash
moljigsaw assembly-probability vamp2 --pair SNAP25 Synaptophysin
moljigsaw assembly-probability vamp2 --pair SNAP25 Synaptophysin --policy complete
moljigsaw assembly-probability vamp2 --pair SNAP25 Synaptophysin --weight SNAP25=2 --weight Synaptophysin=1/2 --out VAMP2_probability
```

Equal next-event sampling chooses uniformly over permitted additions, including
branches that cannot complete. Equal complete-path sampling gives each legal
complete order equal probability and is undefined when none exists. The exact
VAMP2 model has 252 complete orders and 40 reachable partial complexes.
The probability that SNAP25 precedes synaptophysin is 1/2 or 5/6, respectively.
The weighted example gives 4/5, and exact Shapley values attribute +3/20 to
each weight change. A weight of zero blocks a piece. Weights are teaching
assumptions, not measured concentrations, rates, or AlphaFold confidence.
JSON uses exact fractions as strings.

The optional reference-library adapter supports observations, admissible
first-event interventions, and explicit counterfactual queries:
```bash
moljigsaw assembly-probability vamp2 --pair SNAP25 Synaptophysin --library /path/to/PDT_codes_DEEPMIND.py --observe step1=SNCA
moljigsaw assembly-probability vamp2 --pair SNAP25 Synaptophysin --library /path/to/PDT_codes_DEEPMIND.py --intervene step1=SNAP25
moljigsaw assembly-probability vamp2 --pair SNAP25 Synaptophysin --library /path/to/PDT_codes_DEEPMIND.py --observe step1=SNCA --intervene step1=SNAP25 --counterfactual
```
Only use trusted Python code for the optional external library (it is executed).
Its graphviz and NumPy dependencies may need to be installed separately.
The original supplied library and its accompanying clinical files are not included.
Causal counterfactuals depend on the assumed tree coupling, not biological evidence.

The desktop GUI has a Probability tab: select a model, two partners, the policy,
and optional relative weights. It computes the results or exports teaching
materials. The CLI provides the optional reference-library queries.

The export contains a screen-reader-friendly HTML/text worksheet, teacher
answers, a compact first-event PDF (up to eight first events), full path CSVs
(up to 20,000 expanded nodes), and printable STL Braille identifiers. These are
independent event tokens, not a connected tactile board. The ordinary molecular
pack command still supplies full keyed 3D pieces and 3MF plates where supported.
For the VAMP2 example, see `examples/probability/`. The solver supports up to 18
pieces and at most 12 changed weights for exact Shapley. It is an irreversible
finite assembly model, not an equilibrium or kinetic simulator.

### Tests

Install the test extra, which includes a PDF text-extraction fallback for machines
without Poppler:

```bash
python -m pip install ".[test,structure,gui]"
python -m pytest -q
MOLJ_PTREE_LIBRARY=/path/to/PDT_codes_DEEPMIND.py python -m pytest -q
```

### Evidence-informed probabilities (v1.2)

The `evidence-probability` command is a separate Bayesian next-event mode. It
estimates state-dependent transition probabilities from **classified next-event
counts**, integrates independent sources measured under the same condition,
shows source-only and combined predictions, and attributes the posterior shift
to evidence sources (exact enumeration of source coalitions). It does not infer
kinetics from a static structure or treat AlphaFold confidence as probability.

```bash
moljigsaw evidence-probability vamp2 examples/evidence/vamp2_measurements.csv \
  --pair SNAP25 Synaptophysin --condition "Matched VAMP2 teaching assay" \
  --out VAMP2_evidence
```

The example is explicitly simulated. A labels the next event without error;
B supplies simulated labels from a calibrated time-resolved assay (accuracy
0.85, shared symmetrically among wrong labels). The two sources deliberately
disagree. They are **not actual experimental measurements of SNARE assembly**.

CSV schema (all fields required):

| Field | Meaning |
|---|---|
| source | Independent dataset/assay identifier; one per evidence source |
| technique | Descriptive technique name |
| condition | Matched experimental condition; selected explicitly |
| state | Current partial complex; join exact piece names by `+` |
| event | Name of legal next addition |
| count | Nonnegative integer count of classified next events |
| accuracy | Known probability that the observed label is the correct event; 1 for perfect classification; at least chance |
| kind | simulated, observed (perfect labels) or calibrated (declared calibration) |
| provenance | Dataset citation, acquisition description, calibration provenance, or explicit synthetic-data label |

For each source/state include every legal event, even when count=0. Replicates
must be independent, and conditions and outcome definitions comparable.
Do not pool different conditions, replicate the same observations under
different source labels, or pool synthetic and real observations. The program
rejects incompatible legal events and requires a common source/state accuracy.
The error model assumes each wrong label is equally probable (not a general
confusion matrix); uncertainty in the calibration itself is not estimated.
A snapshot population, affinity, concentration, cross-link, pLDDT or PAE is not
a classified next-event count. To use indirect measurements, an external
experiment-specific observation/kinetic model must first justify classified
transitions and their calibration; do not convert scores by arbitrary
normalisation. Raw structural evidence still informs the assembly graph.

For independent events in a state, the symmetric Dirichlet prior (alpha=1 by
default) is updated with a categorical likelihood. A calibrated observation
has P(label i | p)=a*p_i+(1-a)/(K-1)*(1-p_i). Perfect-label observations give
a Dirichlet posterior. The calibrated case is integrated by summing a finite
Dirichlet mixture in floating arithmetic. Independent state-specific posterior
means propagate through the exact acyclic assembly graph. Credible intervals
are reproducible Monte Carlo estimates, conditional on model/calibration.
With `--unmeasured fixed` (default), branches having no measurements in a
source coalition retain uniform probabilities without uncertainty; choose
`--unmeasured prior` to propagate prior uncertainty as well. Alter `--alpha`,
`--draws`, `--seed` or the calibration values to assess sensitivity.

A non-overlap flag highlights source-only outcome intervals where sources
measure at least one of the same states; it is descriptive, not a significance
test, and pooling is conditional on a common underlying mechanism. Disagreement
may indicate preparation, sampling or calibration differences; the model has
no between-study random effects. Shapley values (eight sources maximum) explain
how each dataset changes each posterior predictive outcome relative to the
prior, not causal molecular effects. Explicit calibrated mixture expansion is
limited to 100,000 components, 256 reachable assembly states, and 10,000 draws.
Large or dependent datasets require a richer inference model.

The generated JSON includes all posterior-mean transitions for each source and
the pooled model. Accessible HTML reports uncertainty and provenance; a PDF
plots the selected outcome and Shapley contributions. With
`--library /path/to/PDT_codes_DEEPMIND.py`, the optional external reference
implementation checks the pooled posterior-mean tree's outcome arithmetic.
The GUI Probability tab imports this CSV and displays estimates and source
attributions. Enter the exact condition before importing.
