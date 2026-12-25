# Molecular_Jigsaw 1.0

First release of the education software of Protein Complex Jigsaw, as a package of its own.

- The exact calculation is the engine of PCJ, included unchanged and checked by checksum. Molecular_Jigsaw is released on
  its own and does not follow PCJ releases.
- Pieces for any network of interfaces. Every accepted interface is one keyed connector; a network with loops needs
  nothing special. (In PCJ the piece printer drew one piece of a loop as a bridge with a "seat after" cue, a rule
  that the model did not contain.)
- Rules on the pieces for any model: binding dependencies ("after X"), competitions for one site as a shared socket,
  other competitions as "never with X". Only declared rules are printed.
- Post-translational modifications and drugs as pieces of their own kind, with three worked cases: a modification that
  is read, one that blocks a partner, and modifications in sequence.
- A pack from a structure of the Protein Data Bank, from a predicted model, or from a table of interfaces.
- An RNA in a complex: a piece of kind `nucleic acid` is drawn as a band with its ends marked, and a piece of
  kind `fold` is a stem or a pseudoknot, so that a protein can wait for a fold or be shut out by one. Two models:
  `u1_snrnp` and `preq1_riboswitch`. These two have no tactile pieces.
- Each piece can carry, under its name, the code of a structure in the Protein Data Bank (column `pdb` of
  `pieces.csv`), so that a student can look up the molecule the piece stands for.
- Taking a complex apart: with `"take_apart": true` in `model.json` the third stage asks in how many ways the
  finished complex can be cut in two, and which cut ends the most ways of building. Two models of citrate
  synthase, `citrate_synthase_hexamer` and `citrate_synthase_18mer`, are compared with mass photometry of single
  complexes.
- A pack is written in two folders, `student/` and `teacher/`: the key, the notes for the leader, the
  pieces with their rules printed, the spectrum and the files for making the material are on the teacher's
  side, so that handing over the student folder cannot hand over the answers.
- The flow of constructions (`moljigsaw flow`, and `flow.pdf` in a pack at stage 4): the partial complexes in
  columns, each step a band as wide as the share of binding orders that take it, counted exactly; refused
  above 90 partial complexes.
- Sheets written to a stage of the progression (`--stage 1` to `4`, cumulative, default `4`): what can happen,
  what the evidence forbids, what a perturbation changes, judging an answer. The answer key follows the sheet.
- Pieces for a 3D printer (`--solid`), for any model: 4 mm thick, with 0.25 mm of clearance in every socket,
  as plates in 3MF arranged on a bed (`--bed`, default 220x220), one STL per piece, and the settings the
  geometry requires. No printer profile is shipped.
- Pieces for touch and low vision (`--accessible`): a key of its own shape for every interface, the kind of a piece as
  its outline, a raised bar on a piece that waits, letters in large print and Braille; written as large print (PDF),
  cutting lines (SVG) and solids for 3D printing (STL), with worksheets for a screen reader (HTML).
- Testing hypotheses (`moljigsaw hypotheses`): several models of one complex are compared with the complexes that
  experiments have observed; a model that forbids an observed complex is rejected, and for two surviving models the
  command names the complexes that would tell them apart. Three built-in sets.
- Twenty-two built-in models, each with card, worksheet and computed answer key; `moljigsaw check` recomputes them all.
- 42 tests: the engine is unchanged; the answers equal the numbers of the research paper; the pieces carry every
  interface once and no rule that the model does not declare; the 3D solids are closed surfaces.
