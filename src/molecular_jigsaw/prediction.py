"""A predicted complex as a model, with the confidence of each interface written beside it.

A structure predictor gives two things: where the chains touch, and how sure it is.  The first becomes the
table of interfaces, exactly as a deposited structure does.  The second has nowhere to go in that table
without being mistaken for something it is not, so it is written into the source of each interface, in words.

The confidence of an interface is not its strength.  A score in this package weights the pathways; a pLDDT or
a PAE says how much to believe that the interface is there at all.  Putting one in place of the other would
make a confident guess outweigh a measured contact, which is the confusion this material exists to prevent.
So nothing is written into the score column unless the user asks for it, and when they do, the source says so.
"""
from __future__ import annotations

import csv
import json
import os

from .structure import contact_residues

__all__ = ["read_pae", "interface_confidence", "write_predicted_model"]


def read_pae(path):
    """The predicted aligned error of a prediction, as (matrix, [(chain, residue)] or None for the token order).

    Reads what the common outputs carry: AlphaFold 3 writes `pae` with `token_chain_ids` and `token_res_ids`,
    older outputs write `pae` or `predicted_aligned_error` alone.
    """
    with open(path, encoding="utf-8") as f:
        d = json.load(f)
    if isinstance(d, list) and d:
        d = d[0]
    matrix = next((d[k] for k in ("pae", "predicted_aligned_error") if k in d), None)
    if matrix is None:
        raise ValueError(f"{os.path.basename(path)}: no pae or predicted_aligned_error")
    chains, residues = d.get("token_chain_ids"), d.get("token_res_ids")
    tokens = list(zip(chains, residues)) if chains and residues else None
    if tokens and len(tokens) != len(matrix):
        raise ValueError(f"{os.path.basename(path)}: {len(tokens)} tokens against a matrix of {len(matrix)}")
    return matrix, tokens


def declares_plddt(structure):
    """Does the file say that its B-factor column holds pLDDT?  Predictors declare it; a deposited entry
    carries crystallographic B-factors in the same column, and the two run in opposite directions."""
    with open(structure, encoding="utf-8", errors="ignore") as f:
        return "plddt" in f.read(400000).lower()


def interface_confidence(structure, pae=None, cutoff=5.0, names=None, bfactor_is_plddt=None):
    """Every interface of the prediction with the confidence the predictor gives it."""
    if bfactor_is_plddt is None:
        bfactor_is_plddt = declares_plddt(structure)
    if not bfactor_is_plddt:
        raise ValueError("%s does not say that its B-factor column holds pLDDT. In a deposited structure "
                         "that column holds crystallographic B-factors, which mean the opposite: high is "
                         "mobile, while high pLDDT is confident. Use moljigsaw from-structure for a deposited "
                         "entry, or pass --bfactor-is-plddt if you know this file is a prediction."
                         % os.path.basename(structure))
    from Bio.PDB import MMCIFParser, PDBParser
    touch, residue = contact_residues(structure, cutoff)
    if not touch:
        raise ValueError("%s: no two chains touch, so there is no interface to read"
                         % os.path.basename(structure))
    cif = os.path.splitext(structure)[1].lower() in (".cif", ".mmcif")
    model = next(iter((MMCIFParser(QUIET=True) if cif else PDBParser(QUIET=True))
                      .get_structure("s", structure)))
    plddt = {(ch.id, r.id[1]): max(a.get_bfactor() for a in r) for ch in model for r in ch if r.id[0] == " "}
    matrix, tokens = (pae if pae else (None, None))
    index = {t: i for i, t in enumerate(tokens)} if tokens else None
    ren = dict(names or {})
    out = []
    for (ca, cb), (ra, rb) in sorted(touch.items()):
        row = dict(chains=(ca, cb), pieces=(ren.get(ca, ca), ren.get(cb, cb)),
                   residues=(len(ra), len(rb)),
                   plddt=(_mean(plddt.get((ca, i)) for i in ra), _mean(plddt.get((cb, i)) for i in rb)))
        if matrix is not None:
            pairs = [matrix[index[(ca, i)]][index[(cb, j)]] for i in ra for j in rb
                     if index is None or ((ca, i) in index and (cb, j) in index)] if index else []
            row["pae"] = (_mean(pairs), min(pairs)) if pairs else (None, None)
        out.append(row)
    return out


def _mean(values):
    v = [x for x in values if x is not None]
    return sum(v) / len(v) if v else None


def describe(row, scored=False):
    """The sentence that goes in the source column of one interface."""
    text = "predicted interface, %d and %d residues in contact" % row["residues"]
    if row["plddt"][0] is not None:
        text += ", mean pLDDT %.1f and %.1f over them" % row["plddt"]
    if row.get("pae", (None, None))[0] is not None:
        text += ", mean PAE %.1f A across, lowest %.1f" % row["pae"]
    if scored:
        text += "; the score column holds this confidence, which is not a strength"
    return text


def write_predicted_model(structure, out, pae=None, cutoff=5.0, names=None, score_from=None, nucleus=None,
                          bfactor_is_plddt=None):
    """Writes a model whose interfaces are those of the prediction, each carrying its confidence."""
    rows = interface_confidence(structure, pae, cutoff, names, bfactor_is_plddt)
    if score_from and score_from not in ("plddt",):
        raise ValueError("the score can be taken from plddt, nothing else")
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "interfaces.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        header = ["protein_a", "protein_b", "source"] + (["score"] if score_from else [])
        w.writerow(header)
        for r in rows:
            line = [r["pieces"][0], r["pieces"][1], describe(r, bool(score_from))]
            if score_from:
                line.append("%.1f" % _mean(r["plddt"]))
            w.writerow(line)
    meta = dict(title="A predicted complex: %s" % os.path.basename(structure),
                source="a structure predictor; every interface carries the confidence given to it",
                left_out=["no rates, amounts or affinities: the model says what can exist and in which order "
                          "pieces can be added, not how fast or how often",
                          "a piece, once added, does not leave",
                          "the confidence of a predicted interface says how much to believe it is there, "
                          "not how strong it is"])
    if nucleus:
        meta["nucleus"] = nucleus
    with open(os.path.join(out, "model.json"), "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=1, ensure_ascii=False)
    return out, rows
