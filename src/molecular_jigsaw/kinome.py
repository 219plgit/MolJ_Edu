"""From predicted kinase-substrate sites to two rival models of a complex, for the observations to decide.

A predictor of kinase signalling says that a kinase phosphorylates a residue of a protein.  It does not say
whether phosphorylating that residue opens or closes an interface, and it says nothing about the interfaces
themselves.  What can be computed is where the site falls: a residue that lies in the contact between two
chains is a candidate regulator of that interface, one that lies away from every contact is not.

So this writes two models of the same complex, one in which the modification is needed before the interface
can form and one in which it forbids the interface, and leaves the choice to the complexes that experiments
have observed -- which is what ``moljigsaw hypotheses`` already decides.

The sites are read from a table the user has downloaded, with columns ``chain``, ``residue`` and ``kinase``
and, when the predictor gives them, ``probability`` and ``trust``.  Nothing is shipped with this package.
"""
from __future__ import annotations

import csv
import json
import os

from .structure import contact_residues

__all__ = ["read_sites", "place_sites", "write_rival_models"]

PHOSPHORYLATABLE = {"SER", "THR", "TYR"}


def read_sites(path):
    """The predicted sites, as [{chain, residue, kinase, probability, trust}]."""
    with open(path, newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    out = []
    for i, r in enumerate(rows, 2):
        missing = [c for c in ("chain", "residue", "kinase") if not (r.get(c) or "").strip()]
        if missing:
            raise ValueError(f"{path} line {i}: no {', '.join(missing)}")
        out.append(dict(chain=r["chain"].strip(), residue=int(r["residue"]), kinase=r["kinase"].strip(),
                        probability=float(r["probability"]) if (r.get("probability") or "").strip() else None,
                        trust=(r.get("trust") or "").strip() or None))
    if not out:
        raise ValueError(f"{path}: no site")
    return out


def place_sites(structure, sites, cutoff=5.0, names=None):
    """Each site against the interfaces of the structure, after checking that the numbering agrees.

    A site whose residue in the structure cannot carry a phosphate means the two numberings differ -- the
    commonest fault in this kind of join, and a silent one -- so it is an error, not a warning.
    """
    touch, residue = contact_residues(structure, cutoff)
    ren = dict(names or {})
    placed = []
    for s in sites:
        if s["chain"] not in residue:
            raise ValueError("chain %s is not in %s, or is too short to be a piece"
                             % (s["chain"], os.path.basename(structure)))
        here = residue[s["chain"]].get(s["residue"])
        if here is None:
            raise ValueError("chain %s has no residue %d in %s: the site is not in the structure, either "
                             "because that part is disordered or because the numbering differs"
                             % (s["chain"], s["residue"], os.path.basename(structure)))
        if here.upper() not in PHOSPHORYLATABLE:
            raise ValueError("chain %s residue %d is %s in %s, which takes no phosphate: the numbering of the "
                             "sites and of the structure differ"
                             % (s["chain"], s["residue"], here.title(), os.path.basename(structure)))
        inside = []
        for (ca, cb), (ra, rb) in touch.items():
            if (s["chain"] == ca and s["residue"] in ra) or (s["chain"] == cb and s["residue"] in rb):
                inside.append((ca, cb))
        placed.append(dict(site=s, residue_name=here.title(),
                           interfaces=[(ren.get(a, a), ren.get(b, b)) for a, b in sorted(inside)]))
    interfaces = [(ren.get(a, a), ren.get(b, b)) for a, b in sorted(touch)]
    return dict(structure=os.path.basename(structure), interfaces=interfaces, placed=placed,
                piece={c: ren.get(c, c) for c in residue},
                regulated=[p for p in placed if p["interfaces"]],
                elsewhere=[p for p in placed if not p["interfaces"]])


def _model(out, interfaces, title, source, rules, ask, nucleus=None):
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "interfaces.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["protein_a", "protein_b", "source"])
        w.writerows([a, b, s] for a, b, s in interfaces)
    if rules:
        with open(os.path.join(out, "rules.csv"), "w", newline="", encoding="utf-8") as f:
            w = csv.writer(f)
            w.writerow(["rule", "first", "second", "reason"])
            w.writerows(rules)
    meta = dict(title=title, source=source, ask=ask,
                left_out=["no rates, amounts or affinities: the model says what can exist and in which order "
                          "pieces can be added, not how fast or how often",
                          "a piece, once added, does not leave",
                          "a predicted site in an interface is a candidate rule, not evidence that the "
                          "modification regulates that interface"])
    if nucleus:
        meta["nucleus"] = nucleus
    with open(os.path.join(out, "model.json"), "w", encoding="utf-8") as f:
        json.dump(meta, f, indent=1, ensure_ascii=False)
    return out


def write_rival_models(placement, out, nucleus=None):
    """Two model directories for the same complex: the modification opens the interface, or closes it.

    The modification is a piece, as in the models supplied with this package, and the kinase is named in the
    reason rather than drawn as a piece: the predictor says who adds the phosphate, not that the kinase stays.
    """
    reg = placement["regulated"]
    if not reg:
        raise ValueError("no predicted site falls in an interface of %s, so there is nothing to decide"
                         % placement["structure"])
    base = [(a, b, "interface of %s" % placement["structure"]) for a, b in placement["interfaces"]]
    name = {id(p): ("phosphate" if len(reg) == 1 else "phosphate(%s%d)" % (p["residue_name"], p["site"]["residue"]))
            for p in reg}
    made = {}
    for kind, rule in (("opens", "dependency"), ("closes", "competition")):
        interfaces, rules = list(base), []
        for p in reg:
            s, ph = p["site"], name[id(p)]
            substrate = placement["piece"][s["chain"]]
            why = "%s is predicted to phosphorylate %s%d of %s" % (s["kinase"], p["residue_name"],
                                                                   s["residue"], substrate)
            if s["probability"] is not None:
                why += " (probability %.2f%s)" % (s["probability"], ", trust %s" % s["trust"] if s["trust"] else "")
            interfaces.append((substrate, ph, why))
            for a, b in p["interfaces"]:
                rules.append([rule, ph, b if a == substrate else a, why])
        seen, uniq = set(), []
        for a, b, src in interfaces:
            if a != b and frozenset((a, b)) not in seen:
                seen.add(frozenset((a, b)))
                uniq.append((a, b, src))
        made[kind] = _model(os.path.join(out, kind), uniq,
                            "The modification %s the interface" % kind,
                            "interfaces of %s, sites from a predictor of kinase signalling" % placement["structure"],
                            rules, ask=["%s+%s" % (a, b) for a, b in placement["interfaces"][:3]], nucleus=nucleus)
    return made
