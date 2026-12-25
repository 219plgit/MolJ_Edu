"""Recomputes the answers of every built-in model and compares them with the stored values (models/expected.json)."""
from __future__ import annotations
import json, os
from .model import EduModel, builtin_names, HERE
from .answers import compute

EXPECTED = os.path.join(HERE, "models", "expected.json")


def key_numbers(A):
    bo = A.get("binding_orders")
    out = dict(loops=A["loops"], complete_complex_forms=A["complete_complex_forms"], binding_orders=[bo["allowed"], bo["conceivable"]] if bo else None, assembly_trees=A["assembly_trees"],
                allowed_subcomplexes=A["allowed_subcomplexes"]["number"], asked=[[a["pieces"], a.get("orders"), a["trees"], a["can_exist"]] for a in A["asked"]],
                removed=[[r["removed"], r["largest_complexes_that_still_form"]] for r in A["removed"]], trees_up_to_symmetry=A.get("identical_pieces", {}).get("trees_up_to_symmetry"))
    if "last_join" in A: out["last_join"] = [[r["smaller_part"], r["cuts"], r["trees"]] for r in A["last_join"]]
    return out


def check(verbose=True):
    exp = json.load(open(EXPECTED, encoding="utf-8")); bad = 0
    for n in builtin_names():
        got = json.loads(json.dumps(key_numbers(compute(EduModel.builtin(n))))); ok = got == exp.get(n); bad += not ok
        if verbose: print(("ok       " if ok else "DIFFERENT") + f" {n}")
    from .hypotheses import builtin_sets, load_set, compare
    for n in builtin_sets():
        hyp, obs, ev, title, bg = load_set(n); C = compare(hyp, obs, ev, title, bg)
        got = [[h["model"], h["allowed"], h["of"], h["rejected_by"]] for h in C["hypotheses"]]; ok = got == exp.get("hypotheses", {}).get(n); bad += not ok
        if verbose: print(("ok       " if ok else "DIFFERENT") + f" hypotheses: {n}")
    if verbose: print(f"{len(builtin_names()) - bad} of {len(builtin_names())} built-in models give the stored answers; the sets of hypotheses were compared as well")
    return 1 if bad else 0
