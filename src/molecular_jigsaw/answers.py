"""Every answer of a pack, computed with the exact calculation of PCJ."""
from __future__ import annotations
from .engine import analyse, symmetry, _Engine
from .model import EduModel

MAX_LISTED = 60


def _orders(eng, nuc, limit=MAX_LISTED):
    """The allowed binding orders from the nucleus, as lists of names (None when there are more than `limit`)."""
    if not nuc["total"] or nuc["total"] > limit: return None
    out = []
    def walk(s, path):
        if s == eng.full: out.append(path); return
        for t in nuc["nxt"][s]:
            if nuc["down"][t]: walk(t, path + [eng.m.names[(t ^ s).bit_length() - 1]])
    walk(nuc["s0"], [eng.m.names[nuc["s0"].bit_length() - 1]])
    return out


def _maximal(em):
    """The allowed subcomplexes that are not part of a larger allowed one: what the pieces can finally make."""
    eng = _Engine(em); md = eng.modular(); ok = [m for m in md["order"] if md["F"][m]]
    return [eng.names(m) for m in ok if not any(m != o and m & o == m for o in ok)]


def _last_join(eng):
    """The ways of cutting the whole complex in two allowed parts, by the size of the smaller part, with the number
    of assembly trees whose last join is that cut. Read backwards, the last join is the first loss."""
    md = eng.modular(); valid, EC, F = md["valid"], md["EC"], md["F"]; m = eng.full
    anchor = m & -m; rest = m ^ anchor; sub = rest; rows = {}
    while True:
        a = sub | anchor; b = m ^ a
        if b and valid[a] and valid[b] and EC[m] - EC[a] - EC[b] and F[a] and F[b]:
            k = min(bin(a).count("1"), bin(b).count("1")); r = rows.setdefault(k, [0, 0]); r[0] += 1; r[1] += F[a] * F[b]
        if sub == 0: break
        sub = (sub - 1) & rest
    assert sum(r[1] for r in rows.values()) == F[m]
    return [dict(smaller_part=k, cuts=c, trees=t, of_trees=F[m]) for k, (c, t) in sorted(rows.items())]


def compute(model: EduModel) -> dict:
    em = model.engine_model(); eng = _Engine(em); plain = model.engine_model(scores=False)
    rep = analyse(plain, nucleus=model.nucleus, intermediates=model.ask, remove_each_interface=len(em.interfaces) <= 24)
    out = dict(model=dict(name=model.name, title=model.title, pieces=[dict(name=p.name, kind=p.kind) for p in model.pieces],
                          interfaces=[list(e) for e in em.interfaces], dependencies=[[list(g), a] for g, a in model.dependencies],
                          competitions=[list(c) for c in model.competitions], nucleus=model.nucleus),
               summary=rep["summary"], loops=rep["summary"]["independent_loops"])
    out["complete_complex_forms"] = "complete_complex" not in rep["summary"]
    if not out["complete_complex_forms"]: out["why_not"] = rep["summary"]["complete_complex"][len("cannot form: "):]
    if model.nucleus:
        nuc = eng.nucleated(model.nucleus)
        out["binding_orders"] = dict(nucleus=model.nucleus, allowed=rep["nucleated"]["allowed_binding_orders"], conceivable=rep["nucleated"]["conceivable_binding_orders"], listed=_orders(eng, nuc))
    md = eng.modular(); allowed = [m for m in md["order"] if md["F"][m]]
    out["assembly_trees"] = rep["modular"]["assembly_trees"]
    out["allowed_subcomplexes"] = dict(number=len(allowed), listed=[eng.names(m) for m in allowed] if len(allowed) <= MAX_LISTED else None)
    out["largest_complexes"] = _maximal(plain)
    out["scores_can_rank_trees"] = bool(out["loops"]) and out["assembly_trees"] > 1
    asked = []
    for r in rep.get("intermediates", []):
        a = dict(pieces=r["subunits"], trees=r["modular"]["trees_containing_it"], of_trees=r["modular"]["of"])
        if "excluded_because" in r["modular"]: a["why_no_tree"] = r["modular"]["excluded_because"]
        if "nucleated" in r:
            a["orders"] = r["nucleated"]["orders_through_it"]; a["of_orders"] = r["nucleated"]["of"]
            if "excluded_because" in r["nucleated"]: a["why_no_order"] = r["nucleated"]["excluded_because"]
        mask = eng.mask(r["subunits"]); a["can_exist"] = eng.invalid_reason(mask) is None
        if not a["can_exist"]: a["why_it_cannot_exist"] = eng.invalid_reason(mask)
        asked.append(a)
    out["asked"] = asked
    if em.scores and out["assembly_trees"]:
        rs = analyse(em, nucleus=None, intermediates=model.ask)
        out["with_scores"] = dict(effective_number_of_trees=rs["modular"].get("effective_number_of_trees_with_scores"),
                                  supports=[dict(pieces=r["subunits"], without=r["modular"]["support"], with_scores=r["modular"].get("support_with_scores")) for r in rs.get("intermediates", [])])
    removed = []
    for gone in model.remove:
        p = analyse(plain, nucleus=model.nucleus, unavailable=list(gone))["perturbation"]
        reduced, _ = plain.without_subunits(list(gone))
        removed.append(dict(removed=list(gone), blocked_by_dependencies=p["blocked_by_dependencies"], largest_complexes_that_still_form=_maximal(reduced) if reduced.names else [],
                            largest_complex_from_nucleus=p.get("largest_complex_from_nucleus"), trees_of_the_rest=p.get("trees_building_the_rest")))
    out["removed"] = removed
    if "each_interface_removed" in rep:
        out["each_interface_removed"] = [dict(interface=r["interface"], binding_orders=r.get("allowed_binding_orders"), assembly_trees=r.get("assembly_trees")) for r in rep["each_interface_removed"]]
    if model.same and out["assembly_trees"]:
        sy = symmetry(em, same=model.same, subcomplexes=model.ask)
        out["identical_pieces"] = dict(groups=model.same, symmetries=sy["symmetries"], trees_up_to_symmetry=sy["trees_up_to_symmetry"],
                                       classes=[dict(pieces=c["subunits"], copies=len(c["copies"]), one_copy=c["support_one_copy"], any_copy=c["support_any_copy"]) for c in sy["classes"] if c["kind"] == "asked"])
    if model.take_apart and out["complete_complex_forms"] and out["assembly_trees"]:
        out["last_join"] = _last_join(_Engine(plain))
    out["left_out"] = list(model.left_out)
    return out
