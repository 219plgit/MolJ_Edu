"""moljigsaw: teaching material for the assembly of protein complexes."""
from __future__ import annotations
import argparse, json, os, sys
from . import __version__
from .model import EduModel, builtin_names
from .answers import compute


def _bed(text):
    """A bed given as WIDTHxHEIGHT in millimetres."""
    try:
        w, h = (float(v) for v in str(text).lower().split("x"))
    except ValueError:
        raise SystemExit("--bed wants two sizes in mm, as 220x220, not %r" % text)
    if w <= 0 or h <= 0: raise SystemExit("--bed wants two sizes in mm, as 220x220, not %r" % text)
    return (w, h)


def write_pack(model: EduModel, out, accessible=False, solid=False, bed=None, stage=4):
    from .pieces import write_pieces
    from .sheets import write_card, write_worksheet
    # A pack has two halves.  What a class is handed goes in student/, and everything that gives an answer
    # away -- the key, the notes for the leader, the pieces with their rules printed on them, the spectrum --
    # goes in teacher/, with the files for making the material.  A teacher can hand over one folder whole.
    student, teacher = os.path.join(out, "student"), os.path.join(out, "teacher")
    os.makedirs(student, exist_ok=True); os.makedirs(teacher, exist_ok=True); A = compute(model)
    with open(os.path.join(teacher, "answers.json"), "w", encoding="utf-8") as f: json.dump(A, f, indent=1, ensure_ascii=False)
    write_pieces(model, os.path.join(student, "pieces.pdf"))
    write_pieces(model, os.path.join(teacher, "pieces_with_rules.pdf"), teacher=True)
    write_card(model, A, os.path.join(student, "card.pdf"), os.path.join(teacher, "card_notes.pdf"), stage)
    write_worksheet(model, A, os.path.join(student, "worksheet.pdf"), stage=stage)
    write_worksheet(model, A, os.path.join(teacher, "answers.pdf"), answers=True, stage=stage)
    # the spectrum ranks the constructions from a nucleus: it needs one, and the complex must form from it
    if stage >= 4 and A.get("binding_orders", {}).get("allowed"):
        from .spectrum import write_spectrum
        write_spectrum(model, os.path.join(teacher, "spectrum.pdf"))   # it is an answer, not an exercise
        from .flow import LIMIT, flow_graph, write_flow                # and so is the flow, where it can be drawn
        g = flow_graph(model)
        if len(g["states"]) <= LIMIT: write_flow(model, os.path.join(teacher, "flow.pdf"), g)
    if accessible:
        from .accessible import write_accessible
        write_accessible(model, A, student, teacher, stage)
    if solid:
        from .accessible import write_solids
        from .plate import write_plates
        write_solids(model, os.path.join(teacher, "print", "stl"))     # one file per piece, to reprint one
        write_plates(model, os.path.join(teacher, "print"), bed)       # the whole set arranged on a bed
    return A


def line(A):
    bo = A.get("binding_orders"); s = f"{A['model']['title']}: "
    if not A["complete_complex_forms"]: return s + f"the complete complex cannot form; {A['allowed_subcomplexes']['number']} allowed subcomplexes"
    return s + (f"{bo['allowed']} of {bo['conceivable']} binding orders from {bo['nucleus']}, " if bo else "") + f"{A['assembly_trees']} assembly trees, {A['loops']} loop(s)"


def main(argv=None):
    ap = argparse.ArgumentParser(prog="moljigsaw", description="Molecular Jigsaw generates printable pieces, worksheets and answer keys from assembly models.")
    ap.add_argument("--version", action="version", version="Molecular Jigsaw " + __version__)
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("list", help="the built-in models")
    p = sub.add_parser("pack", help="write the pack of a model"); p.add_argument("model", help="a built-in model or a directory with interfaces.csv"); p.add_argument("out")
    p.add_argument("--accessible", action="store_true", help="also write pieces for touch and low vision: large print, cutting lines (SVG), 3D files (STL), pages for a screen reader")
    p.add_argument("--solid", action="store_true", help="also write the pieces for a 3D printer: plates (3MF), one STL per piece, and the settings the geometry requires")
    p.add_argument("--bed", default="220x220", help="bed of the printer in mm, for arranging the plates (default 220x220)")
    p.add_argument("--stage", type=int, default=4, choices=(1, 2, 3, 4),
                   help="how far along the progression the sheets go: 1 what can happen, 2 what the evidence forbids, 3 what a perturbation changes, 4 judging an answer (default, the whole sheet)")
    p = sub.add_parser("answers", help="print the computed answers of a model"); p.add_argument("model")
    p = sub.add_parser("from-structure", help="from a structure of the Protein Data Bank or a predicted model to a pack")
    p.add_argument("structure"); p.add_argument("out"); p.add_argument("--names", default="", help="names for the chains, e.g. A=alpha1,B=beta1"); p.add_argument("--nucleus"); p.add_argument("--title"); p.add_argument("--accessible", action="store_true")
    p.add_argument("--cutoff", type=float, default=5.0)
    p = sub.add_parser("from-table", help="from a table of interfaces (one pair per row) to a pack"); p.add_argument("table"); p.add_argument("out"); p.add_argument("--nucleus"); p.add_argument("--title"); p.add_argument("--accessible", action="store_true")
    p = sub.add_parser("hypotheses", help="test several models of one complex against the complexes that experiments have observed")
    p.add_argument("set", help="a built-in set of hypotheses (see 'moljigsaw list'), or 'custom' with --model and --observed"); p.add_argument("out")
    p.add_argument("--model", action="append", default=[], help="a model (built-in name or directory); repeat for each hypothesis"); p.add_argument("--observed", action="append", default=[], help="a complex seen in experiments, e.g. A+B; repeat")
    p = sub.add_parser("spectrum", help="one sheet with every construction of the complex, ranked, and what a simple sampler would make of them")
    p.add_argument("model"); p.add_argument("out", help="the PDF to write")
    p = sub.add_parser("flow", help="one sheet with the partial complexes and the share of constructions that pass through each step")
    p.add_argument("model"); p.add_argument("out", help="the PDF to write")
    p = sub.add_parser("wl", help="colour the pieces by Weisfeiler-Lehman refinement, and what the colouring cannot separate")
    p.add_argument("model"); p.add_argument("out", help="the PDF to write"); p.add_argument("--against", help="a second model to compare the colours with")
    p = sub.add_parser("shapley", help="divide the support of a subcomplex between the interfaces that carry it, exactly")
    p.add_argument("model"); p.add_argument("out", help="the PDF to write"); p.add_argument("--subcomplex", help="e.g. alpha1+beta1; the first asked subcomplex of the model by default")
    p.add_argument("--draws", type=int, default=20, help="random orders for the estimate shown beside the exact division; 0 leaves it out")
    p = sub.add_parser("from-prediction", help="a predicted complex as a model, with the confidence of each interface written beside it")
    p.add_argument("structure"); p.add_argument("out"); p.add_argument("--pae", help="the JSON of the prediction, if it has one")
    p.add_argument("--names", default="", help="names for the chains, e.g. A=eIF4E,B=4E-BP1"); p.add_argument("--nucleus")
    p.add_argument("--cutoff", type=float, default=5.0)
    p.add_argument("--score-from", choices=["plddt"], help="also put the confidence in the score column, which weights the pathways: ask for this only if you mean it")
    p.add_argument("--bfactor-is-plddt", action="store_true", help="the file is a prediction whose B-factor column holds pLDDT, even though it does not say so")
    p = sub.add_parser("kinome", help="place predicted kinase-substrate sites in the interfaces of a structure and write the two rival models they leave open")
    p.add_argument("structure"); p.add_argument("sites", help="a table you downloaded: chain, residue, kinase and, when given, probability and trust")
    p.add_argument("out"); p.add_argument("--names", default="", help="names for the chains, e.g. A=4E-BP1,B=eIF4E"); p.add_argument("--nucleus"); p.add_argument("--cutoff", type=float, default=5.0)
    p = sub.add_parser("check", help="recompute the answers of every built-in model and compare them with the stored values")
    from .probability_tree import MODELS, report
    p = sub.add_parser("probability", help="evaluate a teaching probability tree and exact outcome attribution")
    p.add_argument("model", choices=sorted(MODELS)); p.add_argument("--set", action="append", default=[], metavar="PARAM=VALUE")
    p.add_argument("--library", help="path to original Genewein-derived Python library")
    p.add_argument("--observe"); p.add_argument("--intervene"); p.add_argument("--counterfactual", action="store_true"); p.add_argument("--out", help="export tactile event tiles and accessible materials")
    p = sub.add_parser("assembly-probability", help="derive a probability tree directly from binding rules")
    p.add_argument("model"); p.add_argument("--pair", nargs=2, required=True, metavar=("FIRST","SECOND"))
    p.add_argument("--policy", choices=("next","complete"), default="next")
    p.add_argument("--weight", action="append", default=[], metavar="PIECE=VALUE", help="hypothetical relative selection weight; next policy only")
    p.add_argument("--out", help="export accessible teaching pack and compact tree PDF")
    p.add_argument("--library", help="path to supplied Genewein-derived Python library")
    p.add_argument("--observe"); p.add_argument("--intervene"); p.add_argument("--counterfactual", action="store_true")
    p = sub.add_parser("evidence-probability", help="integrate condition-matched next-event measurement counts")
    p.add_argument("model"); p.add_argument("measurements", help="CSV of classified next-event counts and calibration")
    p.add_argument("--pair", nargs=2, required=True, metavar=("FIRST","SECOND"))
    p.add_argument("--condition", required=True, help="exact condition label; different conditions are not pooled")
    p.add_argument("--alpha", type=float, default=1.0, help="symmetric Dirichlet prior (default 1)")
    p.add_argument("--unmeasured", choices=("fixed","prior"), default="fixed", help="hold unmeasured branches uniform or propagate prior uncertainty")
    p.add_argument("--draws",type=int,default=1500)
    p.add_argument("--seed",type=int,default=17)
    p.add_argument("--library", help="optional Genewein-derived Python library for posterior-mean comparison")
    p.add_argument("--out", help="save JSON, accessible HTML and comparison PDF")
    p = sub.add_parser("conservation", help="generate the cross-species haemoglobin conservation activity")
    p.add_argument("case", choices=["haemoglobin"]); p.add_argument("out")
    a = ap.parse_args(argv)
    try:
        if a.cmd == "conservation":
            from .conservation import write_materials
            data = write_materials(a.out)
            print(json.dumps({"reference": data["reference"], "contact_presence": data["contact_presence"]}, indent=2))
        elif a.cmd == "evidence-probability":
            from .evidence_probability import run, write_report
            from .causal import load_library
            lib=load_library(a.library) if a.library else None
            data=run(EduModel.load(a.model),a.pair,a.measurements,a.condition,a.alpha,a.unmeasured,a.draws,a.seed,lib)
            if a.out: write_report(data,a.out)
            print(json.dumps(data,indent=2))
        elif a.cmd == "assembly-probability":
            from .assembly_probability import AssemblyTree, attribution
            model=EduModel.load(a.model); weights=dict(x.split("=",1) for x in a.weight)
            tree=AssemblyTree(model,a.pair,a.policy,weights)
            data=tree.report()
            if weights: data["attribution"]=attribution(model,a.pair,weights)
            if a.library:
                from .causal import load_library
                data["library_comparison"]=tree.compare_library(load_library(a.library),a.observe,a.intervene,a.counterfactual)
            elif a.observe or a.intervene or a.counterfactual:
                raise ValueError("Reference-library queries require --library")
            if a.out:
                from .assembly_probability_materials import export
                export(model,a.pair,a.out,a.policy,weights)
            print(json.dumps(data,default=str,indent=2))
        elif a.cmd == "probability":
            if a.out:
                from .probability_materials import export
                export(a.model,a.out)
            if a.library:
                from .causal import load_library, query
                if a.set: raise ValueError("--set is separate from causal queries")
                print(json.dumps(query(load_library(a.library),a.model,a.observe,a.intervene,a.counterfactual),indent=2))
            else:
                if a.observe or a.intervene or a.counterfactual: raise ValueError("Causal queries require --library")
                print(json.dumps(report(a.model, dict(x.split("=",1) for x in a.set)), default=float, indent=2))
        elif a.cmd == "list":
            for n in builtin_names(): print(f"{n:22s} {EduModel.builtin(n).title}")
            from .hypotheses import builtin_sets
            print("\nsets of hypotheses (moljigsaw hypotheses NAME OUT):")
            for n, s in builtin_sets().items(): print(f"{n:22s} {s['title']}")
        elif a.cmd == "pack": print(line(write_pack(EduModel.load(a.model), a.out, a.accessible, a.solid, _bed(a.bed), a.stage)), "->", a.out)
        elif a.cmd == "answers": json.dump(compute(EduModel.load(a.model)), sys.stdout, indent=1, ensure_ascii=False); print()
        elif a.cmd in ("from-structure", "from-table"):
            from .structure import model_from_structure, model_from_table
            md = os.path.join(a.out, "model")
            if a.cmd == "from-structure": model_from_structure(a.structure, md, dict(x.split("=", 1) for x in a.names.split(",") if x), a.nucleus, a.title, a.cutoff)
            else: model_from_table(a.table, md, a.nucleus, a.title)
            print(line(write_pack(EduModel.from_dir(md), a.out, a.accessible)), "->", a.out); print("The model is in", md, "- add rules.csv for binding dependencies and competitions, then run: moljigsaw pack", md, "OUT")
        elif a.cmd == "hypotheses":
            from .hypotheses import compare, load_set, write_hypotheses
            if a.set == "custom":
                if len(a.model) < 2 or not a.observed: raise ValueError("custom hypotheses need at least two --model and one --observed")
                ms = [EduModel.load(x) for x in a.model]; hyp = [(m.title, m) for m in ms]; C = compare(hyp, [tuple(o.split("+")) for o in a.observed])
            else:
                hyp, obs, ev, title, bg = load_set(a.set); C = compare(hyp, obs, ev, title, bg)
            write_hypotheses(hyp, C, a.out)
            print(f"{C['title']}: {len(C['surviving'])} of {len(hyp)} hypotheses survive {len(C['observed'])} observation(s) -> {a.out}")
        elif a.cmd == "spectrum":
            from .spectrum import order_spectrum, write_spectrum
            m = EduModel.load(a.model); sp = order_spectrum(m); write_spectrum(m, a.out, sp)
            print("%s: %d constructions from %s, spread over %.1f as they should be and over %.1f by a simple sampler -> %s"
                  % (m.title, sp["total"], sp["nucleus"], sp["effective_wanted"], sp["effective_naive"], a.out))
        elif a.cmd == "flow":
            from .flow import write_flow
            m = EduModel.load(a.model); g = write_flow(m, a.out)
            print("%s: %d binding orders through %d partial complexes and %d steps -> %s"
                  % (m.title, g["total"], len(g["states"]), len(g["edges"]), a.out))
        elif a.cmd == "wl":
            from .wl import colours_agree, refine, write_wl
            m = EduModel.load(a.model); o = EduModel.load(a.against) if a.against else None
            write_wl(m, a.out, o, compute(m) if o else None, compute(o) if o else None)
            msg = "%s: %d colour(s) over %d pieces" % (m.title, len(set(refine(m)[-1].values())), len(m.names))
            if o: msg += "; the colouring %s tell it apart from %s" % ("cannot" if colours_agree(m, o)[0] else "does", o.name)
            print(msg, "->", a.out)
        elif a.cmd == "shapley":
            from .shapley import interface_shapley, sampled_shapley, write_shapley
            m = EduModel.load(a.model); want = tuple(a.subcomplex.split("+")) if a.subcomplex else None
            ex = interface_shapley(m, want)
            sm = sampled_shapley(m, want, a.draws) if a.draws else None
            write_shapley(m, a.out, ex, sm, a.draws)
            print("%s: support %.4f of %s divided over %d interfaces, %d sets tried -> %s"
                  % (m.title, ex["support"], "+".join(ex["subcomplex"]), len(ex["interfaces"]), ex["sets"], a.out))
        elif a.cmd == "from-prediction":
            from .prediction import read_pae, write_predicted_model
            out, rows = write_predicted_model(a.structure, a.out, read_pae(a.pae) if a.pae else None,
                                              a.cutoff, dict(x.split("=", 1) for x in a.names.split(",") if x),
                                              a.score_from, a.nucleus, a.bfactor_is_plddt or None)
            for r in rows:
                print("%s-%s: %d and %d residues%s%s" % (r["pieces"][0], r["pieces"][1], r["residues"][0], r["residues"][1],
                      "" if r["plddt"][0] is None else ", pLDDT %.1f/%.1f" % r["plddt"],
                      "" if r.get("pae", (None,))[0] is None else ", PAE %.1f" % r["pae"][0]))
            print("%d interface(s) -> %s. The confidence is in the source column; it is not a strength." % (len(rows), out))
        elif a.cmd == "kinome":
            from .kinome import place_sites, read_sites, write_rival_models
            pl = place_sites(a.structure, read_sites(a.sites), a.cutoff,
                             dict(x.split("=", 1) for x in a.names.split(",") if x))
            for x in pl["placed"]:
                s = x["site"]
                print("%s %s%d, %s: %s" % (pl["piece"][s["chain"]], x["residue_name"], s["residue"], s["kinase"],
                      "in " + ", ".join("%s-%s" % i for i in x["interfaces"]) if x["interfaces"] else "in no interface"))
            made = write_rival_models(pl, a.out, a.nucleus)
            print("%d of %d sites fall in an interface; two rival models written to %s and %s."
                  % (len(pl["regulated"]), len(pl["placed"]), made["opens"], made["closes"]))
        elif a.cmd == "check":
            from .check import check
            return check()
    except (ValueError, OSError) as e:
        print(f"moljigsaw: {e}", file=sys.stderr); return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
