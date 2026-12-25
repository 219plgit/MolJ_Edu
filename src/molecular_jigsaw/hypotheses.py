"""Testing hypotheses: several models of one complex against the complexes that experiments have observed.

A hypothesis is a model.  Each model predicts which complexes can exist; an observed complex that a model does not allow
rejects it.  The comparison uses the assembly score of the research software for the hypotheses that survive, and names a
complex that would tell two surviving hypotheses apart: the next experiment to do."""
from __future__ import annotations
import json, os
from .engine import _Engine
from .engine.analyse import assembly_score
from .model import EduModel, HERE

SETS = os.path.join(HERE, "models", "hypotheses.json")
j = " + ".join


def builtin_sets():
    with open(SETS, encoding="utf-8") as f: return json.load(f)


def _allowed(model: EduModel):
    eng = _Engine(model.engine_model(scores=False)); md = eng.modular()
    return {frozenset(eng.names(m)) for m in md["order"] if md["F"][m] and bin(m).count("1") > 1}, eng


def compare(hypotheses, observed, evidence=None, title="Testing hypotheses", background=""):
    """hypotheses: [(statement, EduModel)]; observed: [(piece, ...)].  Returns the computed comparison."""
    observed = [tuple(o) for o in observed]; evidence = list(evidence or [""] * len(observed)); rows = []; allowed = []
    for statement, m in hypotheses:
        al, eng = _allowed(m); allowed.append(al); obs = []
        for o in observed:
            missing = [x for x in o if x not in m.names]
            if missing: obs.append(dict(complex=list(o), allowed=False, why="not in this model: " + ", ".join(missing))); continue
            why = eng.invalid_reason(eng.mask(o)); obs.append(dict(complex=list(o), allowed=why is None, **({"why": why} if why else {})))
        r = dict(statement=statement, model=m.name, title=m.title, observations=obs, allowed=sum(x["allowed"] for x in obs), of=len(obs))
        r["rejected_by"] = [j(x["complex"]) for x in obs if not x["allowed"]]; r["survives"] = not r["rejected_by"]
        scorable = [o for o in observed if len(o) < len(m.names)]
        try: r["assembly_score"] = assembly_score(m.engine_model(scores=False), scorable)["score"] if scorable else None
        except ValueError: r["assembly_score"] = None
        rows.append(r)
    alive = [i for i, r in enumerate(rows) if r["survives"]]; nxt = []
    for a in range(len(alive)):
        for b in range(a + 1, len(alive)):
            i, k = alive[a], alive[b]
            if set(hypotheses[i][1].names) != set(hypotheses[k][1].names): continue
            only_i = sorted(allowed[i] - allowed[k], key=lambda s: (len(s), sorted(s))); only_k = sorted(allowed[k] - allowed[i], key=lambda s: (len(s), sorted(s)))
            order = hypotheses[i][1].names
            fmt = lambda s: sorted(s, key=order.index)
            nxt.append(dict(between=[rows[i]["statement"], rows[k]["statement"]], allowed_only_by_the_first=[fmt(s) for s in only_i[:3]], allowed_only_by_the_second=[fmt(s) for s in only_k[:3]],
                            same_predictions=not only_i and not only_k))
    return dict(title=title, background=background, observed=[dict(complex=list(o), evidence=e) for o, e in zip(observed, evidence)], hypotheses=rows,
                surviving=[rows[i]["statement"] for i in alive], next_experiment=nxt)


def load_set(name):
    sets = builtin_sets()
    if name not in sets: raise ValueError(f"no built-in set of hypotheses {name!r}; available: {', '.join(sorted(sets))}")
    s = sets[name]
    return [(st, EduModel.builtin(mn)) for st, mn in s["hypotheses"]], [tuple(o.split("+")) for o in s["observed"]], s.get("evidence"), s["title"], s.get("background", "")


def _tasks(C):
    T = []; H = C["hypotheses"]
    T.append(("Predict", "For each hypothesis, say which of the observed complexes it allows.",
              " ".join(f"Hypothesis {i + 1} allows {h['allowed']} of {h['of']}" + (": all of them." if h["survives"] else ": not " + "; ".join(f"{j(o['complex'])} ({o['why']})" for o in h["observations"] if not o["allowed"]) + ".") for i, h in enumerate(H))))
    rej = [f"Hypothesis {i + 1} is rejected by {', '.join(h['rejected_by'])}." for i, h in enumerate(H) if not h["survives"]]
    T.append(("Test", "Which hypotheses do the observations reject? One observed complex that a hypothesis forbids is enough.",
              (" ".join(rej) if rej else "None: every hypothesis allows every observed complex.") + (f" Surviving: {'; '.join(C['surviving'])}." if C["surviving"] else " No hypothesis survives: the model must be revised.")))
    if C["next_experiment"]:
        parts = []
        for n in C["next_experiment"]:
            if n["same_predictions"]: parts.append(f"\"{n['between'][0]}\" and \"{n['between'][1]}\" allow exactly the same complexes: no observation of a complex can separate them.")
            else:
                a = "; ".join(j(x) for x in n["allowed_only_by_the_first"]) or "none"; b = "; ".join(j(x) for x in n["allowed_only_by_the_second"]) or "none"
                parts.append(f"Between \"{n['between'][0]}\" and \"{n['between'][1]}\": complexes allowed only by the first: {a}; only by the second: {b}. Finding one of these would reject the hypothesis that forbids it.")
        T.append(("Design", "Two hypotheses survive. Which complex, if it were looked for, would tell them apart?", " ".join(parts)))
    sc = [(i, h) for i, h in enumerate(H) if h["survives"] and h["assembly_score"] is not None]
    if len(sc) > 1:
        T.append(("Advanced", "Among the surviving hypotheses, in which are the observed complexes among the best supported of their size?",
                  "Assembly score (1 when every observed complex is the best supported of its size): " + "; ".join(f"hypothesis {i + 1}: {h['assembly_score']:.3f}" for i, h in sc) + ". A higher score is support, not proof."))
    T.append(("Discuss", "A hypothesis has survived. Is it proved?", "No. It has survived this test. Another observation may reject it, and two different hypotheses can allow the same complexes."))
    return T


def write_hypotheses(hyp, C, out):
    """hypotheses.pdf (worksheet), hypotheses_answers.pdf, hypotheses.html (with answers, for a screen reader) and hypotheses.json."""
    import html
    from matplotlib.backends.backend_pdf import PdfPages
    from .sheets import Page, FOOT
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "hypotheses.json"), "w", encoding="utf-8") as f: json.dump(C, f, indent=1, ensure_ascii=False)
    for answers in (False, True):
        with PdfPages(os.path.join(out, "hypotheses_answers.pdf" if answers else "hypotheses.pdf")) as pdf:
            p = Page(pdf, "Testing hypotheses: " + ("answer key" if answers else "worksheet"), C["title"], FOOT)
            if C["background"]: p.para(C["background"], 8.3)
            p.para("A hypothesis is a model. Each model says which complexes can exist. An experiment that finds a complex which a model forbids rejects that model.", 8.3)
            p.head("Observed in experiments")
            for o in C["observed"]: p.para("- " + j(o["complex"]) + (f": {o['evidence']}" if o["evidence"] else ""), 8.2)
            for i, (st, m) in enumerate(hyp, 1):
                p.head(f"Hypothesis {i}: {st}"); p.network(m, height=44)
            last = None
            for i, (kind, q, ans) in enumerate(_tasks(C), 1):
                if kind != last: p.head(kind); last = kind
                p.para(f"{i}. {q}", 8.2)
                if answers: p.para(ans, 8.0, indent=5, color="#0d4f4f")
                else: p.lines(3)
            p.close()
    e = html.escape; L = ["<!doctype html>", '<html lang="en"><head><meta charset="utf-8">', f"<title>{e(C['title'])}</title>",
                          "<style>body{font-family:Arial,Helvetica,sans-serif;font-size:1.25rem;line-height:1.6;max-width:44rem;margin:2rem auto;padding:0 1rem;color:#000;background:#fff}.answer{border-left:0.4rem solid #000;padding-left:0.8rem}</style></head><body>",
                          f"<h1>Testing hypotheses: {e(C['title'])}</h1>", f"<p>{e(C['background'])}</p>", "<h2>Observed in experiments</h2>", "<ul>" + "".join(f"<li>{e(j(o['complex']))}: {e(o['evidence'])}</li>" for o in C["observed"]) + "</ul>"]
    for i, (st, m) in enumerate(hyp, 1):
        em = m.engine_model()
        L.append(f"<h2>Hypothesis {i}: {e(st)}</h2><p>Interfaces: {e('; '.join(j(x) for x in em.interfaces))}." + (f" Rules: {e('; '.join(' or '.join(g) + ' before ' + a for g, a in m.dependencies))}." if m.dependencies else "") + "</p>")
    for i, (kind, q, ans) in enumerate(_tasks(C), 1): L += [f"<h2>{e(kind)}</h2>", f"<p>{i}. {e(q)}</p>", f'<p class="answer">Answer: {e(ans)}</p>']
    with open(os.path.join(out, "hypotheses.html"), "w", encoding="utf-8") as f: f.write("\n".join(L + ["</body></html>"]) + "\n")
