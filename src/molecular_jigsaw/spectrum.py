"""The spectrum of constructions: every way of building the complex, ranked by weight, on one sheet.

Two distributions over the same orders, both exact, no sampling:

* the one we want -- every allowed binding order equally likely, or, when the model gives abundances, each
  order with the probability of drawing its subunits in that sequence;
* the one a naive sampler produces -- at each step choose uniformly among the subunits that can be added and
  still complete the complex.

They differ, and the reason is the lesson: paths through states with few continuations are visited more often
than their share.  Weighting the choice by the number of completions of each next state recovers the first
distribution exactly, which is the flow-matching condition of a GFlowNet, met here by counting instead of by
training.  `check_flow_policy` asserts it.
"""
from __future__ import annotations

import math

from .engine import _Engine
from .model import EduModel

__all__ = ["order_spectrum", "check_flow_policy", "effective_number", "write_spectrum"]


def effective_number(probabilities):
    """exp of the entropy: how many constructions the spectrum is spread over."""
    return math.exp(-sum(p * math.log(p) for p in probabilities if p > 0))


def order_spectrum(model: EduModel):
    """Returns {orders: [(names, wanted, naive)], total, abundance, effective_*}; `names` begins at the nucleus."""
    if not model.nucleus:
        raise ValueError(f"{model.name}: a spectrum of binding orders needs a nucleus in the model")
    em = model.engine_model(scores=False)
    eng = _Engine(em)
    nuc = eng.nucleated(model.nucleus)
    if not nuc["total"]:
        raise ValueError(f"{model.name}: no binding order from {model.nucleus} builds the complete complex")
    ab = dict(em.abundance) if em.abundance else None
    rows = []

    def walk(s, path, wanted, naive):
        if s == eng.full:
            rows.append((tuple(path), wanted, naive))
            return
        good = [t for t in nuc["nxt"][s] if nuc["down"][t]]
        share = {t: ab.get(eng.m.names[(t ^ s).bit_length() - 1], 1.0) for t in good} if ab else None
        total = sum(share.values()) if ab else None
        for t in good:
            u = (t ^ s).bit_length() - 1
            # without abundances the next state is taken in proportion to its completions, which spreads the
            # probability evenly over the complete orders
            w = share[t] / total if ab else nuc["down"][t] / nuc["down"][s]
            walk(t, path + [eng.m.names[u]], wanted * w, naive / len(good))

    walk(nuc["s0"], [model.nucleus], 1.0, 1.0)
    rows.sort(key=lambda r: (-r[1], -r[2], r[0]))
    for name, column in (("wanted", 1), ("naive", 2)):
        got = sum(r[column] for r in rows)
        assert abs(got - 1.0) < 1e-9, "the %s distribution sums to %.12f" % (name, got)
    if not ab:
        assert all(abs(r[1] - 1.0 / nuc["total"]) < 1e-12 for r in rows), "the completions do not spread evenly"
    return dict(model=model.name, nucleus=model.nucleus, total=len(rows), abundance=bool(ab), orders=rows,
                effective_wanted=effective_number([r[1] for r in rows]),
                effective_naive=effective_number([r[2] for r in rows]))


def check_flow_policy(model: EduModel):
    """The flow-matching check, run on the model itself: counting completions gives the wanted distribution."""
    sp = order_spectrum(model)
    if sp["abundance"]:
        return None
    worst = max(abs(w - 1.0 / sp["total"]) for _, w, _ in sp["orders"])
    return dict(orders=sp["total"], largest_difference=worst,
                naive_is_different=abs(sp["effective_naive"] - sp["total"]) > 1e-6)


# ---- the printed sheet -------------------------------------------------------------------------
BAR_WANTED, BAR_NAIVE = "#1b6e53", "#8c2d04"
LABELLED = 20            # above this many constructions the sheet draws the ranked curve instead of bars


def plt_rect(x, y, w, h, color, edge="none"):
    from matplotlib.patches import Rectangle
    return Rectangle((x, y), max(w, 0.0), h, facecolor=color, edgecolor=edge, lw=0.5)


def write_spectrum(model: EduModel, path, sp=None):
    """One A4 sheet: every construction of the complex, ranked, with the two distributions side by side."""
    from matplotlib.backends.backend_pdf import PdfPages

    from .sheets import FOOT, Page
    sp = sp or order_spectrum(model)
    rows, total = sp["orders"], sp["total"]
    with PdfPages(path) as pdf:
        p = Page(pdf, "The spectrum of constructions", model.title, FOOT)
        p.para("Every way of building this complex, starting from %s. Each construction is one line: the order "
               "in which the pieces are added." % sp["nucleus"])
        p.para("Green is the share each construction should have. Brown is the share a simple sampler gives it, "
               "choosing at each step with equal chance among the pieces that can be added next.", color="#333")
        p.head("What the numbers say")
        p.para("Constructions: %d. Spread over %.1f of them as they should be, over %.1f as the simple sampler "
               "explores them." % (total, sp["effective_wanted"], sp["effective_naive"]))
        if abs(sp["effective_naive"] - sp["effective_wanted"]) < 0.05:
            p.para("Here the two agree: from every partial complex the same number of pieces can be added next, "
                   "so choosing evenly at each step is also even over the constructions.", style="italic")
        else:
            p.para("The simple sampler is spread over %.0f%% of what it should cover. It is not wrong about any "
                   "one construction, it visits some too often and others too rarely."
                   % (100 * sp["effective_naive"] / sp["effective_wanted"]), style="italic")
        p.head("The spectrum")
        (_bars if total <= LABELLED else _curve)(p, rows, sp)
        p.head("Your construction")
        p.para("Build the complex with the pieces, write the order you used, and find it above. Is it one of the "
               "constructions the simple sampler would visit often, or one it would rarely reach?")
        p.lines(3)
        p.close()
    return path


def _bars(p, rows, sp):
    x0, w = 74.0, 108.0
    top = max(max(r[1] for r in rows), max(r[2] for r in rows))
    for names, wanted, naive in rows:
        p.room(9)
        p.ax.text(16, p.y - 1.6, " → ".join(names), fontsize=5.6, va="center", family="DejaVu Sans Mono")
        for k, (v, col) in enumerate(((wanted, BAR_WANTED), (naive, BAR_NAIVE))):
            p.ax.add_patch(plt_rect(x0, p.y - 0.2 - 3.0 * k, w * v / top, 2.4, col))
            p.ax.text(x0 + w * v / top + 1.5, p.y + 1.0 - 3.0 * k, "%.3f" % v, fontsize=4.8, va="center", color=col)
        p.ax.add_patch(plt_rect(190, p.y - 2.6, 4, 4, "none", edge="#777"))
        p.y -= 9
    p.y -= 2


def _curve(p, rows, sp):
    """Too many constructions to name: the two distributions as ranked curves, with the ends spelled out."""
    h, x0, w = 46.0, 24.0, 160.0
    p.room(h + 10)
    base = p.y - h
    top = max(r[2] for r in rows)
    n = len(rows)
    xs = [x0 + w * i / max(1, n - 1) for i in range(n)]
    p.ax.plot(xs, [base + h * r[1] / top for r in rows], color=BAR_WANTED, lw=1.4)
    p.ax.plot(xs, [base + h * r[2] / top for r in rows], color=BAR_NAIVE, lw=1.0)
    p.ax.plot([x0, x0 + w], [base, base], color="#999", lw=0.5)
    p.ax.text(x0, base - 3.4, "most visited", fontsize=5.2, color="#666")
    p.ax.text(x0 + w, base - 3.4, "least visited", fontsize=5.2, color="#666", ha="right")
    p.ax.text(x0 + w, base + h, "%.4f" % top, fontsize=5.2, color="#666", ha="right", va="bottom")
    p.ax.text(x0 + w + 1, base + h * rows[0][1] / top, "even share", fontsize=5.2, color=BAR_WANTED, va="center")
    p.y = base - 7
    for label, r in (("most often", rows[0]), ("least often", rows[-1])):
        p.para("%s by the simple sampler: %s  (%.4f against %.4f, %.1f times %s)"
               % (label, " → ".join(r[0]), r[2], r[1], max(r[2] / r[1], r[1] / r[2]),
                  "too often" if r[2] > r[1] else "too rarely"), size=6.2, mono=False)
