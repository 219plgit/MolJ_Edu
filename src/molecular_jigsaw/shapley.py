"""Which interface carries a subcomplex: the exact Shapley division, and what an approximation gets wrong.

The players are the interfaces of the model.  The worth of a set of interfaces is the support of the asked
subcomplex when only those interfaces are present -- the share of assembly trees that pass through it -- and is
zero when the complete complex cannot form at all from that set.  Each interface receives its average marginal
contribution over every order in which the interfaces could be added, which is its Shapley value.  They add up
to the support itself, and the code checks that they do.

In machine learning this division is always approximated, because the sets are exponentially many.  Here they
are few enough to enumerate, so the exact answer exists and an approximation can be measured against it, which
is the point of running it in a classroom.
"""
from __future__ import annotations

import itertools
import math
import random

from .engine import analyse
from .model import EduModel

__all__ = ["interface_shapley", "sampled_shapley", "write_shapley"]

LIMIT = 14                      # 2^14 restricted models is already a minute of work


def _support(em, interfaces, want):
    """The support of `want` in the model cut down to `interfaces`; zero when the complete complex cannot form."""
    cut = em
    for e in em.interfaces:
        if tuple(sorted(e)) not in interfaces:
            cut = cut.without_interface(*e)
    rep = analyse(cut, nucleus=None, intermediates=[want])
    # a set of interfaces from which the complete complex cannot be built is worth nothing.  The engine reports
    # the support of a subcomplex as 0/0 = nan in that case, so the number of trees is what decides here
    if "complete_complex" in rep["summary"] or not rep["modular"].get("assembly_trees"):
        return 0.0
    support = float(rep["intermediates"][0]["modular"].get("support", 0.0))
    return 0.0 if support != support else support


def interface_shapley(model: EduModel, subcomplex=None):
    """Exact Shapley value of every interface for one subcomplex, over all subsets of the interfaces."""
    em = model.engine_model(scores=False)
    want = tuple(subcomplex) if subcomplex else tuple(model.ask[0]) if model.ask else None
    if not want:
        raise ValueError(f"{model.name}: name the subcomplex to divide, e.g. --subcomplex A+B")
    players = [tuple(sorted(e)) for e in em.interfaces]
    m = len(players)
    if m > LIMIT:
        raise ValueError(f"{model.name}: {m} interfaces is beyond the limit of this command ({LIMIT})")
    worth = {}
    for k in range(m + 1):
        for s in itertools.combinations(players, k):
            worth[frozenset(s)] = _support(em, frozenset(s), want)
    value = {}
    for i in players:
        rest = [p for p in players if p != i]
        total = 0.0
        for k in range(m):
            w = math.factorial(k) * math.factorial(m - k - 1) / math.factorial(m)
            for s in itertools.combinations(rest, k):
                total += w * (worth[frozenset(s) | {i}] - worth[frozenset(s)])
        value[i] = total
    whole = worth[frozenset(players)]
    got = sum(value.values())
    assert abs(got - whole) < 1e-9, "the values add up to %.12f, the support is %.12f" % (got, whole)
    return dict(model=model.name, subcomplex=list(want), support=whole, interfaces=players,
                value=value, sets=len(worth),
                ranked=sorted(value.items(), key=lambda kv: -kv[1]))


def sampled_shapley(model: EduModel, subcomplex=None, draws=50, seed=0):
    """The same division estimated from random orders of the interfaces, as an approximation would do it."""
    em = model.engine_model(scores=False)
    want = tuple(subcomplex) if subcomplex else tuple(model.ask[0])
    players = [tuple(sorted(e)) for e in em.interfaces]
    rng = random.Random(seed)
    total = {p: 0.0 for p in players}
    for _ in range(draws):
        order = players[:]
        rng.shuffle(order)
        have, before = set(), 0.0
        for p in order:
            have.add(p)
            now = _support(em, frozenset(have), want)
            total[p] += now - before
            before = now
    return {p: total[p] / draws for p in players}


# ---- the printed sheet -------------------------------------------------------------------------
def write_shapley(model: EduModel, path, exact=None, sampled=None, draws=0):
    """One A4 sheet: the support of a subcomplex divided between the interfaces that carry it."""
    from matplotlib.backends.backend_pdf import PdfPages

    from .sheets import FOOT, Page
    from .spectrum import plt_rect
    ex = exact or interface_shapley(model)
    with PdfPages(path) as pdf:
        p = Page(pdf, "Which interface carries the subcomplex", model.title, FOOT)
        p.para("The subcomplex %s is on %.4f of the assembly trees of this model. That number is divided here "
               "between the interfaces, by asking what each one adds when it joins the others, averaged over "
               "every order in which they could join." % (" + ".join(ex["subcomplex"]), ex["support"]))
        p.para("All %d sets of interfaces were tried, so this division is exact and the parts add up to the "
               "whole." % ex["sets"], style="italic")
        p.network(model)
        p.head("The division")
        top = max(abs(v) for _, v in ex["ranked"]) or 1.0
        x0, w = 86.0, 64.0            # the bars stop short of the estimated column on the right
        for name, v in ex["ranked"]:
            p.room(7)
            p.ax.text(16, p.y - 1.4, "%s - %s" % name, fontsize=6.4, va="center")
            p.ax.add_patch(plt_rect(x0, p.y - 2.6, w * abs(v) / top, 2.6, "#1b6e53" if v >= 0 else "#8c2d04"))
            p.ax.text(x0 + w * abs(v) / top + 1.5, p.y - 1.3, "%+.4f" % v, fontsize=5.4, va="center",
                      color="#1b6e53" if v >= 0 else "#8c2d04")
            if sampled is not None:
                p.ax.text(186, p.y - 1.3, "%+.4f" % sampled[name], fontsize=5.4, va="center", color="#666",
                          ha="right")
            p.y -= 7
        p.y -= 2
        if any(v < 0 for _, v in ex["ranked"]):
            p.para("A negative share is not a mistake: that interface opens assembly trees that avoid the "
                   "subcomplex, so adding it lowers the share that passes through it.", size=7.5)
        if sampled is not None:
            worst = max(abs(sampled[k] - v) for k, v in ex["value"].items())
            p.head("The same division, estimated")
            p.para("The grey column is the estimate from %d random orders of the interfaces, the way this "
                   "division is computed when the sets are too many to enumerate. The largest error is %.4f, "
                   "that is %.0f%% of the support being divided." % (draws, worst, 100 * worst / (ex["support"] or 1)))
            p.para("Try it with fewer orders and with more. How many are needed before the ranking stops "
                   "changing? In a real model you would have no exact answer to check against.", style="italic")
        p.head("Your turn")
        p.para("Take away the interface at the top of the list and build the complex again with the pieces. Can "
               "the subcomplex still form? Now take away the one at the bottom.")
        p.lines(3)
        p.close()
    return path
