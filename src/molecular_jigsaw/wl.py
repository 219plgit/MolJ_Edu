"""Weisfeiler-Lehman colour refinement on the interface graph, by hand and on paper.

Each piece starts with one colour.  In every round a piece takes a new colour from the multiset of the colours
of the pieces it touches, and pieces that were alike stay alike only if their neighbourhoods are alike.  The
refinement stops when nothing further separates.

It is the description a message-passing network can use without being trained, and it is also the ceiling of
what such a network can tell apart.  The sheet shows where the ceiling is: two models whose colours agree
round after round, and whose assembly the exact calculation separates at once.
"""
from __future__ import annotations

from collections import Counter

from .model import EduModel

__all__ = ["refine", "colours_agree", "write_wl"]


def refine(model: EduModel, rounds=None):
    """Returns the colour of every piece after each round, as [{piece: colour}], starting with every piece at 1."""
    names = list(model.names)
    touch = {x: [] for x in names}
    for a, b in model.engine_model().interfaces:
        touch[a].append(b)
        touch[b].append(a)
    colour = {x: 1 for x in names}
    history = [dict(colour)]
    for _ in range(rounds if rounds is not None else len(names)):
        signature = {x: (colour[x], tuple(sorted(colour[y] for y in touch[x]))) for x in names}
        rank = {s: i + 1 for i, s in enumerate(sorted(set(signature.values())))}
        new = {x: rank[signature[x]] for x in names}
        history.append(new)
        # the refinement has settled when no new round separates two pieces that were together
        if _classes(new) == _classes(colour):
            break
        colour = new
    return history


def _classes(colour):
    out = {}
    for x, c in colour.items():
        out.setdefault(c, set()).add(x)
    return sorted(tuple(sorted(s)) for s in out.values())


def colours_agree(a: EduModel, b: EduModel):
    """Do the two models end with the same multiset of colours -- that is, can the refinement not tell them apart?"""
    ca, cb = refine(a)[-1], refine(b)[-1]
    return Counter(ca.values()) == Counter(cb.values()), Counter(ca.values()), Counter(cb.values())


# ---- the printed sheet -------------------------------------------------------------------------
def write_wl(model: EduModel, path, other: EduModel = None, answers=None, other_answers=None):
    """One A4 sheet: the refinement round by round, and, with a second model, what it cannot separate."""
    from matplotlib.backends.backend_pdf import PdfPages

    from .sheets import FOOT, Page
    with PdfPages(path) as pdf:
        p = Page(pdf, "Colouring the pieces", model.title, FOOT)
        p.para("Give every piece the colour 1. In each round, write next to a piece the colours of the pieces it "
               "touches, sorted. Pieces with the same number and the same list keep the same colour; the others "
               "are separated. Stop when a round separates nothing new.")
        p.network(model)
        for m in ((model,) if other is None else (model, other)):
            p.head(m.title)
            h = refine(m)
            for i, colour in enumerate(h):
                p.para("round %d:   %s" % (i, "   ".join("%s=%d" % (x, colour[x]) for x in m.names)),
                       size=7, mono=True)
            p.para("%d colour(s) at the end, over %d pieces." % (len(set(h[-1].values())), len(m.names)),
                   size=7.5, style="italic")
        if other is not None:
            same, ca, _ = colours_agree(model, other)
            p.head("What the colouring can and cannot say")
            if same:
                p.para("The two models end with the same colours: %s. For this description they are the same "
                       "object." % (", ".join("%d piece(s) of colour %d" % (n, c) for c, n in sorted(ca.items()))))
            else:
                p.para("The two models end with different colours, so the refinement separates them.")
            if answers and other_answers:
                for m, A in ((model, answers), (other, other_answers)):
                    p.para("%s: the complete complex %s" % (m.title,
                           "forms, with %d assembly trees and %d binding orders from %s"
                           % (A["assembly_trees"], A["binding_orders"]["allowed"], A["binding_orders"]["nucleus"])
                           if A["complete_complex_forms"] else "cannot form (%s)" % A["why_not"]), size=7.5)
                p.para("A network that reads only this colouring reads the same thing in both. Whatever it answers "
                       "for one, it answers for the other.", style="italic")
        p.head("Your turn")
        p.para("Build both with the pieces. Which one closes into a single complex? Then look again at the "
               "colours: was there anything in them that could have told you?")
        p.lines(3)
        p.close()
    return path
