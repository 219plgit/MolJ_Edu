"""Printable pieces.  One connector for every accepted interface; a rule is printed only when the model declares it.

A piece is a rounded square; a modification or a drug is a smaller piece of another colour.  Every interface has a key: a
number and a shape.  One of its two pieces carries the key as a tab, the other as a socket, so a tab fits only its true
partner.  A network with loops needs nothing special: a piece simply carries one connector for each of its interfaces.
Partners that compete for one site of a third piece share one socket of that piece, so only one of them can be seated.
A binding dependency is printed on the piece that has to wait ("after ...")."""
from __future__ import annotations
import math
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import FancyBboxPatch, Polygon
from .model import EduModel

A4 = (210.0, 297.0)
SIZE = {"protein": 40.0, "precursor": 46.0, "complex": 46.0, "modification": 31.0, "drug": 33.0, "nucleic acid": 40.0, "fold": 31.0}
FILL = {"protein": "#e4e8ee", "precursor": "#cfd6df", "complex": "#cfd6df", "modification": "#f4c9c0", "drug": "#fbe6b3",
        "nucleic acid": "#dcebf1", "fold": "#b9d7e3"}   # a fold is of the strand, and takes its colour
# A nucleic acid is one long molecule whose sites lie in an order along it, and a square tile says the
# opposite: that it is a globule like the proteins around it.  It is drawn as a band, with its ends marked,
# and its connectors along the two long edges.
DIMS = {k: (SIZE[k], SIZE[k]) for k in SIZE}; DIMS["nucleic acid"] = (178.0, 34.0)
SHAPES = ("round", "square", "triangle", "dovetail")
TW, TD = 8.0, 5.5          # width and depth of a connector, mm
EDGES = ("right", "top", "left", "bottom")


def connectors(model: EduModel):
    """One connector for every interface, or one for a site that competing partners share.
    Returns a list of dictionaries: key, shape, socket (the piece that carries the socket), tabs (the pieces with the tab)."""
    names = model.names; rank = {n: i for i, n in enumerate(names)}
    comp = {frozenset(c) for c in model.competitions}
    nbr = {n: [] for n in names}
    for a, b in model.engine_model().interfaces: nbr[a].append(b); nbr[b].append(a)
    used = set(); out = []
    for host in names:                                   # sites shared by partners that compete with each other
        group = {}
        ps = sorted(nbr[host], key=rank.get)
        for p in ps: group[p] = p
        def find(x):
            while group[x] != x: x = group[x]
            return x
        for i, p in enumerate(ps):
            for q in ps[i + 1:]:
                if frozenset((p, q)) in comp: group[find(p)] = find(q)
        sets = {}
        for p in ps: sets.setdefault(find(p), []).append(p)
        for members in sets.values():
            if len(members) > 1 and all(frozenset((p, q)) in comp for i, p in enumerate(members) for q in members[i + 1:]) \
                    and not any(frozenset((host, p)) in used for p in members):
                out.append(dict(socket=host, tabs=members, shared=True)); used |= {frozenset((host, p)) for p in members}
    for a, b in sorted(model.engine_model().interfaces, key=lambda e: (min(rank[e[0]], rank[e[1]]), max(rank[e[0]], rank[e[1]]))):
        if frozenset((a, b)) in used: continue
        first, second = sorted((a, b), key=rank.get)     # the piece listed first carries the socket
        out.append(dict(socket=first, tabs=[second], shared=False))
    out.sort(key=lambda c: (rank[c["socket"]], rank[c["tabs"][0]]))
    for k, c in enumerate(out, 1): c["key"] = k; c["shape"] = SHAPES[(k - 1) % len(SHAPES)]
    return out


def rule_lines(model: EduModel, name, cons):
    """The rules printed on the teacher's piece: only those that the model declares."""
    lines = []
    for group, after in model.dependencies:
        if after == name: lines.append("after " + (group[0] if len(group) == 1 else "one of " + ", ".join(group)))
    shared = {frozenset((p, q)) for c in cons if c["shared"] for p in c["tabs"] for q in c["tabs"] if p != q}
    for a, b in model.competitions:
        if name in (a, b):
            other = b if a == name else a
            lines.append(("or " if frozenset((a, b)) in shared else "never with ") + other)
    return lines


def _shape(shape, w=TW, d=TD):
    if shape == "square": return [(-w / 2, 0), (-w / 2, d), (w / 2, d), (w / 2, 0)]
    if shape == "triangle": return [(-w / 2, 0), (0, d * 1.15), (w / 2, 0)]
    if shape == "dovetail": return [(-w / 4, 0), (-w / 2, d), (w / 2, d), (w / 4, 0)]
    return [(-w / 2, 0)] + [(-w / 2 * math.cos(math.pi * i / 14), d * math.sin(math.pi * i / 14)) for i in range(1, 14)] + [(w / 2, 0)]


def _place(pts, cx, cy, hw, hh, edge, frac, inward):
    """Local coordinates (x along the edge, y outwards) to the page.  hw and hh are the half width and the
    half height of the piece, which are equal for every kind but a nucleic acid."""
    out = []; along = hh if edge in ("left", "right") else hw; t = (frac - 0.5) * 2 * along
    for x, y in pts:
        y = -y if inward else y
        if edge == "right": out.append((cx + hw + y, cy + t + x))
        elif edge == "left": out.append((cx - hw - y, cy + t + x))
        elif edge == "top": out.append((cx + t + x, cy + hh + y))
        else: out.append((cx + t + x, cy - hh - y))
    return out


def _draw_piece(ax, model, name, cons, cx, cy, teacher, fs=1.0, *, partner_fontsize=None):
    kind = model.kind(name); hw, hh = (d / 2 for d in DIMS[kind]); fill = FILL[kind]; band = kind == "nucleic acid"
    competing = any(name in c for c in model.competitions)
    pdb = next((q.pdb for q in model.pieces if q.name == name), "")
    ax.add_patch(FancyBboxPatch((cx - hw, cy - hh), 2 * hw, 2 * hh, boxstyle=f"round,pad=0,rounding_size={3 if kind != 'modification' else 8}",
                                fc=fill, ec="black", lw=1.0, ls=(0, (4, 2)) if competing else "-", zorder=2))
    if band:                              # the ends, so that the order of the sites along it can be read
        for x, s in ((cx - hw - 5.5, "5'"), (cx + hw + 5.5, "3'")):
            ax.text(x, cy, s, ha="center", va="center", fontsize=fs * 7.5, fontweight="bold", color="#1d5f7a", zorder=5)
    mine = [(c, "socket") for c in cons if c["socket"] == name] + [(c, "tab") for c in cons if name in c["tabs"]]
    mine.sort(key=lambda x: x[0]["key"]); per = {e: [] for e in EDGES}
    edges = ("top", "bottom") if band else EDGES
    cap = max(1, int((2 * (hw if band else hw) - 6) // (TW + 3)))
    for i, item in enumerate(mine):
        order = edges[i % len(edges):] + edges[:i % len(edges)]
        e = next((e for e in order if len(per[e]) < cap), order[0]); per[e].append(item)
    for e, items in per.items():
        for j, (c, role) in enumerate(items):
            frac = (j + 1) / (len(items) + 1); pts = _place(_shape(c["shape"]), cx, cy, hw, hh, e, frac, inward=(role == "socket"))
            ax.add_patch(Polygon(pts, closed=True, fc=("white" if role == "socket" else fill), ec="black", lw=1.0, zorder=3))
            a, b = pts[0], pts[-1]                                   # hide the seam on the edge of the piece
            ax.plot([a[0], b[0]], [a[1], b[1]], color=("white" if role == "socket" else fill), lw=1.6, zorder=4, solid_capstyle="butt")
            small = kind in ("modification", "drug")
            lx, ly = _place([(0, (2.3 if small else 3.0) + (TD if role == "socket" else 0))], cx, cy, hw, hh, e, frac, inward=True)[0]
            ax.text(lx, ly, str(c["key"]), ha="center", va="center", fontsize=fs * (5.4 if small else 6.5), fontweight="bold", zorder=5)
            if teacher:
                other = c["tabs"] if role == "socket" else [c["socket"]]
                distance = TD + 3.2 if role == "tab" else 3.0
                if partner_fontsize is not None and e in ("left", "right"):
                    distance += 1.4
                ox, oy = _place([(0, distance)], cx, cy, hw, hh, e, frac, inward=False)[0]
                ax.text(ox, oy, " or ".join(other), ha="center", va="center", fontsize=partner_fontsize or fs * 4.6, color="#333", zorder=5,
                        rotation=90 if e in ("left", "right") else 0)
    if band:
        ax.text(cx, cy + 1.2, name, ha="center", va="center", fontsize=fs * 9.5, fontweight="bold", zorder=5)
        note = next((q.note for q in model.pieces if q.name == name), "")
        if pdb: ax.text(cx + hw - 3, cy + hh - 4.2, "PDB " + pdb, ha="right", va="center", fontsize=fs * 5.6, color="#333", family="monospace", zorder=5)
        ax.text(cx, cy - 6.5, note or "one molecule: its sites lie in order along it", ha="center", va="center",
                fontsize=fs * 5.0, color="#3b6e85", zorder=5)
    else:
        big = kind in ("protein", "precursor", "complex")
        if pdb and big:                   # the name, and under it where the structure can be looked up
            ax.text(cx, cy - (2.4 if kind == "protein" else 6.0), "PDB " + pdb, ha="center", va="center", fontsize=fs * 5.6, color="#333", family="monospace", zorder=5)
        ax.text(cx, cy + (2.5 if kind in ("protein", "precursor", "complex") else 0.8), name, ha="center", va="center", fontsize=fs * ((8.5 if len(name) < 11 else 6.6) if kind in ("protein", "precursor", "complex") else (6.0 if len(name) < 10 else 4.8)), fontweight="bold", zorder=5)
        if kind != "protein": ax.text(cx, cy - (2.6 if kind in ("precursor", "complex") else 3.0), "whole complex" if kind == "complex" else kind, ha="center", va="center", fontsize=fs * (5 if kind in ("precursor", "complex") else 4.2), color="#444", zorder=5)
    rules = rule_lines(model, name, cons)
    if rules:
        txt = "; ".join(rules) if teacher else ("waits" if any(r.startswith("after") for r in rules) else "either / or")
        ax.text(cx, cy - hh + (3.6 if kind in ("protein", "precursor", "complex") else 2.6), txt, ha="center", va="center", fontsize=fs * (5.2 if teacher else 5.6), color="#7a1f1f", style="italic", zorder=5, wrap=True)


def draw_grid(ax, model: EduModel, teacher=False, columns=4, fs=1.0, names=None):
    """Draws the pieces of a model on an axis in millimetres, `columns` to a row (for figures); returns (width, height)."""
    cons = connectors(model); names = names or model.names
    col, y, rows = 0, -31, 1
    for name in names:
        if DIMS[model.kind(name)][0] > columns * 61 - 10:
            if col: col, y, rows = 0, y - 62, rows + 1
            _draw_piece(ax, model, name, cons, columns * 61 / 2, y - 3, teacher, fs); y -= 48; rows += 0.8
        else:
            _draw_piece(ax, model, name, cons, 31 + col * 61, y, teacher, fs); col += 1
            if col == columns: col, y, rows = 0, y - 62, rows + 1
    return columns * 61 + 1, int(rows * 62) + 10


def write_pieces(model: EduModel, path, teacher=False):
    """Pieces to cut out, twelve to a page; with `teacher`, partner names, rules and a page with the key."""
    cons = connectors(model); names = model.names
    pages, page, col, y = [], [], 0, 238                  # fill a sheet while there is room below
    for name in names:
        w, h = DIMS[model.kind(name)]; wide = w > 61
        top = y - (62 if wide and col else 0)             # a band starts a row of its own
        if top - (h / 2 + 8) < 22 and page:               # does the piece itself still fit above the footer?
            pages.append(page); page, col, y = [], 0, 238
        elif wide and col: col, y = 0, y - 62
        page.append(name)
        if wide: col, y = 0, y - 48
        else:
            col += 1
            if col == 3: col, y = 0, y - 62
    if page: pages.append(page)
    with PdfPages(path) as pdf:
        for n, chunk in enumerate(pages, 1):
            fig = plt.figure(figsize=(A4[0] / 25.4, A4[1] / 25.4)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, A4[0]); ax.set_ylim(0, A4[1]); ax.axis("off")
            ax.text(14, 284, model.title, fontsize=12, fontweight="bold", va="center")
            ax.text(196, 284, ("teacher pieces" if teacher else "student pieces") + f" · sheet {n} of {len(pages) + (1 if teacher else 0)}", fontsize=7, ha="right", va="center", color="#444")
            ax.text(14, 277, "Cut out the pieces. A tab fits the socket with the same number and shape." +
                    (" Red: the rules of the model." if teacher else " \"waits\": this piece needs another one first.  Dashed outline: either / or."), fontsize=6.6, va="center", color="#333")
            col, y = 0, 238                       # a band takes a row of its own; the square pieces go three to a row
            for name in chunk:
                if DIMS[model.kind(name)][0] > 61:
                    if col: col, y = 0, y - 62
                    _draw_piece(ax, model, name, cons, 105, y - 3, teacher); y -= 48
                else:
                    _draw_piece(ax, model, name, cons, 44 + col * 61, y, teacher); col += 1
                    if col == 3: col, y = 0, y - 62
            if col: y -= 62
            ax.text(105, 8, f"Molecular Jigsaw · pieces drawn from the model \"{model.name}\" · every connector is an accepted interface", fontsize=5.5, ha="center", color="#666")
            pdf.savefig(fig); plt.close(fig)
        if teacher:
            fig = plt.figure(figsize=(A4[0] / 25.4, A4[1] / 25.4)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, A4[0]); ax.set_ylim(0, A4[1]); ax.axis("off")
            ax.text(14, 284, model.title + ": key", fontsize=12, fontweight="bold", va="center"); y = 270
            ax.text(14, y, "Connectors (number, shape: socket on the first piece, tab on the others)", fontsize=8, fontweight="bold"); y -= 7
            for c in cons:
                src = "; ".join(sorted({model.sources.get(frozenset((c["socket"], t)), "") for t in c["tabs"]} - {""}))
                ax.text(16, y, f"{c['key']:>2}  {c['shape']:<9} {c['socket']}  -  {' or '.join(c['tabs'])}" + ("   (one site: only one of them)" if c["shared"] else ""), fontsize=7, family="DejaVu Sans Mono")
                if src: ax.text(118, y, src[:70], fontsize=5.6, color="#444")
                y -= 5.2
            y -= 4; ax.text(14, y, "Rules of the model", fontsize=8, fontweight="bold"); y -= 7
            rows = [f"{' or '.join(g)}  before  {a}" + (f"   ({model.reasons[('dependency', '|'.join(g), a)]})" if ('dependency', '|'.join(g), a) in model.reasons else "") for g, a in model.dependencies]
            rows += [f"{a}  or  {b}, never both" + (f"   ({model.reasons[('competition', a, b)]})" if ('competition', a, b) in model.reasons else "") for a, b in model.competitions]
            for r in rows or ["none: every piece can be added wherever a connector fits"]:
                ax.text(16, y, r, fontsize=7); y -= 5.2
            pdf.savefig(fig); plt.close(fig)
    return cons
