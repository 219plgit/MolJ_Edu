"""Pieces for touch and for low vision: large print, files for cutting, and files for 3D printing.

What a sighted student reads from colour and small print is carried here by shape:
  - every interface has a key of its own, a combination of shape (round, square, triangle, dovetail), width (narrow, wide) and
    number of bumps (one, two): sixteen keys that differ to the touch; the tab of an interface fits only its own socket;
  - the kind of a piece is its outline: a protein has square corners, a modification cut corners (an octagon), a drug rounded
    sides, a precursor or a whole complex is the largest piece;
  - a piece that has to wait for another carries a raised bar; partners that compete for one site share one socket;
  - every piece carries a letter, in large print and in Braille. A second Braille line gives its first PDB ID if it fits;
    the key sheet gives the piece names and all supplied PDB IDs.
The outline of a piece is one polygon, written as large print (PDF), as cutting lines (SVG) and as a solid (STL)."""
from __future__ import annotations
import html, math, os, struct
from .model import EduModel
from .pieces import connectors, rule_lines

SIDE = {"protein": 60.0, "precursor": 68.0, "complex": 68.0, "modification": 46.0, "drug": 46.0, "fold": 46.0}
SHAPES = ("round", "square", "triangle", "dovetail")
DEPTH = 6.0; NARROW, WIDE = 6.0, 9.0; GAP = 2.0
CLEARANCE = 0.25           # a socket is this much larger than its tab on every side, mm
THICK = 4.0                # thickness of a printed piece, mm
LETTERS = "abcdefghijklmnopqrstuvwxyz"
BRAILLE = dict(zip(LETTERS, ["1", "12", "14", "145", "15", "124", "1245", "125", "24", "245", "13", "123", "134", "1345", "135", "1234", "12345", "1235", "234", "2345", "136", "1236", "2456", "1346", "13456", "1356"]))
DOT = {"1": (0, 2), "2": (0, 1), "3": (0, 0), "4": (1, 2), "5": (1, 1), "6": (1, 0)}     # column, row of the six dots of a cell
BD, BS, BC = 1.5, 2.5, 6.2   # diameter of a dot, distance between dots, distance between cells, mm


def key_shape(k):
    """The shape of key k (1, 2, ...): (shape, width, bumps).  Sixteen keys differ to the touch."""
    if k > 16: raise ValueError("more than 16 interfaces: the accessible pieces have sixteen distinct keys")
    k -= 1; return SHAPES[k % 4], (NARROW if (k // 4) % 2 == 0 else WIDE), 1 + k // 8


def key_width(k):
    _, w, bumps = key_shape(k); return bumps * w + (bumps - 1) * GAP


def _bump(shape, w, d, x0):
    """Points of one bump from left to right; x along the edge, y outwards, the first and last point on the edge."""
    if shape == "square": pts = [(0, 0), (0, d), (w, d), (w, 0)]
    elif shape == "triangle": pts = [(0, 0), (w / 2, d), (w, 0)]
    elif shape == "dovetail": pts = [(w * 0.2, 0), (0, d), (w, d), (w * 0.8, 0)]
    else: pts = [(w / 2 - w / 2 * math.cos(math.pi * i / 10), d * math.sin(math.pi * i / 10)) for i in range(11)]
    return [(x0 + x, y) for x, y in pts]


def _profile(k, tab, clearance):
    """The excursion of key k along an edge, centred on 0: outwards for a tab, inwards (and slightly larger) for a socket."""
    shape, w, bumps = key_shape(k); c = 0.0 if tab else clearance; total = key_width(k); pts = []
    for b in range(bumps):
        x0 = -total / 2 + b * (w + GAP)
        for x, y in _bump(shape, w + 2 * c, DEPTH + c, x0 - c): pts.append((x, y if tab else -y))
    return pts


def _slots(model, name, cons):
    """Where the connectors of a piece sit: {edge: [(position along the edge, connector, tab?)]}, edges 0..3 counter-clockwise from the bottom."""
    kind = model.kind(name); side = SIDE[kind]; usable = side - 2 * (12.0 if kind in ("modification", "drug") else 6.0)
    mine = sorted([(c, False) for c in cons if c["socket"] == name] + [(c, True) for c in cons if name in c["tabs"]], key=lambda x: x[0]["key"])
    edges = {e: [] for e in range(4)}; order = [1, 2, 3, 0]              # right, top, left, bottom
    for i, item in enumerate(mine):
        for e in order[i % 4:] + order[:i % 4]:
            if sum(key_width(c["key"]) + 6 for c, _ in edges[e] + [item]) <= usable: edges[e].append(item); break
        else: raise ValueError(f"{name}: too many interfaces for one accessible piece")
    out = {}
    for e, items in edges.items():
        n = len(items); out[e] = [(-usable / 2 + usable * (j + 1) / (n + 1), c, tab) for j, (c, tab) in enumerate(items)]
    return out


def outline(model: EduModel, name, cons, clearance=CLEARANCE):
    """The outline of a piece as one polygon, counter-clockwise, in millimetres, centred on (0, 0)."""
    kind = model.kind(name)
    if kind == "nucleic acid":
        # The printed sheet draws a nucleic acid as a band, because a square tile says that it is a globule
        # like the proteins around it.  A tactile piece must say the same thing, and the outline here is
        # square by construction, so it is refused rather than made misleading for a student reading by touch.
        raise ValueError(f"{name}: a nucleic acid has no tactile piece yet; it would be a square, "
                         "which is the very thing the printed band avoids")
    h = SIDE[kind] / 2; slots = _slots(model, name, cons); pts = []
    cut = 12.0 if kind == "modification" else 0.0; r = 10.0 if kind == "drug" else 0.0
    for e in range(4):                                     # each edge is walked in its own frame: x along the edge from -h to h, y outwards
        seg = [(-h + cut + r, 0.0)]
        for pos, c, tab in slots[e]:
            for x, y in _profile(c["key"], tab, clearance): seg.append((pos + x, y))
        seg.append((h - cut - r, 0.0))
        if r:                                              # a drug has rounded corners
            for i in range(1, 6): a = -math.pi / 2 + (math.pi / 2) * i / 6; seg.append((h - r + r * math.cos(a), -r * (1 + math.sin(a))))
        ang = e * math.pi / 2
        for x, y in seg:                                   # frame: point (x, -h - y) rotated by the edge angle
            px, py = x, -h - y; pts.append((px * math.cos(ang) - py * math.sin(ang), px * math.sin(ang) + py * math.cos(ang)))
    clean = []
    for p in pts:
        if not clean or abs(p[0] - clean[-1][0]) + abs(p[1] - clean[-1][1]) > 1e-9: clean.append(p)
    if abs(clean[0][0] - clean[-1][0]) + abs(clean[0][1] - clean[-1][1]) < 1e-9: clean.pop()
    return clean


def area(poly): return 0.5 * sum(poly[i][0] * poly[(i + 1) % len(poly)][1] - poly[(i + 1) % len(poly)][0] * poly[i][1] for i in range(len(poly)))


def triangulate(poly):
    """Ear clipping of a simple polygon given counter-clockwise; returns triangles of indices."""
    n = len(poly); idx = list(range(n)); tris = []
    def cross(a, b, c): return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    def inside(p, a, b, c): return cross(a, b, p) >= -1e-12 and cross(b, c, p) >= -1e-12 and cross(c, a, p) >= -1e-12
    guard = 0
    while len(idx) > 3:
        guard += 1
        if guard > 20000: raise ValueError("the outline could not be triangulated")
        for i in range(len(idx)):
            a, b, c = idx[i - 1], idx[i], idx[(i + 1) % len(idx)]; A, B, C = poly[a], poly[b], poly[c]
            if cross(A, B, C) <= 1e-12: continue
            if any(inside(poly[j], A, B, C) for j in idx if j not in (a, b, c) and poly[j] not in (A, B, C)): continue
            tris.append((a, b, c)); idx.pop(i); break
        else:
            i = min(range(len(idx)), key=lambda i: abs(cross(poly[idx[i - 1]], poly[idx[i]], poly[idx[(i + 1) % len(idx)]])))   # a flat corner: drop it
            idx.pop(i)
    tris.append(tuple(idx)); return tris


def _prism(poly, z0, z1):
    """Triangles of the solid between z0 and z1 over a polygon (counter-clockwise)."""
    T = []; tr = triangulate(poly); n = len(poly)
    for a, b, c in tr:
        T.append(((*poly[a], z1), (*poly[b], z1), (*poly[c], z1))); T.append(((*poly[c], z0), (*poly[b], z0), (*poly[a], z0)))
    for i in range(n):
        p, q = poly[i], poly[(i + 1) % n]
        T.append(((*p, z0), (*q, z0), (*q, z1))); T.append(((*p, z0), (*q, z1), (*p, z1)))
    return T


def letter_of(model, name):
    i = model.names.index(name)
    if i >= 26: raise ValueError("more than 26 pieces: the accessible pieces are lettered a to z")
    return LETTERS[i]


def braille_dots(letter, x0, y0):
    """Centres of the raised dots of one Braille cell whose lower left dot position is (x0, y0)."""
    return _cell_dots(BRAILLE[letter], x0, y0)


def _cell_dots(pattern, x0, y0):
    return [(x0 + DOT[d][0] * BS, y0 + DOT[d][1] * BS) for d in pattern]


def _pdb_cells(code):
    """Uncontracted English Braille cells for a case-insensitive PDB ID."""
    cells = []
    numeric = False
    for symbol in code.lower():
        if symbol in "0123456789":
            if not numeric:
                cells.append("3456")
            cells.append(BRAILLE["jabcdefghi"[int(symbol)]])
            numeric = True
        else:
            if numeric and symbol in "abcdefghij":
                cells.append("56")
            cells.append(BRAILLE[symbol])
            numeric = False
    return cells


def _pdb_dots(piece):
    """Centred second line. Keep dots inboard of the deepest socket."""
    code = piece.pdb.split(",", 1)[0].strip()
    if not code:
        return []
    cells = _pdb_cells(code)
    span = (len(cells) - 1) * BC + BS
    half_side = SIDE[piece.kind] / 2
    if span + BD > 2 * (half_side - DEPTH - CLEARANCE):
        return []
    letter_y = half_side - (13 if piece.kind in ("modification", "drug") else 17)
    return [point for i, pattern in enumerate(cells)
            for point in _cell_dots(pattern, -span / 2 + i * BC, letter_y - 10)]


def _features(model, name, cons):
    """Raised features of the top face: Braille labels and the waiting bar."""
    small = model.kind(name) in ("modification", "drug"); h = SIDE[model.kind(name)] / 2; dots = braille_dots(letter_of(model, name), -BS / 2, h - (13 if small else 17))
    dots.extend(_pdb_dots(next(piece for piece in model.pieces if piece.name == name)))
    waits = any(after == name for _, after in model.dependencies)
    b0 = 5 if small else 8; bar = [(-9, -h + b0), (9, -h + b0), (9, -h + b0 + 3), (-9, -h + b0 + 3)] if waits else None
    return dots, bar


def solid(model: EduModel, name, cons=None):
    """All triangles of the printable piece: the body, the Braille dots and the bar."""
    cons = cons or connectors(model); T = _prism(outline(model, name, cons), 0.0, THICK); dots, bar = _features(model, name, cons)
    for cx, cy in dots:
        ring = [(cx + BD / 2 * math.cos(2 * math.pi * i / 10), cy + BD / 2 * math.sin(2 * math.pi * i / 10)) for i in range(10)]
        T += _prism(ring, THICK - 0.2, THICK + 0.6)
    if bar: T += _prism(bar, THICK - 0.2, THICK + 0.8)
    return T


def write_stl(tris, path, name="piece"):
    with open(path, "wb") as f:
        f.write((f"Molecular Jigsaw {name}".encode("ascii", "replace") + b" " * 80)[:80]); f.write(struct.pack("<I", len(tris)))
        for a, b, c in tris:
            u = [b[i] - a[i] for i in range(3)]; v = [c[i] - a[i] for i in range(3)]
            nrm = (u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0]); L = math.sqrt(sum(x * x for x in nrm)) or 1.0
            f.write(struct.pack("<12fH", *(x / L for x in nrm), *a, *b, *c, 0))


def write_svg(model: EduModel, path):
    """Cutting lines of all pieces on one sheet (red hairlines), with the letter of each piece to engrave (black)."""
    cons = connectors(model); cell = 84.0; cols = 3; rows = (len(model.names) - 1) // cols + 1; W, H = cols * cell + 10, rows * cell + 10
    out = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}mm" height="{H}mm" viewBox="0 0 {W} {H}">', f"<title>{html.escape(model.title)}: pieces to cut</title>"]
    for i, name in enumerate(model.names):
        cx, cy = 5 + cell / 2 + (i % cols) * cell, 5 + cell / 2 + (i // cols) * cell; poly = outline(model, name, cons)
        d = "M " + " L ".join(f"{cx + x:.3f} {cy - y:.3f}" for x, y in poly) + " Z"
        out.append(f'<path d="{d}" fill="none" stroke="#ff0000" stroke-width="0.1"/>')
        out.append(f'<text x="{cx:.2f}" y="{cy + 4:.2f}" font-family="Arial, sans-serif" font-size="12" font-weight="bold" text-anchor="middle">{letter_of(model, name).upper()}</text>')
        out.append(f'<text x="{cx:.2f}" y="{cy + 12:.2f}" font-family="Arial, sans-serif" font-size="4.5" text-anchor="middle">{html.escape(name)}</text>')
    out.append("</svg>")
    with open(path, "w", encoding="utf-8") as f: f.write("\n".join(out) + "\n")


def write_large_print(model: EduModel, path):
    """High-contrast pieces, four to a page: black outline on white, the letter and the name in large print, Braille dots drawn at
    their true size (for swell paper), a black bar on a piece that has to wait.  No information is carried by colour."""
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    from matplotlib.patches import Polygon, Circle
    cons = connectors(model)
    with PdfPages(path) as pdf:
        for p0 in range(0, len(model.pieces), 4):
            fig = plt.figure(figsize=(210 / 25.4, 297 / 25.4)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 210); ax.set_ylim(0, 297); ax.axis("off")
            ax.text(14, 283, model.title, fontsize=18, fontweight="bold", va="center"); ax.text(14, 272, "Large-print pieces. Cut along the thick lines. A tab fits only the socket of the same shape.", fontsize=12, va="center")
            page_pieces = model.pieces[p0:p0 + 4]
            for i, piece in enumerate(page_pieces):
                name = piece.name
                cx, cy = 58 + (i % 2) * 96, 205 - (i // 2) * 110; poly = [(cx + x, cy + y) for x, y in outline(model, name, cons)]
                ax.add_patch(Polygon(poly, closed=True, fc="white", ec="black", lw=2.6, joinstyle="round"))
                dots, bar = _features(model, name, cons)
                for x, y in dots: ax.add_patch(Circle((cx + x, cy + y), BD / 2, fc="black", ec="black"))
                if bar: ax.add_patch(Polygon([(cx + x, cy + y) for x, y in bar], closed=True, fc="black", ec="black"))
                small = model.kind(name) in ("modification", "drug"); label = name if len(name) <= (9 if small else 12) or "-" not in name else name.replace("-", "-\n", 1)
                longest = max(len(x) for x in label.split("\n")); size = 18 if longest <= (8 if small else 11) else (14 if longest <= (11 if small else 15) else 11)
                has_pdb_line = bool(_pdb_dots(piece))
                letter_y = (-6 if small else -3) if has_pdb_line else (0 if small else 4)
                name_y = (12 if small else 13) if has_pdb_line else (9 if small else 8)
                name_size = min(size, 10 if "\n" in label else 14) if has_pdb_line else size
                ax.text(cx, cy + letter_y, letter_of(model, name).upper(), fontsize=24 if has_pdb_line else 30, fontweight="bold", ha="center", va="center")
                ax.text(cx, cy - name_y, label, fontsize=name_size, fontweight="bold", ha="center", va="center", linespacing=0.95)
            ax.text(14, 18, "Black bar: this piece waits for another piece.", fontsize=12); ax.text(14, 11, "The key sheet names the pieces, the connectors and the rules.", fontsize=12)
            codes = [f"{letter_of(model, p.name).upper()} {p.pdb}" for p in page_pieces if p.pdb]
            if codes:
                ax.text(14, 25, "PDB IDs: " + "; ".join(codes), fontsize=12)
            pdf.savefig(fig); plt.close(fig)


def describe(model: EduModel, A: dict, teacher: bool = True):
    """The model in words, for a screen reader: pieces, connectors, rules.

    A student who reads the pieces by touch must be set the same task as one who reads them by eye, so the
    student's version says what the printed piece says -- that a piece waits, or that two exclude each other
    -- and not which piece must come first, which is what the activity asks them to find.  teacher=True gives
    the rules in full, as they are printed on the teacher's pieces."""
    cons = connectors(model); L = [f"{model.title}.", ""]
    if model.background: L += [model.background, ""]
    L.append(f"The model has {len(model.names)} pieces.")
    for piece in model.pieces:
        n = piece.name
        k = piece.kind; partners = sorted({t for c in cons if c["socket"] == n for t in c["tabs"]} | {c["socket"] for c in cons if n in c["tabs"]}, key=model.names.index)
        rules = rule_lines(model, n, cons)
        if teacher: said = "".join(" Rule: " + r + "." for r in rules)
        elif rules: said = " Rule: waits for another piece." if any(r.startswith("after") for r in rules) else " Rule: either this piece or another, not both."
        else: said = ""
        pdb = f" PDB {'IDs' if ',' in piece.pdb else 'ID'}: {piece.pdb.upper()}." if piece.pdb else ""
        L.append(f"Piece {letter_of(model, n).upper()}: {n}" + (f", a {k}" if k != "protein" else "") + ". It can touch " + (", ".join(partners) or "nothing") + "." + said + pdb)
    L.append("")
    L.append("Connectors, each with a shape of its own:")
    for c in cons:
        s, w, b = key_shape(c["key"]) if c["key"] <= 16 else ("numbered", NARROW, 1)
        L.append(f"Key {c['key']}: {'two ' if b == 2 else 'one '}{'wide' if w == WIDE else 'narrow'} {s} bump{'s' if b == 2 else ''}. Socket on {c['socket']}, tab on {' and on '.join(c['tabs'])}" + (", which compete for this one socket" if c["shared"] else "") + ".")
    return L


def write_html(model: EduModel, A: dict, path, answers=False, stage: int = 4):
    """The worksheet, or its answer key, as a plain page with headings that a screen reader can follow."""
    from .sheets import _tasks
    e = html.escape; out = ["<!doctype html>", '<html lang="en"><head><meta charset="utf-8">', f"<title>{e(model.title)}: {'answer key' if answers else 'worksheet'}</title>",
                              "<style>body{font-family:Arial,Helvetica,sans-serif;font-size:1.25rem;line-height:1.6;max-width:44rem;margin:2rem auto;padding:0 1rem;color:#000;background:#fff}h1{font-size:1.8rem}h2{font-size:1.4rem}.answer{border-left:0.4rem solid #000;padding-left:0.8rem}</style>",
                              "</head><body>", f"<h1>{e(model.title)}: {'answer key' if answers else 'worksheet'}</h1>", "<h2>The model in words</h2>"]
    out += [f"<p>{e(l)}</p>" for l in describe(model, A, answers) if l]   # the rules in full only on the key
    last = None
    for i, (kind, q, ans) in enumerate(_tasks(model, A, stage), 1):
        if kind != last: out.append(f"<h2>{e(kind)}</h2>"); last = kind
        out.append(f"<p>{i}. {e(q)}</p>")
        if answers: out.append(f'<p class="answer">Answer: {e(ans)}</p>')
    out += ["<p>Every number on this page is computed with the exact calculation of Protein Complex Jigsaw.</p>", "</body></html>"]
    with open(path, "w", encoding="utf-8") as f: f.write("\n".join(out) + "\n")


def write_solids(model: EduModel, out):
    """One STL per piece, in the directory out.  A printed tab fits only its own socket, so the pieces
    can be handled at a table by any class, and read by touch by a student who cannot see the page."""
    os.makedirs(out, exist_ok=True); cons = connectors(model); paths = []
    for n in model.names:
        safe = "".join(ch if ch.isalnum() else "_" for ch in n)
        p = os.path.join(out, f"{letter_of(model, n)}_{safe}.stl")
        write_stl(solid(model, n, cons), p, n); paths.append(p)
    return paths


def write_accessible(model: EduModel, A: dict, student, teacher, stage: int = 4):
    """The accessible set of a pack: large print, cutting lines, 3D files, and pages for a screen reader.

    It is divided like the rest of a pack: what a student reads goes under student/accessible, and the key
    and the files for making the pieces under teacher/accessible."""
    s, t = os.path.join(student, "accessible"), os.path.join(teacher, "accessible")
    os.makedirs(s, exist_ok=True); os.makedirs(t, exist_ok=True)
    write_large_print(model, os.path.join(s, "pieces_large_print.pdf"))
    write_html(model, A, os.path.join(s, "worksheet.html"), stage=stage)
    write_svg(model, os.path.join(t, "pieces_to_cut.svg"))
    write_solids(model, os.path.join(t, "stl"))
    write_html(model, A, os.path.join(t, "answers.html"), answers=True, stage=stage)
    for where, full in ((s, False), (t, True)):     # the student reads the pieces, the teacher reads the rules
        with open(os.path.join(where, "key.txt"), "w", encoding="utf-8") as f:
            f.write("\n".join(describe(model, A, full)) + "\n")
