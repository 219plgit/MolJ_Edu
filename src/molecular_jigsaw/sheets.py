"""The card for a class, the worksheet and the answer key.  Every answer is read from the computed dictionary."""
from __future__ import annotations
import math, textwrap
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import FancyBboxPatch
from .model import EduModel
from .pieces import FILL

W, H = 210.0, 297.0


class Page:
    """A4 pages of plain text with automatic page breaks."""
    def __init__(self, pdf, title, sub, foot):
        self.pdf, self.title, self.sub, self.foot = pdf, title, sub, foot; self.n = 0; self.fig = None; self.new()

    def new(self):
        self.close(); self.n += 1
        self.fig = plt.figure(figsize=(W / 25.4, H / 25.4)); self.ax = self.fig.add_axes([0, 0, 1, 1]); self.ax.set_xlim(0, W); self.ax.set_ylim(0, H); self.ax.axis("off")
        self.ax.text(16, 282, self.title, fontsize=13, fontweight="bold", va="center"); self.ax.text(16, 275, self.sub, fontsize=7.5, color="#444", va="center")
        self.ax.plot([16, 194], [270.5, 270.5], color="#999", lw=0.5); self.ax.text(105, 9, self.foot + f" · page {self.n}", fontsize=5.5, ha="center", color="#666"); self.y = 263

    def close(self):
        if self.fig is not None: self.pdf.savefig(self.fig); plt.close(self.fig); self.fig = None

    def room(self, h):
        if self.y - h < 18: self.new()

    def head(self, text):
        self.room(16); self.y -= 3; self.ax.text(16, self.y, text, fontsize=9.5, fontweight="bold", color="#0d4f4f", va="top"); self.y -= 7

    def para(self, text, size=8, indent=0, color="black", width=None, style="normal", mono=False):
        width = width or int((178 - indent) / (size * (0.212 if not mono else 0.26)))
        for line in (textwrap.wrap(text, width) or [""]):
            self.room(5); self.ax.text(16 + indent, self.y, line, fontsize=size, va="top", color=color, style=style, family="DejaVu Sans Mono" if mono else "DejaVu Sans"); self.y -= size * 0.52
        self.y -= 1.2

    def lines(self, n=2):
        for _ in range(n):
            self.room(8); self.y -= 6.5; self.ax.plot([16, 194], [self.y, self.y], color="#bbb", lw=0.4)
        self.y -= 3

    def network(self, model: EduModel, height=58):
        """The accepted model as a drawing: lines are interfaces, arrows binding dependencies, dotted lines competitions."""
        self.room(height + 8); names = model.names; n = len(names); cx, cy, r = 105, self.y - height / 2, height / 2 - 7
        pos = {x: (cx + 1.9 * r * math.cos(math.pi / 2 + 2 * math.pi * i / n), cy + r * math.sin(math.pi / 2 + 2 * math.pi * i / n)) for i, x in enumerate(names)}
        if n == 2: pos = {names[0]: (cx - 25, cy), names[1]: (cx + 25, cy)}
        for a, b in model.engine_model().interfaces: self.ax.plot([pos[a][0], pos[b][0]], [pos[a][1], pos[b][1]], color="#333", lw=1.0, zorder=1)
        for a, b in model.competitions:
            self.ax.plot([pos[a][0], pos[b][0]], [pos[a][1], pos[b][1]], color="#a33", lw=0.9, ls=":", zorder=1)
            self.ax.text((pos[a][0] + pos[b][0]) / 2, (pos[a][1] + pos[b][1]) / 2, "or", fontsize=5.5, color="#a33", ha="center", va="center", style="italic", bbox=dict(fc="white", ec="none", pad=0.4), zorder=2)
        for g, after in model.dependencies:
            for b in g:
                (x1, y1), (x2, y2) = pos[b], pos[after]; mx, my = x1 + 0.62 * (x2 - x1), y1 + 0.62 * (y2 - y1)
                if frozenset((b, after)) not in {frozenset(e) for e in model.interfaces}: self.ax.plot([x1, x2], [y1, y2], color="#a33", lw=0.6, ls=(0, (1, 2)), zorder=1)
                self.ax.annotate("", xy=(mx, my), xytext=(x1 + 0.38 * (x2 - x1), y1 + 0.38 * (y2 - y1)), arrowprops=dict(arrowstyle="-|>", color="#a33", lw=0.9), zorder=2)
        for x in names:
            w = 4 + 1.55 * len(x)
            self.ax.add_patch(FancyBboxPatch((pos[x][0] - w / 2, pos[x][1] - 3), w, 6, boxstyle="round,pad=0,rounding_size=1.5", fc=FILL[model.kind(x)] if x != model.nucleus else "#cfe3ff", ec="#222", lw=0.7, zorder=3))
            self.ax.text(pos[x][0], pos[x][1], x, fontsize=6.3, ha="center", va="center", zorder=4)
        self.y -= height
        key = "lines: interfaces" + (" · arrows: must be bound before" if model.dependencies else "") + (" · dotted: never in one complex" if model.competitions else "") + (f" · blue: the nucleus {model.nucleus}" if model.nucleus else "")
        self.ax.text(105, self.y, key, fontsize=5.8, color="#555", ha="center", va="top"); self.y -= 6


FOOT = "Molecular Jigsaw · every number on this page is computed with the exact calculation of Protein Complex Jigsaw"
j = " + ".join


def _tasks(model: EduModel, A: dict, stage: int = 4):
    """(kind, question, answer) triples: build, predict, remove, explain, and what the model leaves out.

    Each task carries the stage of the progression it belongs to, and `stage` keeps the tasks up to that one:
    1 what can happen, 2 what the evidence forbids, 3 what a perturbation changes and what is likely,
    4 judging an answer.  The stages are cumulative, so stage 4 is the whole sheet.
    """
    if stage not in (1, 2, 3, 4): raise ValueError("stage is 1, 2, 3 or 4, not %r" % (stage,))
    T = []; trees = A["assembly_trees"]; bo = A.get("binding_orders")
    if A["complete_complex_forms"]:
        if bo:
            ans = f"{bo['allowed']} of the {bo['conceivable']} conceivable orders."
            if bo["listed"] and len(bo["listed"]) <= 12: ans += " " + "; ".join(" > ".join(o) for o in bo["listed"]) + "."
            T.append(("Build", 1, f"Start from {bo['nucleus']} and add one piece at a time; a piece can be added when one of its connectors fits a piece already there and its rules allow it. Find every possible order. How many are there?", ans))
        T.append(("Build", 1, "Now let groups of pieces form separately and then join (two groups join when a connector of one fits the other). In how many ways can the whole complex be built? Count each way once.",
                  f"{trees} assembly tree{'s' if trees != 1 else ''}; {A['allowed_subcomplexes']['number']} different subcomplexes can exist on the way, single pieces included."))
    else:
        ls = A["allowed_subcomplexes"]["listed"]
        T.append(("Build", 1, "Try to put all the pieces into one complex. Then list every complex, of any size, that the pieces and rules allow.",
                  f"The complete complex cannot form: {A['why_not']}. {A['allowed_subcomplexes']['number']} subcomplexes are allowed, single pieces included" + (": " + "; ".join(j(x) for x in ls if len(x) > 1) + " and the single pieces." if ls else ".") +
                  " The largest are " + "; ".join(j(x) for x in A["largest_complexes"]) + "."))
    for a in A["asked"]:
        q = f"Before building: can {j(a['pieces'])} occur as a complex" + (" on the way to the whole complex? In how many of the ways you found?" if A["complete_complex_forms"] else "?")
        if not a["can_exist"]: ans = f"No: {a['why_it_cannot_exist']}."
        elif not A["complete_complex_forms"]: ans = "Yes, it is one of the allowed complexes."
        else:
            parts = []
            if "orders" in a: parts.append(f"on {a['orders']} of {a['of_orders']} binding orders" + (f" ({a['why_no_order']})" if a.get("why_no_order") else ""))
            parts.append(f"on {a['trees']} of {a['of_trees']} assembly trees" + (f" ({a['why_no_tree']})" if a.get("why_no_tree") else ""))
            ans = ("Yes: " if a["trees"] or a.get("orders") else "It can exist, but it is on no pathway: ") + "; ".join(parts) + "."
        T.append(("Predict", 2, q, ans))
    for r in A["removed"]:
        big = "; ".join(j(x) for x in r["largest_complexes_that_still_form"]) or "nothing"
        ans = f"The largest complexes that still form: {big}."
        if r["blocked_by_dependencies"]: ans += f" {', '.join(r['blocked_by_dependencies'])} cannot be added any more, because a piece that must come first is missing."
        if A["complete_complex_forms"] and r["trees_of_the_rest"]: ans += f" The remaining pieces still form one complex, in {r['trees_of_the_rest']} way{'s' if r['trees_of_the_rest'] != 1 else ''}."
        kinds = {model.kind(x) for x in r["removed"]}
        how = ("as when the enzyme that writes the modification is inhibited, or the modified residue is changed" if kinds == {"modification"} else "as when the drug is not given" if kinds == {"drug"} else "as a deletion would")
        T.append(("Remove", 3, f"Take away {j(r['removed'])}, {how}. What can still form?", ans))
    rm = [x for x in A.get("each_interface_removed", []) if x["assembly_trees"] == 0]
    if A["complete_complex_forms"] and "each_interface_removed" in A:
        keep = [x for x in A["each_interface_removed"] if x["assembly_trees"]]
        ans = ("Every one: " if not keep else ("None: " if not rm else "")) + ("; ".join(j(x["interface"]) for x in rm) if rm and keep else "")
        ans = (f"The complex cannot form without: {'; '.join(j(x['interface']) for x in rm)}." if rm else "No single interface is needed by every pathway.") + \
              (f" It still forms without: {'; '.join(j(x['interface']) + ' (' + str(x['assembly_trees']) + (' tree)' if x['assembly_trees'] == 1 else ' trees)') for x in keep)}." if keep else "") + \
              (" A network without loops has no spare interface." if A["loops"] == 0 else " An interface inside a loop can be replaced by the others: the loss is buffered.")
        T.append(("Remove", 3, "Cut each connector in turn, as a mutation that abolishes one interface would. Which interfaces does the complex need, and which can it do without?", ans))
    if "last_join" in A:
        lj = A["last_join"]; n = len(A["model"]["pieces"])
        ans = "; ".join(f"{r['smaller_part']} piece{'s' if r['smaller_part'] != 1 else ''} from {n - r['smaller_part']}: {r['cuts']} cut{'s' if r['cuts'] != 1 else ''}, the last join of {r['trees']} of {r['of_trees']} ways ({100 * r['trees'] / r['of_trees']:.0f}%)" for r in lj) + "."
        ans += " The last join, read backwards, is the first loss: an experiment that takes single complexes apart is compared with the shares of ways, not with the number of cuts."
        T.append(("Take apart", 3, "Cut the finished complex in two parts that are each an allowed complex. How many pieces can the smaller part have, and in how many ways? Which cut ends the most ways of building?", ans))
    ex = [a for a in A["asked"] if not a["can_exist"] or (A["complete_complex_forms"] and (a.get("why_no_tree") or a.get("why_no_order")))]
    if ex: T.append(("Explain", 2, "For each complex that could not be built, or that is on no pathway, name the rule or the missing connector that is responsible.",
                     " ".join(f"{j(a['pieces'])}: {a.get('why_it_cannot_exist') or a.get('why_no_tree') or a.get('why_no_order')}." for a in ex)))
    if "identical_pieces" in A:
        ip = A["identical_pieces"]; c = ip["classes"][0] if ip["classes"] else None
        ans = f"{ip['trees_up_to_symmetry']} of the {trees} trees are different when identical pieces are exchanged."
        if c and c["copies"] > 1: ans += f" {j(c['pieces'])} is on {round(c['one_copy'] * trees)} of {trees} trees; one or another of its {c['copies']} copies on {round(c['any_copy'] * trees)} of {trees}, which is the number to compare with an experiment that cannot tell the copies apart."
        T.append(("Advanced", 4, "Some pieces are identical (" + "; ".join(" = ".join(g) for g in ip["groups"]) + "). How many of your ways of building are really different? Which number would an experiment see?", ans))
    if A["complete_complex_forms"] and trees > 1:
        if A["scores_can_rank_trees"]:
            ans = "Yes: the interfaces form a loop, so the ways of building differ in which interfaces are closed together."
            if "with_scores" in A and A["with_scores"]["supports"]: ans += " With the scores of the model: " + "; ".join(f"{j(s['pieces'])} {s['without']:.3f} without scores, {s['with_scores']:.3f} with" for s in A["with_scores"]["supports"] if s["with_scores"] is not None) + "."
        else: ans = "No: the interfaces form no loop. Every way of building uses each interface in exactly one join, so every way multiplies the same numbers."
        T.append(("Advanced", 3, "Suppose every interface had a score for its size or strength. Could the scores make one way of building more likely than another?", ans))
    T.append(("Discuss", 1, "What does this model leave out?", " ".join(x[0].upper() + x[1:] + "." for x in A["left_out"]) or "No rates, amounts or affinities; a piece, once added, does not leave."))
    return [(kind, q, ans) for kind, st, q, ans in T if st <= stage]


def write_card(model: EduModel, A: dict, path, notes_path=None, stage: int = 4):
    """One page for a class or an outreach session.  The notes for the person who leads it are written to
    notes_path, a file of its own, so that printing the card for a class cannot hand out the answers."""
    with PdfPages(path) as pdf:
        p = Page(pdf, "Build a protein machine", model.title, FOOT)
        p.para("Proteins often work only when several of them join into a complex. In this activity you are the cell: you build the complex from pieces and find out in which ways it can be built.", 8.5)
        if model.background: p.para(model.background, 8.5)
        p.network(model)
        p.head("Round 1 · Build"); p.para("Lay out the pieces. A tab fits only the socket with the same number and shape. " + ("A piece marked \"waits\" needs another piece first; find out which. " if model.dependencies else "") + ("Pieces with a dashed outline cannot both be there. " if model.competitions else "") +
                                            (f"Start from {model.nucleus} and add one piece at a time. " if model.nucleus else "") + "Write down your order, take the complex apart and find a different one.")
        p.lines(3)
        p.head("Round 2 · Predict"); p.para("Before you try: which of these can be built? " + "   ".join("[  ] " + j(a["pieces"]) for a in A["asked"])); p.lines(1)
        p.head("Round 3 · Remove"); p.para("One piece is missing" + (", or a modification is not there" if any(q.kind == "modification" for q in model.pieces) else "") + ". What can the cell still build? Try: " + "; ".join("without " + j(r["removed"]) for r in A["removed"]) + "."); p.lines(2)
        p.head("Round 4 · Explain"); p.para("Choose something that could not be built. Which connector or which rule stopped you?"); p.lines(2)
        p.close()
    if notes_path is None: return
    with PdfPages(notes_path) as pdf:
        p = Page(pdf, "Notes for the person who leads the session", model.title, FOOT)
        for kind, q, ans in _tasks(model, A, stage):
            p.para(f"{kind}. {q}", 7.6, color="#333"); p.para(ans, 7.8, indent=4, color="#0d4f4f")
        p.close()


def write_worksheet(model: EduModel, A: dict, path, answers=False, stage: int = 4):
    with PdfPages(path) as pdf:
        p = Page(pdf, "Assembly pathways: " + ("answer key" if answers else "worksheet") + ("" if stage == 4 else ", stage %d" % stage), model.title, FOOT)
        if model.background: p.para(model.background, 8.3)
        p.para("The model: " + f"{len(model.pieces)} pieces, {len(A['model']['interfaces'])} interfaces" + (f", {len(model.dependencies)} binding dependenc{'y' if len(model.dependencies) == 1 else 'ies'}" if model.dependencies else "") +
               (f", {len(model.competitions)} competition{'s' if len(model.competitions) != 1 else ''}" if model.competitions else "") + (f". Source: {model.source}." if model.source else "."), 7.4, color="#444")
        p.network(model)
        last = None
        for i, (kind, q, ans) in enumerate(_tasks(model, A, stage), 1):
            if kind != last: p.head(kind); last = kind
            p.para(f"{i}. {q}", 8.2)
            if answers: p.para(ans, 8.0, indent=5, color="#0d4f4f")
            else: p.lines(2 if kind in ("Predict",) else 3)
        p.close()
