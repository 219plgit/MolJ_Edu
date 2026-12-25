"""The flow of constructions through the partial complexes, on one sheet.

Every allowed binding order is a path from the nucleus to the complete complex.  If each complete order is
given the same weight, the share of orders that pass through a partial complex is its flow, and the share
that take one step is the flow of that step.  This is the quantity a generative flow network is trained to
reproduce; here it is counted exactly, so the sheet shows what such a network should learn, not what one
has learned.  Flow is conserved: what enters a partial complex leaves it, and every column sums to one.
"""
from .accessible import letter_of
from .engine.analyse import _Engine
from .model import EduModel

LIMIT = 90     # partial complexes; above this the sheet would be a tangle and says so instead


def flow_graph(model: EduModel):
    """Returns {states: {s: flow}, edges: {(s, t): flow}, layers: [[s]], names: {s: (piece, ...)}, total}."""
    if not model.nucleus: raise ValueError(f"{model.name}: the flow of constructions needs a nucleus in the model")
    eng = _Engine(model.engine_model(scores=False)); nuc = eng.nucleated(model.nucleus)
    if not nuc["total"]: raise ValueError(f"{model.name}: no binding order from {model.nucleus} builds the complete complex")
    down, s0, total = nuc["down"], nuc["s0"], nuc["total"]
    up, layer, layers = {s0: 1}, [s0], []
    while layer:                                           # forwards: the number of ways to reach each state
        layers.append(sorted(layer)); nxt = {}
        for s in layer:
            for t in nuc["nxt"][s]:
                if down[t]: nxt[t] = nxt.get(t, 0) + up[s]
        up.update(nxt); layer = list(nxt)
    states = {s: up[s] * down[s] / total for s in up}
    edges = {(s, t): up[s] * down[t] / total for s in up for t in nuc["nxt"][s] if down[t]}
    names = {s: tuple(n for i, n in enumerate(eng.m.names) if s >> i & 1) for s in up}
    for col in layers: assert abs(sum(states[s] for s in col) - 1.0) < 1e-9, "the flow is not conserved"
    return dict(states=states, edges=edges, layers=layers, names=names, total=total)


def write_flow(model: EduModel, path, g=None):
    """One A4 sheet, landscape: partial complexes in columns by size, steps as bands as wide as their flow."""
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    g = g or flow_graph(model)
    if len(g["states"]) > LIMIT:
        raise ValueError(f"{model.name}: {len(g['states'])} partial complexes are too many to draw on one sheet (limit {LIMIT})")
    fig = plt.figure(figsize=(11.69, 8.27)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 297); ax.set_ylim(0, 210); ax.axis("off")
    ax.text(12, 198, model.title + ": how the constructions flow", fontsize=12, fontweight="bold", va="center")
    ax.text(12, 190, f"{g['total']} binding orders from {model.nucleus}, each counted once. A band is as wide as the share of orders"
            " that take that step; a disc, the share that pass through that partial complex.", fontsize=7.2, color="#333", va="center")
    L = g["layers"]; x0, x1, ytop, ybot = 22, 275, 176, 40; pos = {}
    for i, col in enumerate(L):
        x = x0 + (x1 - x0) * i / max(1, len(L) - 1)
        col = sorted(col, key=lambda s: -g["states"][s])
        for j, s in enumerate(col): pos[s] = (x, ytop - (ytop - ybot) * (j + 0.5) / len(col))
        ax.text(x, 30, f"{i + 1} piece{'s' if i else ''}", ha="center", fontsize=6.5, color="#555")
    for (s, t), f in sorted(g["edges"].items(), key=lambda e: e[1]):
        (xa, ya), (xb, yb) = pos[s], pos[t]
        ax.plot([xa, xb], [ya, yb], color="#1b6e53", lw=0.4 + 9.0 * f, alpha=0.25 + 0.6 * f, solid_capstyle="round", zorder=2)
    dense = max(len(c) for c in L) > 14
    for s, (x, y) in pos.items():
        f = g["states"][s]
        ax.scatter([x], [y], s=18 + 420 * f, color="white", edgecolor="#0d4f4f", lw=1.0, zorder=3)
        added = "".join(sorted(letter_of(model, n).upper() for n in g["names"][s]))
        if not dense or f >= 0.15:
            ax.text(x, y - (4.2 + 5.5 * f ** 0.5), f"{added}  {f:.2f}".replace("0.", "."), ha="center", va="top", fontsize=5.4, color="#222", zorder=4)
    key = "   ".join(f"{letter_of(model, n).upper()} {n}" for n in model.names)
    ax.text(12, 18, key, fontsize=6.4, color="#222", va="center", wrap=True)
    ax.text(12, 10, "Counted exactly from the model: this is the flow a generative flow network is trained to reproduce. "
            "Every column sums to 1, because what enters a partial complex leaves it.", fontsize=6.2, color="#555", va="center")
    fig.savefig(path); plt.close(fig)
    return g
