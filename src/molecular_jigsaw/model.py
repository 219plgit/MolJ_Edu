"""A teaching model: pieces, interfaces, binding dependencies and competitions, with the questions put to it."""
from __future__ import annotations
import re
import csv, json, os
from dataclasses import dataclass, field
from .engine import Model

KINDS = ("protein", "modification", "drug", "precursor", "complex", "nucleic acid", "fold")
HERE = os.path.dirname(os.path.abspath(__file__))


@dataclass
class Piece:
    name: str
    kind: str = "protein"
    note: str = ""
    pdb: str = ""            # the code of a structure in the Protein Data Bank that holds this piece; printed on it


@dataclass
class EduModel:
    name: str
    pieces: list
    interfaces: list                                  # [(a, b)]
    dependencies: list = field(default_factory=list)  # [((a, c, ...), after)]: at least one of the group before `after`
    competitions: list = field(default_factory=list)  # [(a, b)]
    scores: dict = field(default_factory=dict)        # {frozenset((a, b)): score}
    sources: dict = field(default_factory=dict)       # {frozenset((a, b)): text}
    reasons: dict = field(default_factory=dict)       # {("dependency" | "competition", first, second): text}
    title: str = ""
    nucleus: str = None
    ask: list = field(default_factory=list)           # subcomplexes asked about: [(a, b, ...)]
    remove: list = field(default_factory=list)        # pieces taken away together: [(a, ...)]
    same: list = field(default_factory=list)          # groups of identical pieces
    left_out: list = field(default_factory=list)      # what the model does not say
    take_apart: bool = False                          # also ask which part comes off in one cut (the last join)
    background: str = ""
    source: str = ""

    def __post_init__(self):
        names = [p.name for p in self.pieces]
        if len(set(names)) != len(names): raise ValueError("piece names must be unique")
        for p in self.pieces:
            if p.kind not in KINDS: raise ValueError(f"{p.name}: kind must be one of {', '.join(KINDS)}")
        self.title = self.title or self.name
        self.dependencies = [((g,) if isinstance(g, str) else tuple(g), a) for g, a in self.dependencies]
        self.engine_model()                                # checks every name

    @property
    def names(self): return [p.name for p in self.pieces]

    def kind(self, name): return next(p.kind for p in self.pieces if p.name == name)

    def engine_model(self, scores=True):
        return Model(self.names, list(self.interfaces), [(g if len(g) > 1 else g[0], a) for g, a in self.dependencies],
                     list(self.competitions), dict(self.scores) if scores else {})

    def loops(self):
        seen = {}
        def find(x):
            while seen.setdefault(x, x) != x: x = seen[x]
            return x
        for a, b in self.interfaces: seen[find(a)] = find(b)
        comps = len({find(x) for x in self.names})
        return len({frozenset(e) for e in self.interfaces}) - len(self.names) + comps

    # ---- files ------------------------------------------------------------------------------------------------------
    @classmethod
    def from_dir(cls, path):
        """interfaces.csv (protein_a, protein_b; optional score, source); optional pieces.csv (name, kind, note, pdb),
        rules.csv (rule, first, second, reason) and model.json (title, nucleus, ask, remove, same, take_apart, left_out, background)."""
        def rows(f):
            p = os.path.join(path, f)
            if not os.path.exists(p): return []
            with open(p, newline="", encoding="utf-8") as fh: return list(csv.DictReader(fh))
        inter = rows("interfaces.csv")
        if not inter: raise ValueError(f"{path}: interfaces.csv is missing or empty")
        meta = {}
        if os.path.exists(os.path.join(path, "model.json")):
            with open(os.path.join(path, "model.json"), encoding="utf-8") as fh: meta = json.load(fh)
        sc = meta.get("score_column") or next((c for c in ("score", "atom_pairs", "interface_residues") if c in inter[0]), None)
        pairs = [(r["protein_a"].strip(), r["protein_b"].strip()) for r in inter]
        pieces = [Piece(r["name"].strip(), (r.get("kind") or "protein").strip(), (r.get("note") or "").strip(), (r.get("pdb") or "").strip()) for r in rows("pieces.csv")]
        for q in pieces:
            if q.pdb and not re.fullmatch(r"[0-9][A-Za-z0-9]{3}(, ?[0-9][A-Za-z0-9]{3})?", q.pdb):
                raise ValueError(f"{path}: pieces.csv gives the piece {q.name} the PDB code '{q.pdb}'; a code is a digit and three letters or digits, such as 1KIL (two at most, separated by a comma)")
        known = {p.name for p in pieces}
        for a, b in pairs:
            for x in (a, b):
                if x not in known: pieces.append(Piece(x)); known.add(x)
        deps, comps, reasons = [], [], {}
        for r in rows("rules.csv"):
            kind = r["rule"].strip().lower(); first, second = r["first"].strip(), r["second"].strip()
            if kind == "dependency": deps.append((tuple(x.strip() for x in first.split("|")), second))
            elif kind == "competition": comps.append((first, second))
            else: raise ValueError(f"rules.csv: rule must be 'dependency' or 'competition', not {kind!r}")
            if (r.get("reason") or "").strip(): reasons[(kind, first, second)] = r["reason"].strip()
        split = lambda xs: [tuple(y.strip() for y in x.split("+")) if isinstance(x, str) else tuple(x) for x in xs]
        nuc = meta.get("nucleus")
        if nuc and nuc in known: pieces.sort(key=lambda p: p.name != nuc)
        return cls(name=meta.get("name", os.path.basename(os.path.normpath(path))), pieces=pieces, interfaces=pairs, dependencies=deps, competitions=comps,
                   scores={frozenset(p): float(r[sc]) for p, r in zip(pairs, inter)} if sc and all((r.get(sc) or "").strip() for r in inter) else {},
                   sources={frozenset(p): (r.get("source") or "").strip() for p, r in zip(pairs, inter) if (r.get("source") or "").strip()},
                   reasons=reasons, title=meta.get("title", ""), nucleus=nuc, ask=split(meta.get("ask", [])), remove=split(meta.get("remove", [])),
                   same=[list(g) for g in meta.get("same", [])], left_out=list(meta.get("left_out", [])), take_apart=bool(meta.get("take_apart", False)), background=meta.get("background", ""),
                   source=meta.get("source", ""))

    @classmethod
    def builtin(cls, name):
        path = os.path.join(HERE, "models", name)
        if not os.path.isdir(path): raise ValueError(f"no built-in model {name!r}; available: {', '.join(builtin_names())}")
        return cls.from_dir(path)

    @classmethod
    def load(cls, name_or_dir):
        return cls.from_dir(name_or_dir) if os.path.isdir(name_or_dir) else cls.builtin(name_or_dir)


def builtin_names():
    d = os.path.join(HERE, "models")
    return sorted(x for x in os.listdir(d) if os.path.isfile(os.path.join(d, x, "interfaces.csv")))
