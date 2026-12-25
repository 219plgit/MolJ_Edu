"""From a structure, or from a table of interfaces, to a model directory."""
from __future__ import annotations
import csv, json, os


def _write(out, pairs, title, source, nucleus=None, score="atom_pairs"):
    os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, "interfaces.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(["protein_a", "protein_b", "score", "source"])
        for a, b, s, src in pairs: w.writerow([a, b, s, src])
    names = []
    for a, b, _, _ in pairs:
        for x in (a, b):
            if x not in names: names.append(x)
    meta = dict(name=os.path.basename(os.path.dirname(os.path.normpath(out))) if os.path.basename(os.path.normpath(out)) == "model" else os.path.basename(os.path.normpath(out)), title=title, source=source, ask=[f"{a}+{b}" for a, b, _, _ in pairs[:3]], remove=[names[-1]],
                left_out=["no rates, amounts or affinities: the model says what can exist and in which order pieces can be added, not how fast or how often", "a piece, once added, does not leave",
                          "a structure gives interfaces only: binding dependencies and competitions come from other evidence and are added in rules.csv"])
    if nucleus: meta["nucleus"] = nucleus
    with open(os.path.join(out, "model.json"), "w", encoding="utf-8") as f: json.dump(meta, f, indent=1, ensure_ascii=False)
    return out


def model_from_structure(path, out, names=None, nucleus=None, title=None, cutoff=5.0, min_residues=3):
    """Reads the interfaces between the chains of a deposited structure or of a predicted model (mmCIF or PDB) with the
    extraction of PCJ (heavy atoms within `cutoff` angstrom) and writes a model directory.  `names`: {chain: piece name}."""
    from .engine.contacts import chain_interfaces                # needs Biopython
    chains, rows = chain_interfaces(path, cutoff, min_residues)
    ren = dict(names or {}); src = f"{os.path.basename(path)}, heavy atoms within {cutoff:g} A"
    pairs = [(ren.get(r["chain_a"], r["chain_a"]), ren.get(r["chain_b"], r["chain_b"]), r["atom_pairs"], src) for r in rows]
    if not pairs: raise ValueError(f"{path}: no interface between chains was found")
    return _write(out, pairs, title or f"From the structure {os.path.basename(path)}", src, nucleus)


def model_from_table(path, out, nucleus=None, title=None, columns=("protein_a", "protein_b")):
    """A table with one interface per row (two name columns; optional score and source columns) becomes a model directory."""
    with open(path, newline="", encoding="utf-8") as f: rows = list(csv.DictReader(f))
    sc = next((c for c in ("score", "atom_pairs", "interface_residues") if rows and c in rows[0]), None)
    pairs = [(r[columns[0]].strip(), r[columns[1]].strip(), r.get(sc, "") if sc else "", (r.get("source") or r.get("evidence") or "").strip()) for r in rows]
    return _write(out, pairs, title or f"From the table {os.path.basename(path)}", f"table {os.path.basename(path)}", nucleus)


def contact_residues(path, cutoff=5.0, min_residues=3, min_chain_residues=20):
    """Which residues of each chain touch which other chain, and the residue at every position.

    The extraction of PCJ counts the residues in contact but does not keep them, and a predicted modification
    can only be placed in an interface if they are known.  This reads the same structure with the same rule and
    returns ({(chain_a, chain_b): (residues_a, residues_b)}, {chain: {number: three-letter name}}).
    """
    from Bio.PDB import MMCIFParser, NeighborSearch, PDBParser
    cif = os.path.splitext(path)[1].lower() in (".cif", ".mmcif")
    model = next(iter((MMCIFParser(QUIET=True) if cif else PDBParser(QUIET=True)).get_structure("s", path)))
    atoms, residue = [], {}
    for chain in model:
        keep = [r for r in chain if r.id[0] == " "]
        if len(keep) < min_chain_residues:
            continue
        residue[chain.id] = {r.id[1]: r.get_resname() for r in keep}
        for r in keep:
            atoms += [a for a in r if (a.element or "").upper() not in ("H", "D")]
    touch = {}
    for a, b in NeighborSearch(atoms).search_all(cutoff, level="A"):
        ra, rb = a.get_parent(), b.get_parent()
        ca, cb = ra.get_parent().id, rb.get_parent().id
        if ca == cb or ca not in residue or cb not in residue:
            continue
        if ca > cb:
            ca, cb, ra, rb = cb, ca, rb, ra
        p = touch.setdefault((ca, cb), (set(), set()))
        p[0].add(ra.id[1])
        p[1].add(rb.id[1])
    return {k: v for k, v in touch.items() if len(v[0]) >= min_residues and len(v[1]) >= min_residues}, residue
