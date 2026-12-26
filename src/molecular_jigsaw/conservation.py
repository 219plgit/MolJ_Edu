"""Comparative haemoglobin teaching activity; no evolutionary rate or affinity inference."""
from __future__ import annotations

import csv
import html
import json
from itertools import combinations
from pathlib import Path

DATA = Path(__file__).parent / "models" / "conservation"
CHAINS = ("alpha1", "beta1", "alpha2", "beta2")
PAIRS = (("alpha1", "beta1"), ("alpha2", "beta2"),
         ("alpha1", "beta2"), ("alpha2", "beta1"),
         ("alpha1", "alpha2"), ("beta1", "beta2"))


def global_identity(a: str, b: str) -> dict:
    """Needleman-Wunsch: match +1, mismatch -1, gap -2; diagonal/up/left tie order.
    Identity denominator includes all alignment columns, including gaps.
    """
    if not a or not b or any(c not in "ACDEFGHIKLMNPQRSTVWY" for c in a+b):
        raise ValueError("Sequences must be nonempty unambiguous amino-acid strings")
    n, m = len(a), len(b)
    score = [[0] * (m + 1) for _ in range(n + 1)]
    for i in range(1, n+1):
        score[i][0] = -2*i
    for j in range(1, m+1):
        score[0][j] = -2*j
    for i in range(1, n+1):
        for j in range(1, m+1):
            score[i][j] = max(score[i-1][j-1] + (1 if a[i-1] == b[j-1] else -1),
                              score[i-1][j] - 2, score[i][j-1] - 2)
    i, j = n, m
    x, y = [], []
    while i or j:
        if i and j and score[i][j] == score[i-1][j-1] + (1 if a[i-1] == b[j-1] else -1):
            x.append(a[i-1]); y.append(b[j-1]); i -= 1; j -= 1
        elif i and score[i][j] == score[i-1][j] - 2:
            x.append(a[i-1]); y.append("-"); i -= 1
        else:
            x.append("-"); y.append(b[j-1]); j -= 1
    x, y = "".join(reversed(x)), "".join(reversed(y))
    same = sum(c == d for c, d in zip(x, y))
    return {"identical": same, "columns": len(x), "identity": same / len(x),
            "aligned_reference": x, "aligned_query": y, "score": score[n][m]}


def read_case() -> dict:
    with (DATA/"haemoglobin_sequences.csv").open(newline="", encoding="utf-8") as f:
        sequence_rows = list(csv.DictReader(f))
    with (DATA/"haemoglobin_contacts.csv").open(newline="", encoding="utf-8") as f:
        contact_rows = list(csv.DictReader(f))
    cases = {}
    for row in sequence_rows:
        pdb = row["pdb"]
        case = cases.setdefault(pdb, {"pdb": pdb, "species": row["species"],
                                      "state": row["state"], "sequences": {}, "contacts": {}})
        if row["subunit"] in case["sequences"] or (case["species"],case["state"]) != (row["species"],row["state"]):
            raise ValueError("Duplicate or inconsistent sequence row")
        case["sequences"][row["subunit"]] = row["sequence"]
    for row in contact_rows:
        pair = "+".join(sorted((row["chain_a"], row["chain_b"])))
        contacts = cases[row["pdb"]]["contacts"]
        value = int(row["atom_pairs"])
        if pair in contacts or value < 0:
            raise ValueError("Duplicate or negative contact count")
        contacts[pair] = value
    expected = {"+".join(sorted(pair)) for pair in combinations(CHAINS, 2)}
    for case in cases.values():
        if set(case["sequences"]) != {"alpha","beta"} or set(case["contacts"]) != expected:
            raise ValueError("Each case must include both subunit sequences and all six pair counts")
        case["identity"] = {name: global_identity(cases["2HHB"]["sequences"][name], seq)
                            for name, seq in case["sequences"].items()}
    # A presence count is a count of the selected structures, not a population frequency.
    shared = {key: sum(case["contacts"][key] > 0 for case in cases.values()) for key in sorted(expected)}
    return {"reference": "2HHB", "cases": list(cases.values()), "contact_presence": shared,
            "definition": {"identity": "identical / all global-alignment columns (including gaps)",
                           "contact": "recorded atom-pair interface count > 0; three selected structures",
                           "limitations": "Not residue-specific conservation, phylogenetic conservation, binding affinity or assembly order."},
            "provenance": json.loads((DATA/"README.json").read_text(encoding="utf-8"))}


def _key(a, b):
    return "+".join(sorted((a,b)))


def draw(data, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch
    from matplotlib.lines import Line2D

    fig = plt.figure(figsize=(7.4, 5.1), facecolor="white")
    fig.text(.025,.96,"Haemoglobin: sequence identity and structural contact retention",fontsize=13.0,weight="bold")
    fig.text(.025,.91,"Tile fill: identity to human sequence (%)  |  Connector: observed contact across selected structures",fontsize=9.0)
    colors = {"shared":"#157A6E","variable":"#BC651B"}
    total = len(data["cases"])
    for k, case in enumerate(data["cases"]):
        ax = fig.add_axes([.035+k*.325,.44,.28,.40])
        ax.set(xlim=(0,2.4),ylim=(0,2.15),aspect="equal")
        ax.axis("off")
        ax.set_title(f"{case['species']} · {case['pdb']}\n{case['state']}",fontsize=11.2,fontweight="bold",pad=5)
        pos = {"alpha1":(.43,1.67),"beta1":(1.97,1.67),"alpha2":(.43,.48),"beta2":(1.97,.48)}
        # Draw edges first; node tiles cover their ends.
        for a,b in PAIRS:
            key = _key(a,b)
            if case["contacts"][key] > 0:
                x,y = zip(pos[a],pos[b]); is_shared = data["contact_presence"][key] == total
                ax.plot(x,y,color=colors["shared" if is_shared else "variable"],
                        lw=2.7 if is_shared else 2.5,ls="-" if is_shared else "--",
                        solid_capstyle="round",zorder=1)
        for node,(x,y) in pos.items():
            kind=node[:-1]
            ident=case["identity"][kind]["identity"]
            shade=plt.colormaps["Blues"](.19+.60*ident)
            tile=FancyBboxPatch((x-.39,y-.32),.78,.64,boxstyle="round,pad=0.025,rounding_size=0.05",
                                facecolor=shade,edgecolor="#23445D",lw=1.05,zorder=3)
            ax.add_patch(tile)
            label=("α" if kind=="alpha" else "β")+node[-1]
            text_color="white" if ident >= .80 else "#172F46"
            ax.text(x,y+.10,label,ha="center",va="center",fontsize=12,weight="bold",color=text_color,zorder=4)
            ax.text(x,y-.13,f"{100*ident:.0f}%",ha="center",va="center",fontsize=9,color=text_color,zorder=4)
    fig.legend(handles=[Line2D([0],[0],color=colors["shared"],lw=2.7,label=f"Shared contact ({total}/{total})"),
                        Line2D([0],[0],color=colors["variable"],linestyle="--",lw=2.5,label="Contact recorded only in a subset")],
               loc="center",bbox_to_anchor=(.50,.406),ncol=2,frameon=False,fontsize=9.2)
    ax=fig.add_axes([.035,.112,.93,.238]); ax.axis("off")
    groups=[("α₁–β₁ and α₂–β₂",PAIRS[:2]),("α₁–β₂ and α₂–β₁",PAIRS[2:4]),
            ("α₁–α₂",PAIRS[4:5]),("β₁–β₂",PAIRS[5:])]
    rows=[]
    for label,pairs in groups:
        rows.append([label]+[", ".join(str(c["contacts"][_key(*pair)]) if c["contacts"][_key(*pair)] else "ND"
                                      for pair in pairs) for c in data["cases"]])
    table=ax.table(cellText=rows,colLabels=["Interface atom pairs (5 Å)"]+[c["pdb"] for c in data["cases"]],
                   colWidths=[.40,.20,.20,.20],loc="center",cellLoc="center",bbox=[0,0,1,1])
    table.auto_set_font_size(False);table.set_fontsize(9.4)
    for (r,c),cell in table.get_celld().items():
        cell.set_edgecolor("#DCE4E9");cell.set_linewidth(.6)
        cell.set_facecolor("#EAF0F5" if r==0 else ("#E7F5F2" if r<4 else "#FFF1E4"))
        if r==0: cell.set_text_props(weight="bold",fontsize=9.0)
        elif c==0: cell.set_text_props(ha="left")
    fig.text(.035,.075,"ND = not detected by the original extraction; not a claim that binding is impossible.",fontsize=8.5,color="#45576B")
    fig.text(.035,.037,"Three selected structures; cattle pH 5.7 is not condition-matched. Contact count is not affinity.",fontsize=8.5,color="#45576B")
    fig.savefig(path);plt.close(fig)


def write_materials(out):
    data = read_case(); out = Path(out)
    student, teacher = out/"student", out/"teacher"
    student.mkdir(parents=True,exist_ok=True);teacher.mkdir(parents=True,exist_ok=True)
    draw(data, student/"conservation_card.pdf")
    (teacher/"results.json").write_text(json.dumps(data,indent=2,ensure_ascii=False),encoding="utf-8")
    questions = [
        "Compare the sequence identities of shark and cattle alpha and beta globins to human. Are homologous proteins necessarily identical?",
        "Which contacts are observed in all three structures? Is a beta–beta contact observed in each?",
        "Compare the sizes of the two alpha–beta contact classes in human and shark. Can this support a hypothesis about which contacts form early?",
        "Does a small or undetected structural contact prove that the interaction is weak or impossible? What would you measure next?",
        "Why should the same molecular state be compared across species? Compare shark deoxy with CO-bound shark using the supplementary table."
    ]
    rows = []
    for case in data["cases"]:
        ids=case["identity"]
        rows.append(f"<tr><td>{html.escape(case['species'])} ({case['pdb']}; {html.escape(case['state'])})</td>"
                    + "".join(f"<td>{100*ids[k]['identity']:.1f}% ({ids[k]['identical']}/{ids[k]['columns']})</td>" for k in ("alpha","beta"))+"</tr>")
    seq_table="<table><caption>Sequence identity to human</caption><thead><tr><th>Structure</th><th>Alpha</th><th>Beta</th></tr></thead><tbody>"+"".join(rows)+"</tbody></table>"
    contact_rows=[]
    for a,b in PAIRS:
        key=_key(a,b)
        contact_rows.append("<tr><th>"+a+"–"+b+"</th>"+"".join(
            f"<td>{c['contacts'][key] or 'ND'}</td>" for c in data["cases"])+
            f"<td>{data['contact_presence'][key]}/{len(data['cases'])}</td></tr>")
    contact_table="<table><caption>Structural interface atom-pair counts (5 Å); ND = not detected</caption><thead><tr><th>Pair</th>"+ "".join(f"<th>{c['pdb']}</th>" for c in data["cases"])+"<th>Recorded in structures</th></tr></thead><tbody>"+"".join(contact_rows)+"</tbody></table>"
    style="<style>body{font-family:system-ui,sans-serif;max-width:48rem;margin:2rem auto;line-height:1.55;padding:0 1rem}table{border-collapse:collapse;width:100%;margin:1rem 0}th,td{border:1px solid #8a9ba8;padding:.35rem;text-align:left}caption{font-weight:bold;text-align:left}</style>"
    def page(title,body):
        return f'<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>{title}</title>{style}<h1>{title}</h1>{body}</html>'
    (student/"worksheet.html").write_text(page("Evolutionary conservation and binding",
        "<p>Undergraduate activity. Tile fill encodes whole-chain identity to human; connector style encodes whether the corresponding structural contact is observed in all three selected entries. The accessible tables below give the same numbers.</p>"+seq_table+contact_table+
        "<ol>"+"".join(f"<li>{html.escape(q)}</li>" for q in questions)+"</ol><p>Use the standard haemoglobin pack to build the shared interaction graph; compare it with the bovine graph. A structural contact does not prove affinity or a particular binding order.</p>"),encoding="utf-8")
    answers = [
        "Both shark chains are less identical to the human reference than the corresponding cattle chains. Sequence identity and conservation of contact topology are different.",
        "Five contacts are recorded in all three structures (four alpha–beta contacts and alpha1–alpha2). The beta1–beta2 contact is recorded only in 2QSP.",
        "The within-dimer alpha–beta contact class has more atom pairs than the cross-dimer class in both deoxy structures. This supports a candidate, not an experimentally determined, assembly pathway.",
        "No. Atom-pair counts depend on the contact definition and structural conformation; absence does not prove impossibility. Measure binding or assembly under comparable conditions, e.g. native mass spectrometry or a targeted interface perturbation.",
        "Ligand and pH conditions can change contacts without evolutionary change. In the previously computed shark CO table the same five interfaces are recorded but several contact sizes differ."
    ]
    (teacher/"answers.html").write_text(page("Evolutionary conservation: teacher key",
        seq_table+contact_table+"<ol>"+"".join(f"<li>{html.escape(a)}</li>" for a in answers)+"</ol>"+
        "<p>Pairwise Needleman–Wunsch global alignment: match +1, mismatch −1, gap −2, diagonal/up/left tie priority; denominator all alignment columns including gaps. This is not a phylogenetically corrected conservation score. For sources see results.json.</p>"),encoding="utf-8")
    return data
