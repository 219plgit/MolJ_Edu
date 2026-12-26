"""Generate a compact probability diagram and accessible student/teacher packs."""
import csv
import json
import math
from pathlib import Path
from html import escape
from .assembly_probability import AssemblyTree, attribution, MODES, MAX_NODES
from .accessible import _prism, braille_dots, write_stl, LETTERS, BD

def fraction(p):
    return f"{p} ({float(p)*100:.1f}%)"

def text_html(path,title,lines):
    path.write_text('<!doctype html><html lang="en"><meta charset="utf-8"><title>'+escape(title)+'</title>'
        '<style>body{font:18px/1.5 system-ui;max-width:70ch;margin:2em auto;padding:1em}li{margin:.5em 0}</style>'
        '<h1>'+escape(title)+'</h1><ol>'+''.join('<li>'+escape(x)+'</li>' for x in lines)+'</ol></html>',encoding='utf-8')

def plot_first_events(trees,path):
    """Tree of first events, plus a conditional probability table for the queried pair."""
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyBboxPatch
    fig,axes=plt.subplots(len(trees),1,figsize=(10,3.8*len(trees)),squeeze=False)
    for ax,t in zip(axes[:,0],trees):
        ax.set_xlim(0,1); ax.set_ylim(0,1); ax.axis('off')
        title="Equal legal next-event choices" if t.mode=="next" and all(w==1 for w in t.weights.values()) else ("Equal complete pathways" if t.mode=="complete" else "Weighted next-event choices")
        ax.text(.02,.97,title,fontsize=15,weight='bold',va='top',color='#154f61')
        def box(x,y,w,h,txt,fc):
            ax.add_patch(FancyBboxPatch((x-w/2,y-h/2),w,h,boxstyle="round,pad=0.012",fc=fc,ec='#426473',lw=1))
            ax.text(x,y,txt,ha='center',va='center',fontsize=11)
        box(.15,.55,.24,.14,t.model.nucleus+' (start)','#e1eef2')
        moves=t.moves(t.root)
        if len(moves)>8: raise ValueError("Compact figure limited to eight first events; see accessible text and CSV")
        ys=[.84-(i+.5)*.70/max(1,len(moves)) for i in range(len(moves))]
        ax.text(.78,.89,'Conditional outcome probabilities',ha='center',weight='bold',fontsize=10)
        for (s,n,p),y in zip(moves,ys):
            ax.annotate('',xy=(.44,y),xytext=(.27,.55),arrowprops=dict(arrowstyle='->',color='#537888',lw=1.3))
            ax.text(.35,(y+.55)/2+(.025 if y>=.55 else -.025),str(p),ha='center',va='center',fontsize=11,
                    bbox=dict(fc='white',ec='none',pad=.3))
            box(.545,y,.21,min(.12,.52/max(1,len(moves))),n,'#fff5dc')
            d=t.distribution(first=n)
            ax.text(.67,y,' | '.join(str(d[o]) for o in t.outcomes),ha='left',va='center',fontsize=12)
        if not moves: ax.text(.5,.55,"No positive-weight next event: incomplete",ha='center')
        ax.text(.02,.035, "Outcome order: "+'  |  '.join(t.outcomes),fontsize=10,color='#344c57')
    fig.tight_layout(pad=1.1); fig.savefig(path,bbox_inches='tight'); plt.close(fig)

def export(model,pair,out,mode="next",weights=None):
    out=Path(out); student=out/'student'; teacher=out/'teacher'; tiles=teacher/'stl'
    for p in (student,teacher,tiles): p.mkdir(parents=True,exist_ok=True)
    t=AssemblyTree(model,pair,mode,weights)
    other="complete" if mode=="next" else "next"
    trees=[t]
    if t.g["total"]:
        trees.append(AssemblyTree(model,pair,other))
    labels=list(model.names)+["Incomplete"]
    if len(labels)>len(LETTERS): raise ValueError("Too many tactile token labels")
    key=[]
    for i,name in enumerate(labels):
        letter=LETTERS[i]; key.append(f"{letter}: {name}")
        tris=_prism([(-15,-12),(15,-12),(15,12),(-15,12)],0,3)
        for x,y in braille_dots(letter,-2,0):
            ring=[(x+BD/2*math.cos(2*math.pi*j/12),y+BD/2*math.sin(2*math.pi*j/12)) for j in range(12)]
            tris+=_prism(ring,2.8,3.6)
        write_stl(tris,tiles/f"{letter}.stl",letter)
    a,b=pair
    student_lines=[model.title, f"Start from {model.nucleus}. Use the molecular pieces and their binding rules.",
      f"Which can bind before the other: {a} or {b}? Predict the effect of the order on the mechanism.",
      "Draw the legal first branches. Compare equal probabilities for each available next event with equal probabilities for each complete pathway.",
      "Trace the legal paths; incomplete paths count as an outcome under next-event sampling.",
      "Change the relative availability of one or more pieces. Explain how the outcome probabilities change. Weights are hypothetical, not measured rates.",
      "Tactile identifiers: "+'; '.join(key)]
    answers=[]
    for tree in trees:
        answers += [f"Policy: {tree.mode}; {tree.g['total']} legal complete orders; {len(tree.g['states'])} reachable partial complexes.",
                    "Relative next-event weights: "+'; '.join(f"{n}: {p}" for n,p in tree.weights.items())]
        for _,n,p in tree.moves(tree.root):
            answers.append(f"First event {n}: {fraction(p)}; conditional outcome probabilities: "+'; '.join(f"{o}: {fraction(v)}" for o,v in tree.distribution(first=n).items()))
        answers+=["Overall outcomes: "+'; '.join(f"{o}: {fraction(v)}" for o,v in tree.distribution().items())]
        try: paths=tree.paths(MAX_NODES)
        except ValueError as exc: answers.append(str(exc)); continue
        with (teacher/f'paths_{tree.mode}.csv').open('w',newline='',encoding='utf-8') as f:
            writer=csv.writer(f); writer.writerow(['order','exact_probability','outcome'])
            for path,p,o in paths: writer.writerow([' -> '.join((model.nucleus,)+path),str(p),o])
    if weights:
        data=attribution(model,pair,weights)
        answers+=["Attribution relative to all weights equal to 1 (percentage points):"]+[
            n+": "+'; '.join(f"{o}: {float(v)*100:+.2f}" for o,v in d.items()) for n,d in data["shapley"].items()]
        (teacher/'attribution.json').write_text(json.dumps(data,default=str,indent=2),encoding='utf-8')
    for folder,title,lines in [(student,'Molecular assembly probability worksheet',student_lines),(teacher,'Assembly probability answers',answers)]:
        (folder/'activity.txt').write_text('\n\n'.join(lines)+'\n',encoding='utf-8')
        text_html(folder/'activity.html',title,lines)
    (teacher/'answers.json').write_text(json.dumps([tree.report() for tree in trees],default=str,indent=2),encoding='utf-8')
    if all(len(tree.moves(tree.root))<=8 for tree in trees): plot_first_events(trees,teacher/'first_events.pdf')
    (teacher/'printing.txt').write_text('Print STL tokens flat, in mm (30 x 24). Letters are raised uncontracted Braille identifiers; duplicate tokens to trace alternative branches. These are separate tokens, not a connected tactile board. Verify dimensions and legibility with target users before use. The HTML and text answer keys contain the same branch data as the diagram.\n',encoding='utf-8')
