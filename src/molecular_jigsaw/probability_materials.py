"""Printable tactile event tiles and accessible text for finite probability models."""
from pathlib import Path
from html import escape
import math,json
from .probability_tree import MODELS,report
from .accessible import _prism,braille_dots,write_stl,LETTERS,BD

def export(name,out):
    tree,ref,alt=MODELS[name]; data=report(name); out=Path(out)
    student=out/'student'; teacher=out/'teacher'; tiles=teacher/'stl'
    for p in (student,teacher,tiles): p.mkdir(parents=True,exist_ok=True)
    labels=list(ref)+list(data['reference']); lines=[]
    for i,label in enumerate(labels):
        letter=LETTERS[i]; lines.append(f'{letter}: {label}')
        tris=_prism([(-15,-12),(15,-12),(15,12),(-15,12)],0,3)
        for x,y in braille_dots(letter,-2,0):
            ring=[(x+BD/2*math.cos(2*math.pi*j/12),y+BD/2*math.sin(2*math.pi*j/12)) for j in range(12)]
            tris+=_prism(ring,2.8,3.6)
        write_stl(tris,tiles/f'{letter}.stl',letter)
    text='\n'.join(lines)+'\nHypothetical teaching probabilities. Arrange event tiles in a tree; use duplicate tiles for repeated events.\nReference parameters:\n'+ '\n'.join(f'{k}: {v}' for k,v in ref.items())+'\nPredict outcomes before consulting the teacher key.\n'
    (student/'key.txt').write_text(text,encoding='utf8')
    (student/'worksheet.html').write_text('<html lang="en"><meta charset="utf-8"><title>Probability activity</title><h1>Probability activity</h1><pre>'+escape(text)+'</pre></html>',encoding='utf8')
    (teacher/'answers.json').write_text(json.dumps(data,default=float,indent=2))
    (teacher/'answers.html').write_text('<html lang="en"><meta charset="utf-8"><title>Answers</title><h1>Outcome probabilities and attribution</h1><pre>'+escape(json.dumps(data,default=float,indent=2))+'</pre></html>')
    plot_tree(name,teacher/'tree.pdf')
    (teacher/'printing.txt').write_text('STL units mm. Print flat, 30 x 24 mm tiles, raised uncontracted Braille letter identifiers. Duplicate as needed. Use the text key for meanings. Check dot dimensions, adhesion and tactile legibility with an accessibility specialist before classroom use. These are event tokens, not a connected tactile tree.\n')

def plot_tree(name, path):
    """Render the declared reference tree, with probabilities on every branch."""
    import matplotlib.pyplot as plt
    from fractions import Fraction as F
    from .probability_tree import Branch
    tree,ref,_=MODELS[name]
    rows=[]; edges=[]
    def visit(node,depth,mass):
        idx=len(rows); rows.append(None)
        if isinstance(node,str):
            y=sum(r is not None and r[3] for r in rows)
            rows[idx]=(depth,y,node,True,mass)
        else:
            p=F(str(ref[node.parameter]))
            yes=visit(node.yes,depth+1,mass*p); no=visit(node.no,depth+1,mass*(1-p))
            y=(rows[yes][1]+rows[no][1])/2
            rows[idx]=(depth,y,node.parameter,False,mass)
            edges.extend([(idx,yes,p,"yes"),(idx,no,1-p,"no")])
        return idx
    visit(tree,0,F(1))
    maxdepth=max(r[0] for r in rows); nleaves=sum(r[3] for r in rows)
    fig,ax=plt.subplots(figsize=(max(8,2.2*(maxdepth+1)),max(3,0.83*nleaves+1)))
    ax.axis('off'); ax.set_xlim(-.48,maxdepth+.64); ax.set_ylim(nleaves-.3,-.7)
    for a,b,p,label in edges:
        x,y,*_=rows[a]; x2,y2,*_=rows[b]
        ax.annotate('',xy=(x2-.30,y2),xytext=(x+.30,y),
                    arrowprops=dict(arrowstyle='->',lw=1.2,color='#527687'))
        ax.text((x+x2)/2,(y+y2)/2-.12,f'{label}: {float(p):g}',ha='center',va='center',fontsize=10,bbox=dict(fc='white',ec='none',pad=.3))
    for x,y,label,leaf,mass in rows:
        txt=label.capitalize() if not leaf else f"{label}\nPath: {float(mass)*100:g}%"
        ax.text(x,y,txt,ha='center',va='center',fontsize=11,
                bbox=dict(boxstyle='round,pad=.5',fc='#fff3d4' if leaf else '#e1eef2',ec='#426473'))
    ax.set_title(("Protein quality control" if name=='quality_control' else "Phosphorylation-dependent Grb2 recruitment")+" — hypothetical reference probabilities",loc='left',fontsize=14,weight='bold',color='#154f61')
    fig.tight_layout(); fig.savefig(path,bbox_inches='tight'); plt.close(fig)
