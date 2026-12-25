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
    (teacher/'printing.txt').write_text('STL units mm. Print flat, 30 x 24 mm tiles, raised uncontracted Braille letter identifiers. Duplicate as needed. Use the text key for meanings. Check dot dimensions, adhesion and tactile legibility with an accessibility specialist before classroom use. These are event tokens, not a connected tactile tree.\n')
