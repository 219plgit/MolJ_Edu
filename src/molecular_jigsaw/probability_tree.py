"""Finite educational probability trees; exact rational arithmetic.
Parameters are hypothetical unless independently calibrated. Not a causal inference engine.
"""
from fractions import Fraction as F
from math import factorial
from dataclasses import dataclass

@dataclass(frozen=True)
class Branch:
    parameter: str
    yes: object
    no: object

def evaluate(tree, parameters):
    """Return terminal outcome probabilities, including zero-probability leaves."""
    out = {}
    def visit(node, mass):
        if isinstance(node, str):
            out[node] = out.get(node, F(0)) + mass
            return
        p = F(str(parameters[node.parameter]))
        if not 0 <= p <= 1:
            raise ValueError('Probability outside [0,1]: '+node.parameter)
        visit(node.yes, mass*p)
        visit(node.no, mass*(1-p))
    visit(tree,F(1))
    return out

def shapley(tree, reference, alternative):
    """Exact reference-to-alternative parameter attribution, not TreeSHAP."""
    if reference.keys() != alternative.keys():
        raise ValueError('Parameter sets must match')
    keys=list(reference); n=len(keys)
    if n>16: raise ValueError('Exact attribution limited to 16 parameters')
    values=[evaluate(tree,{k:alternative[k] if mask & (1<<i) else reference[k] for i,k in enumerate(keys)}) for mask in range(1<<n)]
    return {k:{o:sum((F(factorial(bin(mask).count('1'))*factorial(n-1-bin(mask).count('1')),factorial(n))*(values[mask|(1<<i)][o]-values[mask][o]) for mask in range(1<<n) if not mask&(1<<i)),F(0)) for o in values[0]} for i,k in enumerate(keys)}

clearance=Branch('degradation','Degraded','Aggregated')
MODELS={
 'quality_control': (Branch('misfolding',Branch('recognition',Branch('refolding','Refolded',clearance),clearance),'Native'),dict(misfolding=.3,recognition=.8,refolding=.75,degradation=.8),dict(misfolding=.6,recognition=.4,refolding=.75,degradation=.2)),
 'grb2': (Branch('phosphorylation',Branch('binding','Recruited','Not recruited'),'Not recruited'),dict(phosphorylation=.6,binding=.8),dict(phosphorylation=0,binding=.8)),
}

def report(name, overrides=None):
    tree,ref,alt=MODELS[name]; alt=dict(alt)
    if overrides:
        if not overrides.keys() <= ref.keys(): raise ValueError('Unknown parameter')
        alt.update(overrides)
    return dict(model=name,provenance='Hypothetical teaching parameters',reference_parameters=ref,alternative_parameters=alt,reference=evaluate(tree,ref),alternative=evaluate(tree,alt),shapley=shapley(tree,ref,alt))
