"""Adapter for the user's original Genewein-derived PTree library.
External library is loaded explicitly; it is not redistributed.
"""
import importlib.util
from .probability_tree import MODELS, evaluate, Branch

def load_library(path):
    spec=importlib.util.spec_from_file_location('external_ptree',path)
    mod=importlib.util.module_from_spec(spec); spec.loader.exec_module(mod)
    return mod

def build(lib, tree, parameters):
    evaluate(tree,parameters)  # validate all probabilities
    pt=lib.PTree()
    keys=list(parameters)
    def children(node, seen):
        if isinstance(node,str):
            assignments=[('outcome',node)]+[(k,'not reached') for k in keys if k not in seen]
            return [pt.child(1.0,assignments)]
        if node.parameter in seen: raise ValueError('Repeated event on a path')
        p=float(parameters[node.parameter]); s=seen|{node.parameter}
        return [pt.child(p,[(node.parameter,'yes')],children(node.yes,s)),pt.child(1-p,[(node.parameter,'no')],children(node.no,s))]
    pt.root('start=yes',children(tree,set())); return pt

def distribution(pt, outcomes):
    return {o:pt.prob(pt.prop('outcome='+o)) for o in outcomes}

def query(lib,name,observe=None,intervene=None,counterfactual=False):
    tree,ref,_=MODELS[name]; pt=build(lib,tree,ref); outcomes=evaluate(tree,ref)
    factual=pt
    if observe:
        event=pt.prop(observe)
        if pt.prob(event)<=0: raise ValueError('Conditioning on a zero-probability event')
        factual=pt.see(event)
    if intervene:
        event=pt.prop(intervene)
        if counterfactual:
            if not observe: raise ValueError('Counterfactual requires factual observation')
            factual=pt.cf(factual,event)
        else:
            if observe: raise ValueError('Use counterfactual explicitly for observation plus intervention')
            factual=pt.do(event)
    return distribution(factual,outcomes)
