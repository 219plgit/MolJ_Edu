"""Probability trees induced by the exact irreversible, nucleated assembly engine.

Weights are illustrative relative next-event propensities, not rates, affinities
or structure-confidence values. Complete-path sampling is a separate measure.
"""
from fractions import Fraction as F
from functools import lru_cache
from math import factorial
from .engine.analyse import _Engine

MODES = ("next", "complete")
MAX_NODES = 20000
MAX_PIECES = 18
NOT_REACHED = "not reached"
INCOMPLETE = "Incomplete"

class AssemblyTree:
    def __init__(self, model, pair, mode="next", weights=None):
        if mode not in MODES: raise ValueError("Unknown sampling policy")
        if not model.nucleus or model.nucleus not in model.names:
            raise ValueError("A declared nucleus is required")
        if len(model.names) > MAX_PIECES:
            raise ValueError(f"Assembly probability limited to {MAX_PIECES} pieces")
        if len(pair) != 2 or pair[0] == pair[1] or not set(pair) <= set(model.names)-{model.nucleus}:
            raise ValueError("Choose two distinct non-nucleus pieces")
        if mode == "complete" and weights:
            raise ValueError("Weights apply only to next-event sampling")
        self.model, self.pair, self.mode = model, tuple(pair), mode
        self.eng = _Engine(model.engine_model(scores=False))
        self.g = self.eng.nucleated(model.nucleus)
        self.root = self.g["s0"]
        self.outcomes = (f"{pair[0]} before {pair[1]}", f"{pair[1]} before {pair[0]}", INCOMPLETE)
        self.weights = {n:F(1) for n in model.names if n != model.nucleus}
        for n,v in (weights or {}).items():
            if n not in self.weights: raise ValueError(f"Unknown non-nucleus piece: {n}")
            try: w = F(str(v))
            except (ValueError, ZeroDivisionError): raise ValueError(f"Invalid weight: {v}")
            if w < 0: raise ValueError("Weights must be non-negative")
            self.weights[n]=w
        if mode == "complete" and not self.g["total"]:
            raise ValueError("No complete paths: uniform complete-path sampling undefined")

    def moves(self, s):
        moves = []
        for t in self.g["nxt"][s]:
            name = self.eng.names(t ^ s)[0]
            w = F(self.g["down"][t]) if self.mode == "complete" else self.weights[name]
            if w: moves.append((t,name,w))
        total = sum(w for _,_,w in moves)
        return [(t,name,w/total) for t,name,w in moves]

    def advance(self, order, name):
        return order if order is not None else (self.outcomes[self.pair.index(name)] if name in self.pair else None)

    def terminal(self,s,order):
        return order if s == self.eng.full else INCOMPLETE

    def distribution(self, first=None):
        """DP over partial complex and which queried partner arrived first."""
        @lru_cache(None)
        def walk(s,order):
            moves = self.moves(s)
            if not moves:
                return {self.terminal(s,order): F(1)}
            result = {}
            for t,n,p in moves:
                for o,v in walk(t,self.advance(order,n)).items():
                    result[o] = result.get(o,F(0))+p*v
            return result
        if first is None: d=walk(self.root,None)
        else:
            hits=[t for t,n,p in self.moves(self.root) if n==first and p]
            if not hits: raise ValueError("Observation has zero probability at the first event")
            d=walk(hits[0],self.advance(None,first))
        return {o:d.get(o,F(0)) for o in self.outcomes}

    def paths(self, max_nodes=MAX_NODES):
        """Explicit tree expansion with a hard cap; no partial answer returned."""
        nodes=0
        def walk(s,order,path,p):
            nonlocal nodes
            nodes+=1
            if nodes > max_nodes: raise ValueError(f"Explicit tree exceeds {max_nodes} nodes; use exact distribution only")
            moves=self.moves(s)
            if not moves:
                yield (path,p,self.terminal(s,order))
            for t,n,w in moves:
                yield from walk(t,self.advance(order,n),path+(n,),p*w)
        return list(walk(self.root,None,(),F(1)))

    def report(self):
        return dict(model=self.model.name,nucleus=self.model.nucleus,pair=self.pair,policy=self.mode,
                    provenance="Illustrative transition weights; not measured kinetics",
                    complete_orders=self.g["total"],reachable_states=len(self.g["states"]),
                    first_event={n:p for _,n,p in self.moves(self.root)},weights=self.weights,
                    outcomes=self.distribution())

    def genewein(self,lib,max_nodes=MAX_NODES):
        """Expand only positive-probability paths into the supplied PTree API."""
        # Require a manageable explicit tree before allocation.
        self.paths(max_nodes)
        pt=lib.PTree()
        horizon=len(self.model.names)-1
        def children(s,order,depth):
            moves=self.moves(s)
            if not moves:
                assignments=[("outcome",self.terminal(s,order))]
                assignments += [(f"step{i}",NOT_REACHED) for i in range(depth+1,horizon+1)]
                return [pt.child(1.0,assignments)]
            return [pt.child(float(p),[(f"step{depth+1}",n)],children(t,self.advance(order,n),depth+1)) for t,n,p in moves]
        pt.root([("start",self.model.nucleus)],children(self.root,None,0))
        return pt

    def compare_library(self,lib,observe=None,intervene=None,counterfactual=False):
        """Reference probability-tree operations, not inferred biology.

        Only the first binding event may be intervened on: forcing it does not
        assert arbitrary downstream events that would violate dependencies.
        """
        from .causal import distribution
        pt=self.genewein(lib)
        baseline=distribution(pt,self.outcomes)
        exact=self.distribution()
        if any(abs(baseline[o]-float(exact[o]))>1e-10 for o in exact):
            raise ValueError("Reference-library distribution mismatch")
        if counterfactual and (not observe or not intervene):
            raise ValueError("Counterfactual needs observation and intervention")
        factual=pt
        if observe:
            evt=pt.prop(observe)
            if pt.prob(evt)<=0: raise ValueError("Observation has zero probability")
            factual=pt.see(evt)
        if intervene:
            if not intervene.startswith("step1="):
                raise ValueError("Assembly interventions must select a legal first binding event (step1=NAME)")
            evt=pt.prop(intervene)
            if pt.prob(evt)<=0: raise ValueError("First-event intervention is not supported by this tree")
            if observe and not counterfactual: raise ValueError("Use counterfactual explicitly for observation plus intervention")
            factual=pt.cf(factual,evt) if counterfactual else pt.do(evt)
        result=distribution(factual,self.outcomes)
        if abs(sum(result.values())-1)>1e-9: raise ValueError("Reference query does not normalise")
        return {"baseline":baseline,"query":result,"reference_matches_exact":True}

def attribution(model,pair,changes):
    """Exact Shapley values over finite sets of next-event weight changes."""
    keys=list(changes)
    n=len(keys)
    if n>12: raise ValueError("Exact assembly attribution limited to 12 changes")
    values=[AssemblyTree(model,pair,"next",{k:changes[k] for i,k in enumerate(keys) if mask & (1<<i)}).distribution()
            for mask in range(1<<n)]
    out={k:{o:sum((F(factorial(bin(mask).count('1'))*factorial(n-1-bin(mask).count('1')),factorial(n))*
                      (values[mask|(1<<i)][o]-values[mask][o]) for mask in range(1<<n) if not mask&(1<<i)),F(0))
            for o in values[0]} for i,k in enumerate(keys)}
    return {"reference":values[0],"alternative":values[-1],"shapley":out,"changes":changes}
