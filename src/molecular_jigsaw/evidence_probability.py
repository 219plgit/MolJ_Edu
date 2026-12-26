"""Bayesian calibration of molecular next-event probability trees.

CSV observations are counts of classified legal next events, conditional on a
specified partial complex, not raw structural confidence or snapshot abundance.
For calibrated classification error, use a known symmetric accuracy. A finite
Dirichlet-mixture likelihood permits exact summation (floating arithmetic).
Posterior intervals are Monte Carlo; Shapley enumerates every source coalition.
"""
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from itertools import product
from math import exp, factorial, fsum, isfinite, lgamma, log, prod
from pathlib import Path
import csv
import json
import random

from .assembly_probability import AssemblyTree

FIELDS = ("source", "technique", "condition", "state", "event", "count", "accuracy", "kind", "provenance")
MAX_SOURCES = 8
MAX_COMPONENTS = 100000
MAX_STATES = 256
MAX_DRAWS = 10000

@dataclass(frozen=True)
class Observation:
    source: str
    technique: str
    condition: str
    state: tuple
    event: str
    count: int
    accuracy: float
    kind: str
    provenance: str

def read_observations(path, condition):
    """Select one explicit condition. Require complete provenance and calibration."""
    with open(path, newline='', encoding='utf-8-sig') as file:
        reader = csv.DictReader(file)
        if not reader.fieldnames or not set(FIELDS) <= set(reader.fieldnames):
            raise ValueError("CSV requires columns: " + ", ".join(FIELDS))
        raw = list(reader)
    if not condition.strip():
        raise ValueError("Specify a nonempty experimental condition")
    rows = []
    for line, row in enumerate(raw, 2):
        if (row.get("condition") or "").strip() != condition:
            continue
        try:
            values = {k: (row.get(k) or "").strip() for k in FIELDS}
            if not all(values.values()):
                raise ValueError("all columns must be filled")
            count = int(values["count"])
            if not 0 <= count <= 1000000: raise ValueError("count must be in [0,1000000]")
            accuracy = float(values["accuracy"])
            if not isfinite(accuracy) or not 0 <= accuracy <= 1:
                raise ValueError("accuracy must lie in [0,1]")
            if values["kind"] not in ("simulated", "observed", "calibrated"):
                raise ValueError("kind must be simulated, observed or calibrated")
            if values["kind"] == "observed" and accuracy != 1:
                raise ValueError("use kind=calibrated when specifying imperfect classification")
            state = tuple(x.strip() for x in values["state"].split("+"))
            if not all(state) or len(set(state)) != len(state):
                raise ValueError("state names must be nonempty and unique")
            rows.append(Observation(values["source"], values["technique"],condition,state,values["event"],count,accuracy,
                                    values["kind"],values["provenance"]))
        except (ValueError,TypeError) as exc:
            raise ValueError(f"CSV line {line}: {exc}") from exc
    if not rows:
        raise ValueError("No observations for condition " + condition)
    if len({r.kind == "simulated" for r in rows}) > 1:
        raise ValueError("Do not combine simulated and real observations")
    return rows

def _logsumexp(a,b):
    if a == -float("inf"): return b
    if b == -float("inf"): return a
    m = max(a,b)
    return m + log(exp(a-m)+exp(b-m))

def _coefficients(groups, k, max_components):
    # For observed label i: P(label i | p)=b+c*p_i; expand its count factor.
    # c>=0 by the explicit restriction accuracy >= chance; perfect labels simply shift exponents.
    coeff = {0:0.0}
    for count, accuracy in groups:
        if not count: continue
        b = (1-accuracy)/(k-1)
        c = accuracy-b
        if b == 0: terms = {count:0.0}
        elif c <= 1e-14: terms = {0:count*log(b)}
        else:
            if count+1 > max_components:
                raise ValueError("Calibrated count expansion is too large; use a smaller teaching dataset")
            terms = {j:lgamma(count+1)-lgamma(j+1)-lgamma(count-j+1)+(count-j)*log(b)+j*log(c)
                     for j in range(count+1)}
        if len(coeff)*len(terms) > max_components:
            raise ValueError("Calibrated count expansion is too large")
        new={}
        for i,v in coeff.items():
            for j,w in terms.items():
                new[i+j]=_logsumexp(new.get(i+j,-float("inf")),v+w)
        coeff=new
    return coeff

class DirichletMixture:
    def __init__(self, alpha, labels, groups):
        k=len(labels)
        self.labels=labels
        if k==1:
            self.a=[(1.0,)]; self.w=[1.0]; self.mean=(1.0,); return
        coeff=[_coefficients(groups.get(label, []),k,MAX_COMPONENTS) for label in labels]
        if prod(len(v) for v in coeff)>MAX_COMPONENTS:
            raise ValueError("Calibration posterior exceeds 100,000 mixture components; reduce counts or use perfect-label data")
        pars=[]; logs=[]
        for terms in product(*(v.items() for v in coeff)):
            a=tuple(alpha+j for j,_ in terms)
            # Integrate each monomial against the common symmetric Dirichlet prior.
            logs.append(sum(w for _,w in terms)+sum(lgamma(x) for x in a)-lgamma(sum(a)))
            pars.append(a)
        m=max(logs); w=[exp(v-m) for v in logs]; z=fsum(w)
        self.a=pars; self.w=[x/z for x in w]
        from itertools import accumulate
        self.cumulative=list(accumulate(self.w)); self.cumulative[-1]=1.0
        self.mean=tuple(fsum(w*a[i]/sum(a) for w,a in zip(self.w,pars)) for i in range(k))
    def sample(self,rng):
        if len(self.labels)==1: return (1.0,)
        from bisect import bisect_left
        a=self.a[bisect_left(self.cumulative,rng.random())]
        x=[rng.gammavariate(v,1) for v in a]; z=sum(x)
        return tuple(v/z for v in x)

def _quantile(values,q):
    data=sorted(values)
    i=q*(len(data)-1); j=int(i); r=i-j
    return data[j]*(1-r)+data[min(j+1,len(data)-1)]*r

class EvidenceModel:
    def __init__(self, model, pair, rows, alpha=1.0, unmeasured="fixed"):
        if not isfinite(alpha) or not 0.05<=alpha<=100:
            raise ValueError("prior alpha must lie in [0.05,100]")
        if unmeasured not in ("fixed","prior"): raise ValueError("unknown unmeasured-state policy")
        if not rows: raise ValueError("At least one observation is required")
        self.base=AssemblyTree(model,pair)
        self.alpha=alpha; self.unmeasured=unmeasured
        self.rows=rows
        self.sources=sorted({r.source for r in rows})
        if len(self.sources)>MAX_SOURCES:
            raise ValueError(f"Exact evidence Shapley limited to {MAX_SOURCES} sources")
        if len(self.base.g["states"])>MAX_STATES:
            raise ValueError(f"Evidence integration is limited to {MAX_STATES} reachable states")
        if len({r.condition for r in rows})!=1: raise ValueError("Do not pool different conditions")
        if len({r.kind=="simulated" for r in rows})!=1: raise ValueError("Do not pool simulated and real data")
        self.condition=rows[0].condition
        eng=self.base.eng
        self.legal={s:tuple((t,n) for t,n,_ in self.base.moves(s)) for s in self.base.g["states"]}
        self.source_groups=defaultdict(list); self.state_names={s:tuple(eng.names(s)) for s in self.legal}
        metadata={}
        for r in rows:
            if r.source in metadata and metadata[r.source]!=(r.technique,r.kind,r.provenance):
                raise ValueError("Inconsistent metadata for source "+r.source)
            metadata[r.source]=(r.technique,r.kind,r.provenance)
            if set(r.state)-set(model.names): raise ValueError("Unknown piece in state "+str(r.state))
            state=sum(1<<i for i,n in enumerate(model.names) if n in r.state)
            if state not in self.legal or not self.legal[state]:
                raise ValueError("Unreachable or terminal observation state: "+str(r.state))
            self.source_groups[(r.source,state)].append(r)
        self.metadata=metadata
        for (src,s),counts in self.source_groups.items():
            labels=[n for _,n in self.legal[s]]
            if len(counts)!=len(labels) or {r.event for r in counts}!=set(labels):
                raise ValueError(f"{src}, {self.state_names[s]}: include exactly one row for every legal event, including zero counts")
            if sum(r.count for r in counts)<=0: raise ValueError("An observed state must have at least one classified event")
            a={r.accuracy for r in counts}
            if len(a)!=1 or min(a)<1/len(labels)-1e-12:
                raise ValueError("Use one accuracy per source/state, at least chance (1/number of labels)")
        self.measured={s for _,s in self.source_groups}

    @lru_cache(None)
    def posterior(self,s,coalition):
        legal=self.legal[s]; labels=tuple(n for _,n in legal)
        grouped=defaultdict(list)
        for src in coalition:
            for r in self.source_groups.get((src,s),[]):
                grouped[r.event].append((r.count,r.accuracy))
        return DirichletMixture(self.alpha,labels,grouped)

    def evaluate(self, probabilities):
        # Track the order question as well as partial-complex state. No change to admissibility.
        @lru_cache(None)
        def walk(s,order):
            if not self.legal[s]:
                return tuple(1.0 if self.base.terminal(s,order)==o else 0.0 for o in self.base.outcomes)
            out=[0.0]*len(self.base.outcomes)
            for (t,n),p in zip(self.legal[s],probabilities[s]):
                for i,v in enumerate(walk(t,self.base.advance(order,n))):
                    out[i]+=p*v
            return tuple(out)
        return dict(zip(self.base.outcomes,walk(self.base.root,None)))

    def means(self,coalition):
        return {s:self.posterior(s,coalition).mean for s in self.legal if self.legal[s]}

    def intervals(self,coalition,draws,seed):
        rng=random.Random(seed)
        active={s for src,s in self.source_groups if src in coalition}
        uncertain={s for s in self.legal if self.legal[s] and (self.unmeasured=="prior" or s in active)}
        means=self.means(coalition)
        values={o:[] for o in self.base.outcomes}; first={n:[] for _,n in self.legal[self.base.root]}
        for _ in range(draws):
            ps=dict(means)
            for s in sorted(uncertain):
                ps[s]=self.posterior(s,coalition).sample(rng)
            for o,v in self.evaluate(ps).items(): values[o].append(v)
            for (_,n),v in zip(self.legal[self.base.root],ps[self.base.root]): first[n].append(v)
        return ({o:[_quantile(v,.025),_quantile(v,.975)] for o,v in values.items()},
                {n:[_quantile(v,.025),_quantile(v,.975)] for n,v in first.items()})

    def report(self,draws=1500,seed=17):
        if not isinstance(draws,int) or not 200<=draws<=MAX_DRAWS:
            raise ValueError("draws must be between 200 and 10000")
        sources=self.sources; n=len(sources)
        coals=[tuple(s for i,s in enumerate(sources) if mask&(1<<i)) for mask in range(1<<n)]
        vals=[self.evaluate(self.means(c)) for c in coals]
        shapley={s:{o:fsum(factorial(bin(mask).count('1'))*factorial(n-1-bin(mask).count('1'))/factorial(n)*
                         (vals[mask|(1<<i)][o]-vals[mask][o]) for mask in range(1<<n) if not mask&(1<<i))
                     for o in self.base.outcomes} for i,s in enumerate(sources)}
        # Only selected source sets need credible intervals (not all subsets).
        def summary(coalition):
            p=self.means(coalition); v,first=self.intervals(coalition,draws,seed)
            return {"outcomes":self.evaluate(p),"credible_95":v,
                    "first_event":dict(zip([n for _,n in self.legal[self.base.root]],p[self.base.root])),
                    "first_event_credible_95":first,
                    "transitions":[{"state":self.state_names[s],"next_event":dict(zip([n for _,n in self.legal[s]],p[s]))}
                                   for s in sorted(p)]}
        alone={s:summary((s,)) for s in sources}
        pooled=summary(tuple(sources))
        # Descriptive conflict flag only, not a significance test.
        flags=[]
        for i,a in enumerate(sources):
            for b in sources[i+1:]:
                # Compare only sources with shared measured states; disjoint conditional measurements are complementary.
                if not any((a,s) in self.source_groups and (b,s) in self.source_groups for s in self.measured): continue
                for o in self.base.outcomes:
                    x=alone[a]["credible_95"][o]; y=alone[b]["credible_95"][o]
                    if x[1]<y[0] or y[1]<x[0]: flags.append({"source_a":a,"source_b":b,"outcome":o})
        branches=[]
        for s in sorted(self.measured):
            labels=[n for _,n in self.legal[s]]
            branches.append({"state":self.state_names[s],"posterior_mean":dict(zip(labels,self.posterior(s,tuple(sources)).mean)),
                "counts_by_source":{src:{r.event:r.count for r in self.source_groups[(src,s)]} for src in sources if (src,s) in self.source_groups},
                "accuracy_by_source":{src:self.source_groups[(src,s)][0].accuracy for src in sources if (src,s) in self.source_groups}})
        return {"model":self.base.model.name,"condition":self.condition,"pair":self.base.pair,
                "complete_orders":self.base.g["total"],"reachable_states":len(self.legal),
                "data_kind":"simulated" if self.rows[0].kind=="simulated" else "measurement-based",
                "sources":{s:dict(zip(("technique","kind","provenance"),self.metadata[s])) for s in sources},
                "prior_alpha":self.alpha,"unmeasured_policy":self.unmeasured,"draws":draws,"seed":seed,
                "reference":summary(()),"source_only":alone,"pooled":pooled,"branches":branches,
                "shapley":shapley,"nonoverlap_flags":flags,
                "assumptions":["Condition-matched independent classified next events; known symmetric classification accuracy.",
                    "Independent Dirichlet priors across states; no transition from a static structural measurement without calibration.",
                    "Source conflicts are descriptive; pooling assumes a shared underlying mechanism.",
                    "95% credible intervals are Monte Carlo conditional on declared calibration and model; no between-study heterogeneity model.",
                    "Shapley enumerates all source subsets and explains posterior predictive means, not causal effects."]}

def run(model,pair,file,condition,alpha=1.0,unmeasured="fixed",draws=1500,seed=17,library=None):
    evidence=EvidenceModel(model,pair,read_observations(file,condition),alpha,unmeasured)
    result=evidence.report(draws,seed)
    if library is not None:
        # Unfold the state-dependent posterior mean into the existing PTree adapter.
        # This checks arithmetic, not the measurement model or causal validity.
        from copy import copy
        t=copy(evidence.base); means=evidence.means(tuple(evidence.sources))
        t.moves=lambda s: [(dst,name,p) for (dst,name),p in zip(evidence.legal[s],means.get(s,()))]
        result["library_comparison"]=t.compare_library(library)
    return result

def write_report(result,out):
    """Make a portable, screen-reader-friendly report and readable comparison figure."""
    import html
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    out=Path(out); out.mkdir(parents=True,exist_ok=True)
    (out/"evidence_report.json").write_text(json.dumps(result,indent=2,ensure_ascii=False),encoding="utf-8")
    keys=["Prior (no evidence)",*result["source_only"],"Integrated"]
    summaries=[result["reference"],*result["source_only"].values(),result["pooled"]]
    outcomes=list(result["pooled"]["outcomes"])
    e=html.escape
    title=f"{result['model']}: evidence integration"
    lines=[f'<!DOCTYPE html><html lang="en"><meta charset="utf-8"><title>{e(title)}</title><style>body{{font:18px system-ui;max-width:1000px;margin:2rem auto;padding:1rem}}table{{border-collapse:collapse}}th,td{{border:1px solid #999;padding:.5rem;text-align:left}}caption{{font-weight:bold}}</style><h1>{e(title)}</h1>',
           f"<p>Condition: {e(result['condition'])}; data: {e(result['data_kind'])}. Prior alpha {result['prior_alpha']}; unmeasured states: {e(result['unmeasured_policy'])}.</p>",
           "<h2>Outcome probability (95% credible interval)</h2><table><thead><tr><th>Evidence</th>"+''.join(f"<th>{e(o)}</th>" for o in outcomes)+"</tr></thead><tbody>"]
    for key,s in zip(keys,summaries):
        lines.append("<tr><th>"+e(key)+"</th>"+''.join(f"<td>{100*s['outcomes'][o]:.1f}% ({100*s['credible_95'][o][0]:.1f}–{100*s['credible_95'][o][1]:.1f}%)</td>" for o in outcomes)+"</tr>")
    lines.append("</tbody></table><h2>Source Shapley values (percentage points)</h2><ul>")
    for s,vs in result["shapley"].items(): lines.append("<li>"+e(s)+": "+e("; ".join(f"{o}: {100*v:+.2f}" for o,v in vs.items()))+"</li>")
    lines.append("</ul><h2>Sources and calibration</h2><ul>")
    for s,v in result["sources"].items(): lines.append("<li>"+e(s)+": "+e("; ".join(v.values()))+"</li>")
    lines.append("</ul><h2>Measured states</h2><ul>")
    for b in result["branches"]: lines.append("<li>"+e(" + ".join(b["state"]))+": "+e(str(b["counts_by_source"]))+"; accuracy "+e(str(b["accuracy_by_source"]))+"</li>")
    lines.append("</ul><h2>Interpretation</h2><ul>"+''.join("<li>"+e(x)+"</li>" for x in result["assumptions"])+"</ul>")
    if result["nonoverlap_flags"]: lines.append("<p><strong>Review source disagreement:</strong> "+e(str(result["nonoverlap_flags"]))+"</p>")
    (out/"evidence_report.html").write_text("\n".join(lines)+"</html>",encoding="utf-8")
    # Two panels: uncertainty and outcome attribution, with every outcome in JSON/HTML.
    target=outcomes[0]
    fig,ax=plt.subplots(1,2,figsize=(11,max(3.2,0.5*len(keys)+1.4)),gridspec_kw={"width_ratios":[1.45,1]})
    for i,(key,s) in enumerate(zip(keys,summaries)):
        p=s["outcomes"][target]*100; lo,hi=[100*v for v in s["credible_95"][target]]
        ax[0].plot([lo,hi],[i,i],color="#567989",lw=2); ax[0].scatter(p,i,c="#167d80" if key=="Integrated" else "#253b4c",s=45,zorder=3)
    ax[0].set_yticks(range(len(keys)),keys); ax[0].invert_yaxis(); ax[0].set_xlim(0,100); ax[0].set_xlabel("Probability (%)"); ax[0].grid(axis="x",alpha=.22)
    ax[0].set_title("Posterior mean and 95% credible interval",fontsize=11)
    vals=[100*result["shapley"][s][target] for s in result["shapley"]]
    ax[1].barh(range(len(vals)),vals,color=["#167d80" if v>=0 else "#bd7850" for v in vals]); ax[1].set_yticks(range(len(vals)),list(result["shapley"])); ax[1].invert_yaxis(); ax[1].axvline(0,color="#354654",lw=.8)
    ax[1].set_xlabel("Change (percentage points)"); ax[1].set_title("Contribution of each evidence source",fontsize=11)
    fig.suptitle(f"{target}\n{result['condition']} — {result['data_kind']} data",fontsize=12,weight="bold")
    fig.tight_layout(); fig.savefig(out/"evidence_comparison.pdf",bbox_inches="tight"); plt.close(fig)
