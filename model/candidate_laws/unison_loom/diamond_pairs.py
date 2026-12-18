"""Two origin clocks, two crossed absences and a common later report."""
import json
from math import log

import networkx as nx
import numpy as np

from . import diamond_clock as dc, clock_fit as cf, return_clock
from .diamonds import order
from .diamond_sky import ANCHORS,GAP
from .remote_trips import HERE,KEYS


def conflicts(d,slack):
    # A's early report is incomparable to B's middle report and conversely.
    # They also have at least one common receiver after another gap.
    near = d<=GAP-slack
    outside = d>GAP+slack
    return outside & outside.T & (near@near.T)


def bound(d,g,theta,reverse):
    cap = log(3)*dc.UNIT
    lo,hi=dc.clip(d,cap,reverse)
    p = cf.plus(d,d['age']*theta)
    q = np.clip(p,lo,hi)
    observed = np.log(np.where(d['plus'],p/q,(1-p)/(1-q)))
    value = np.bincount(d['origin'],weights=observed,minlength=len(g))
    # Remove the largest score that any jointly admissible set of fast origins
    # can contribute. Round all positive rewards up. Negative ones need no removal.
    scale=1000000
    weights = np.ceil(scale*np.maximum(value,0.)).astype(int)
    graph=nx.Graph()
    for i in np.flatnonzero(weights):
        graph.add_node(int(i),weight=int(weights[i]))
    for i in graph:
        graph.add_edges_from((i,j) for j in graph if i<j and not g[i,j])
    clique,loss=nx.max_weight_clique(graph)
    if g[clique][:,clique].any():
        raise ValueError('two incompatible fast sites')
    return dict(n=len(d),informative=int(np.count_nonzero(q!=p)),raw=float(value.sum()),
                debit=loss/scale,lower=float(value.sum()-loss/scale-1.e-7),
                origins=value.tolist(),clique=sorted(clique))


def run():
    theta=json.loads((HERE/'modular_clock.json').read_bytes())['L1']['best']['phase']
    report={}
    for key in KEYS:
        data=return_clock.read(key,theta)[0]
        _,rules=order(key)
        results={}
        for start in (1,14,27):
            d=dc.intervals([data],start,GAP)[0]
            rows={}
            for tag in ['anchors','all','local','either','margin','contacts']:
                g=conflicts(rules['contacts' if tag=='contacts' else 'parents'],int(tag=='margin')*2)
                subset=d
                if tag=='anchors':
                    subset=d[np.isin(d['origin'],ANCHORS)]
                    if g[ANCHORS][:,ANCHORS].sum()!=12:
                        raise ValueError('missing comparison')
                elif tag=='local':
                    subset=d[d['stay']]
                row=bound(subset,g,theta,tag=='either')
                row['edges']=int(g.sum()//2)
                rows[tag]=row
            results[start]=rows
        report[key]=results
    return report


if __name__=='__main__':
    doc=run()
    (HERE/'diamond_pairs.json').write_text(json.dumps(doc,allow_nan=False)+'\n')
    for label in doc[KEYS[0]][1]:
        print(label,[sum(x[start][label]['n'] for x in doc.values()) for start in (1,14,27)],
              [round(sum(x[start][label]['lower'] for x in doc.values()),3) for start in (1,14,27)])
