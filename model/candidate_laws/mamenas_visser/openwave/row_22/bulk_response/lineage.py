"""Direct backward sampling from calendar appointments, independent of the stationary solver."""
import numpy as np
from .medium import EDGES, PAIRS, INDEX, SEEDS, choose_sources, swap

STARTS=2**22


def event_table(pins):
    rows=[]
    for p in PAIRS:
        # Calendar weights are one per actual interchange and two per source
        # refill in units of 1/62. Self appointments can be skipped at a stop.
        steps=[INDEX[swap(p,e)] for e in EDGES if swap(p,e)!=p]
        if set(pins)&set(p):
            steps += [-2 if p==pins else -1]*2
        rows.append(steps)
    width=max(map(len,rows))
    table=np.zeros((len(rows),width),dtype=int)
    for i,row in enumerate(rows):
        table[i,:len(row)]=row
    return table,np.array(list(map(len,rows)))


def observe(edge,table,size,rng):
    totals=np.zeros(len(PAIRS),dtype=np.int64)
    totals[INDEX[edge]]=STARTS
    weights=[np.full(n,1/n) for n in size]
    sisters=0
    # Independent lineages sharing a present address pair use one multinomial
    # bank of independent next appointments. Only their counts are retained.
    while np.any(totals):
        next_counts=np.zeros(len(PAIRS),dtype=np.int64)
        for state in np.flatnonzero(totals):
            destinations=table[state,:size[state]]
            groups=rng.multinomial(totals[state],weights[state])
            active=destinations>=0
            np.add.at(next_counts,destinations[active],groups[active])
            sisters+=int(np.sum(groups[destinations==-2]))
        totals=next_counts
    return sisters


def run():
    tapes={}
    for seed in SEEDS:
        rng=np.random.default_rng(seed+80)
        tape={}
        for radius,pins in enumerate(choose_sources(),1):
            table,size=event_table(pins)
            edge=next(e for e in EDGES if not (set(pins)&set(e)))
            banks={}
            for src,yes in [('trace',{'negative':0.,'trace_fidelity':1.}),('cyclic',{'negative':.5,'trace_fidelity':0.})]:
                banks[src]={}
                for meter,success in yes.items():
                    sisters=observe(edge,table,size,rng)
                    fresh=1/3 if meter=='negative' else 1/9
                    n=int(rng.binomial(sisters,success)+rng.binomial(STARTS-sisters,fresh))
                    banks[src][meter]=[n,STARTS-n]
            tape[str(radius)]={'address':pins,'edge':edge,'banks':banks}
        tapes[str(seed+80)]=tape
    return {'shots':STARTS,'simulated_stations':tapes}
