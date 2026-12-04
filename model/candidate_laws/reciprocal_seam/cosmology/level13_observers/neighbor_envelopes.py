"""Bound the complete local-reading census of each enrolled neighbour without a whole-sphere BFS."""

import argparse
from collections import deque
import gzip
import json
from pathlib import Path

import numpy as np

from .history.stream import ARCHIVE, EXPECTED, check_file, digest, require


def bounds(ingress, slot):
    """Return inclusive lower and upper counts for each local version and load."""
    bins = np.pad(ingress, ((0,2),(0,0),(0,0)))
    cumulative = bins.sum(axis=1).cumsum(axis=0)
    # All centre facts <= r-1 are reachable by r through the centre. A centre
    # fact first credited to this slot is at distance exactly one less from its
    # owner. A fact at r+1 can reach the neighbour by r only if this slot is
    # shortest, so the centre's recorded first slot is no later in its order.
    return (cumulative[:-2]+bins[1:-1,slot]+bins[2:,slot],
            cumulative[1:-1]+bins[2:,:slot+1].sum(axis=1))


def small_control(archive):
    root = archive/'level4'
    m = json.loads((root/'manifest.json').read_text())
    require(m['release']=='20261203-electric-seams-v1' and m['run']=='level4', 'Wrong Level 4 release')
    n = m['owners']
    g, rev, rows = [np.memmap(check_file(archive,f'level4/material/{name}',m['files'])[0],
                              mode='r',dtype=ty,shape=(n,k))
                    for name,ty,k in [('neighbors.u32','<u4',3),('reverse.u8','u1',3),('rows.u8','u1',48)]]
    edges = []
    for a in range(n):
        keep = []
        for s,b in enumerate(map(int,g[a])):
            t = int(rev[a,s])
            require(t < 3 and int(g[b,t])==a and int(rev[b,t])==s, 'Nonreciprocal Level 4 edge')
            if ((int(rows[a,7])>>s)&(int(rows[b,7])>>t)&1):
                keep.append((s,b))
        edges.append(keep)

    def bfs(seed):
        # Traversal order keeps earliest root slots ahead of later root slots.
        # This matches the journal's minimum slot among shortest suppliers.
        d, p, pending = {seed:0},{seed:3},deque([seed])
        while pending:
            a = pending.popleft()
            for s,b in edges[a]:
                if b not in d:
                    d[b],p[b] = d[a]+1,p[a] if a!=seed else s
                    pending.append(b)
        return d,p

    d,p = bfs(0)
    hist = np.zeros((max(d.values())+1,4,3),dtype=np.int64)
    for a,v in d.items():
        hist[v,p[a],rows[a,0]] += 1
    for slot,owner in edges[0]:
        dd,_ = bfs(owner)
        other = np.zeros((len(hist)+1,3),dtype=np.int64)
        for ar,ver in dd.items():
            other[ver,rows[ar,0]] += 1
        lo,hi = bounds(hist,slot)
        actual = other.cumsum(axis=0)[1:]
        require(np.all(lo<=actual) and np.all(actual<=hi), 'Neighbour bounds miss a whole Level 4 history')
    return {'run_manifest_sha256':digest(root/'manifest.json'),'known_origins':len(d),
            'exact_control_neighbours':[a for _,a in edges[0]],'center_positive_versions':len(hist)-1}


def read_history(path):
    ref = json.loads((path/'history.json').read_text())['runs']['level13']
    require(ref['manifest_sha256']==EXPECTED['level13'],'Level 13 source differs')
    hist = np.zeros((ref['last_productive']+1,4,3),dtype=np.int64)
    seen = set()
    with gzip.open(path/'history-counts.tsv.gz','rt') as f:
        next(f)
        for line in f:
            run,version,*vals = line.split('\t')
            if run != 'level13':
                continue
            version=int(version)
            require(version not in seen and 0<=version<len(hist),'Repeated or unregistered version')
            seen.add(version)
            hist[version]=np.array(vals,dtype=np.int64).reshape(4,3)
    require(len(seen)==len(hist) and int(hist.sum())==ref['first_readings'],'Incomplete Level 13 journal')
    return hist,ref


def compare(hist,ref):
    results = []
    for slot in range(3):
        if hist[1,slot].sum()==0:
            continue  # no enrolled peer in this slot
        lo,hi = bounds(hist,slot)
        width = (hi-lo).sum(axis=1)
        at = int(width.argmax())
        results.append({'centre_ingress_slot':slot, 'positive_local_versions_bounded':len(lo),
                        'widest_interval':[int(lo[at].sum()),int(hi[at].sum())],
                        'widest_interval_at_neighbour_version':at+1,
                        'widest_interval_as_fraction_of_full_census':round(float(width[at])/int(hist.sum()),9),
                        'shared_final_load_counts':lo[-1].tolist()})
    return {'run_manifest_sha256':ref['manifest_sha256'], 'neighbour_census_bounds':results,
            'scope':'Bounds for cumulative first reads by load, not exact individual neighbour receipt times or proper time.'}


if __name__=='__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('history',type=Path)
    cli.add_argument('--archive',type=Path,default=ARCHIVE)
    args=cli.parse_args()
    result={'level4_control':small_control(args.archive),'level13':compare(*read_history(args.history))}
    print(json.dumps(result,indent=2,sort_keys=True))
