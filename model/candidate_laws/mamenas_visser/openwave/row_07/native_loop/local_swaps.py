"""Read the real triangle sign with six successive local cross-copy SWAP signs."""
import argparse
import gzip
from itertools import combinations, product
import json

import numpy as np

from . import measure as m


SEEDS = (771157, 771163)
BASIS = tuple(combinations(range(9),3))
INDEX = {word:i for i,word in enumerate(BASIS)}
COMPARISONS = tuple((3*row+k,3*(row+1)+k) for row in (0,1) for k in range(3))
SIX = tuple(product((1,-1),repeat=6))
ARMS = ("triangle","fold","half_plate","locations")


def lifted_transposition(a,b):
    def image(v):
        return b if v==a else a if v==b else v
    return np.array([INDEX[tuple(sorted(image(v) for v in word))] for word in BASIS])


def accepted_basis(sites,sector,modes,edges,signature):
    rays=[]
    for edge,sign in zip(edges,signature,strict=True):
        wave=m.trimer(sites,sector,modes,edge,sign)
        ray=np.array([wave[m.exchange.INDEX[tuple(int(j==k) for j in range(3))]] for k in range(3)])
        assert abs(np.vdot(ray,ray)-1)<1e-12
        rays.append(ray)
    return rays


def census(rays,perms):
    wave=np.zeros(len(BASIS),dtype=complex)
    for i,j,k in product(range(3),repeat=3):
        wave[INDEX[(i,3+j,6+k)]]=rays[0][i]*rays[1][j]*rays[2][k]
    levels=wave[None,:]
    for perm in perms:
        levels=np.stack(((levels+levels[:,perm])/2,(levels-levels[:,perm])/2),axis=1).reshape(-1,len(BASIS))
    result=np.sum(abs(levels)**2,axis=1)
    assert abs(sum(result)-1)<1e-12
    return result/sum(result)


def expected(sites,sector,modes):
    # Occupied material is a single triplet, including every recorded preparation branch.
    # Check the two allowed registered service settings in the native comparator frame.
    for setting in (0.,np.sqrt(2.)):
        pulse = m.exchange.local_pulse(sites,(0,1),modes,sector,setting)
        np.testing.assert_allclose(pulse,np.eye(27),atol=1e-12,rtol=0.)
    perms=[lifted_transposition(a,b) for a,b in COMPARISONS]
    tables={}
    for arm in ARMS:
        edges=(m.EDGES[0],m.EDGES[1],m.EDGES[0]) if arm=="fold" else m.EDGES
        rows=[]
        for signature in m.SIGNS:
            rays=accepted_basis(sites,sector,modes,edges,signature)
            if arm=="half_plate":
                rays[2][0]*=-1
            if arm=="locations":
                branches=[census([np.eye(3)[j] for j in loc],perms) for loc in product(*edges)]
            else:
                branches=[census(rays,perms)]
            rows.append(branches)
        tables[arm]=rows
    return tables


def run():
    sites,sector,modes,q=m.entrance()
    tables=expected(sites,sector,modes)
    labs={}
    for seed in SEEDS:
        rng=np.random.default_rng(seed)
        records={}
        for arm,rows in tables.items():
            source=m.enrollment(rng,m.LOOP_STARTS,q,3)
            signs=rng.multinomial(source[-1],[1/8]*8)
            ledger=[]
            for active,branches in zip(signs,rows,strict=True):
                loc=rng.multinomial(active,[1/len(branches)]*len(branches))
                ledger.append([rng.multinomial(n,p).tolist() for n,p in zip(loc,branches,strict=True)])
            records[arm]={"enrollment":source,"sign_then_location_then_six":ledger}
        labs[str(seed)]=records
    return labs


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    args=parser.add_mutually_exclusive_group()
    args.add_argument("--write",action="store_true")
    args.add_argument("--check",action="store_true")
    save=parser.parse_args().write
    raw=(json.dumps(run(),sort_keys=True,separators=(",",":"))+"\n").encode()
    path=m.HERE/"local_counts.json.gz"
    if save:
        path.write_bytes(gzip.compress(raw,mtime=0))
    elif gzip.decompress(path.read_bytes())!=raw:
        raise SystemExit("Local comparison count banks differ")
    print("Reproduced all native local three-site comparisons, including each of 64 terminal sign words.")


if __name__=="__main__":
    main()
