"""Acquire mixed-register charge, orientation, timing and first-failure records."""
import argparse
from functools import cache
import gzip
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_04.sphere_coincidence import measure as sphere
from model.candidate_laws.mamenas_visser.openwave.row_06.dark_shell.measure import geometry
from .headline import decode


HERE=Path(__file__).resolve().parent
N=2**20
NS=2**26
WORDS=(0,1,64,256,1024)
EDGES=sorted(law.LABELLING)
ARMS=("native","erased","idle")


def sample(rng,p,n):
    if abs(p.sum()-1)>5e-11 or p.min() < -1e-12:
        raise ValueError("incomplete detector")
    p=np.maximum(p,0)
    return rng.multinomial(n,p.ravel()/p.sum()).tolist()


@cache
def turn(edge,sign):
    return sum(law.seam_kraus(edge,math.sqrt(2) if sign else 0))


def mixed_contact(v,host,v0,edge,erased):
    raw=np.outer(np.r_[np.zeros(3),v],np.r_[host,np.zeros(3)])
    pair=np.zeros((2,4,2,2,2))
    spin=np.zeros((2,4,3))
    s3=np.eye(9).reshape(3,3,9).swapaxes(0,1).reshape(9,9)
    for sign,h in enumerate((1,-1)):
        u=turn(edge,sign)
        first=u@((raw+h*raw.T)/2)@u.T
        w=u[3:,3:]@v0
        w=w/np.linalg.norm(w)
        ref=np.outer(w,w.conj())
        angular=1j*law.hat(w.real)
        dial=((angular@angular+angular)/2,np.eye(3)-angular@angular,(angular@angular-angular)/2)
        for code in range(4):
            a,b=divmod(code,2)
            part=first[3*a:3*a+3,3*b:3*b+3]
            weight=np.vdot(part,part).real
            if weight<1e-24:
                continue
            if a==b:
                raise ValueError("native mixed contact changed source number")
            marked=(part@part.conj().T if a else part.T@part.conj())/weight
            if erased:
                marked=np.eye(3)/3
            spin[sign,code]=[weight*np.trace(marked@projector).real for projector in dial]
            joined=np.kron(marked,ref)
            for last,parity in enumerate((1,-1)):
                projection=(np.eye(9)+parity*s3)/2
                rot=turn(edge,last)[3:,3:]
                rr=np.kron(rot,rot)
                actual=rr@projection@joined@projection@rr.conj().T
                moved=rot@ref@rot.conj().T
                obs=(np.eye(3)-moved,moved)
                for i in range(2):
                    for j in range(2):
                        pair[sign,code,last,i,j]=weight*np.trace(actual@np.kron(obs[i],obs[j])).real
    return pair,spin


def address_distribution(start,bright,reverse_last):
    w=np.eye(12)[start]
    losses=[]
    snapshots={}
    for sweep in range(13):
        edges=list(reversed(EDGES)) if reverse_last and sweep==12 else EDGES
        for a,b in edges:
            old=w[a]+w[b]
            if bright:
                losses.append(old/2)
                w[a]=w[b]=old/4
            else:
                losses.append((w[a]-w[b])**2/2)
                w[a]=w[b]=old/2
        if sweep+1 in (1,4,12,13):
            snapshots[(sweep+1)*30]=w.copy()
    weight=w.sum() if bright else w@w
    return np.asarray(losses+[weight]),snapshots


def angle_distribution(w,bright,perm):
    size=len(w)
    matrix=np.eye(size)[perm].T.astype(complex)
    rho=np.diag(w) if bright else np.outer(w,w)
    mass=np.trace(rho).real
    probs=[]
    for q in range(5):
        p=sum(np.exp(2j*math.pi*q*k/5)*np.linalg.matrix_power(matrix,k) for k in range(5))/5
        probs.append(max(0.,float(np.trace(p@rho).real)))
    return np.asarray([1-mass,*probs])


def acquire():
    archive=json.loads(gzip.decompress((sphere.HERE/"formation.json.gz").read_bytes()))
    config=json.loads(gzip.decompress((sphere.HERE/"counts.json.gz").read_bytes()))
    perm=geometry()[2]
    seeds=(910471,910472)
    rngs=[np.random.default_rng(s) for s in seeds]
    sources={}
    for lev,group in archive["levels"].items():
        for cell in group["cells"]:
            bits=sphere.clock.rest.sphere.first_word(cell)
            if sum(bits)==1:
                ports=[bits.index(1)]
            elif lev=="13" and cell["cell"]==0:
                ports=[1,2,4,10]
            else:
                continue
            tape=sphere.clock.rest.sphere.steps(cell)
            for p in ports:
                q=min(z for e in EDGES if p in e for z in e if z!=p and bits[z]==0)
                edge=tuple(sorted((p,q)))
                donor=sphere.clock.rest.material(tape,p,1,math.sqrt(2))[0][:,0].real
                host=sphere.clock.rest.material(tape,q,0,math.sqrt(2))[0][:,0].real
                weak=sphere.clock.rest.material(tape,p,1,config["weak_contrast"])[0].real
                rows={}
                for k in WORDS:
                    v=np.linalg.matrix_power(weak,k)@donor
                    v/=np.linalg.norm(v)
                    for arm in ARMS:
                        pair,spin=mixed_contact(donor if arm=="idle" else v,host,donor,edge,arm=="erased")
                        rows[f"{arm}/{k}"]=[{"pair":sample(rng,pair,N),"spin":sample(rng,spin,N)} for rng in rngs]
                sources[f"{lev}/{cell['cell']}/{p}"]={"partner":q,"cell_word":sum(int(x)<<i for i,x in enumerate(bits)),
                                                     "readings":rows}
    shell={}
    for bright in (True,False):
        for p in range(12):
            for reverse in (False,True):
                failures,stopped=address_distribution(p,bright,reverse)
                field={"failures":[sample(rng,failures,NS) for rng in rngs]}
                if not reverse:
                    field["angles"]={str(k):[sample(rng,angle_distribution(stopped[k],bright,perm),NS) for rng in rngs]
                                     for k in (30,120,360)}
                shell[f"{int(bright)}/{p}/{int(reverse)}"]=field
    return {"seeds":seeds,"starts":N,"shell_starts":NS,"exposures":list(WORDS),
            "weak_contrast":config["weak_contrast"],"seams":EDGES,"fivefold_permutation":[int(i) for i in perm],
            "mixed_axis_order":"donor output, clear output (independent of numerical seam ordering)",
            "sources":sources,"shell":shell}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    writing=parser.parse_args().write
    data=acquire()
    raw=json.dumps(data,separators=(",",":")).encode()
    interpreted=decode(data)
    if writing:
        (HERE/"counts.json.gz").write_bytes(gzip.compress(raw,mtime=0))
        (HERE/"results.json").write_text(json.dumps(interpreted,indent=2)+"\n")
    elif (gzip.decompress((HERE/"counts.json.gz").read_bytes())!=raw or
          json.loads((HERE/"results.json").read_text())!=interpreted):
        raise ValueError("source replay changed")
    print(interpreted["summary"])


if __name__=="__main__":
    main()
