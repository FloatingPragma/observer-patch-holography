"""Fit no charges. Compute the space of conserved responses on all sharp columns."""
from argparse import ArgumentParser
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]


def reduce_rows(rows):
    """Reduced row form with right-hand side as the final entry."""
    a = [list(map(F, row)) for row in rows]
    p = 0
    for j in range(6):
        match = next((i for i in range(p,len(a)) if a[i][j]),None)
        if match is None:
            continue
        a[p],a[match] = a[match],a[p]
        a[p] = [x/a[p][j] for x in a[p]]
        for i,row in enumerate(a):
            if i!=p and row[j]:
                a[i] = [x-row[j]*y for x,y in zip(row,a[p])]
        p += 1
    if any(any(row) for row in a[p:]):
        raise ValueError("inconsistent calibrations")
    return a[:p]


def masks(q):
    """All potentially interfering words, before choosing any analysis effects."""
    held = [(q[k]-q[i],) for block in ((1,2,3),(4,5))
            for i,k in product(block,repeat=2)]
    weak = list(product((4,5),repeat=2))
    same = [(q[k]-q[6],) for i,k in weak]
    other = [(q[i]-q[6],q[k]-q[i]) for i,k in weak]
    return [[int(x==y) for x,y in product(words,repeat=2)] for words in (held,same,other)]


def constraints(columns):
    rows=[]
    for op,a,b,c,d,amp in columns:
        if not amp:
            raise ValueError("zero term")
        rows.append([int(a==i)+int(b==i)-int(c==i)-int(d==i) for i in range(1,7)]+[0])
    return rows


def check(ldc):
    run = sha256((LAW/"runs/manifest.json").read_bytes()).hexdigest()
    receipt = json.loads((HERE/"readings.json").read_bytes())
    raw = json.loads(subprocess.check_output(["node",HERE/"walk.mjs",ldc,"--material"]))
    if run != receipt["manifest_sha256"] or raw["wasm"] != receipt["collider"]["wasm"]:
        raise ValueError("release")
    cols = raw["columns"]
    if len({tuple(c[:3]) for c in cols})!=147 or len(cols)!=153:
        raise ValueError("incomplete material check")
    rows = constraints(cols)
    stages = {"material":len(reduce_rows(rows))}
    rows.extend([[1,-1,0,0,0,0,0],[0,1,-1,0,0,0,0],[1,1,1,1,1,0,0]])
    stages["plus_equal_colour_and_trace"]=len(reduce_rows(rows))
    rows.append([0,0,0,0,0,1,-12])
    reduced = reduce_rows(rows)
    stages["plus_scale"]=len(reduced)
    if list(stages.values()) != [1,4,5]:
        raise ValueError("constraint rank")
    baseline = masks([0,4,4,4,0,-12,-12])
    alternatives = {}
    for name,u in (("fourfold",0),("integer_quarters",-3),("equal_halves",-6)):
        q = [0,4,4,4,u,-12-u,-12]
        if any(sum(x*y for x,y in zip(row,q[1:]))!=row[-1] for row in rows):
            raise ValueError("lost conservation or normalisation")
        differences = [sum(a!=b for a,b in zip(x,y)) for x,y in zip(masks(q),baseline)]
        if (name=="equal_halves") != all(differences):
            raise ValueError("lost sensitivity")
        # The sharp witness uses one paired setting and doubled marginals.
        a,b=q[6],q[4]-q[5]
        w = 1 + F(int(a==0)+int(b==0),2) - int(a==b) - int(a==-b)
        if name!="equal_halves":
            recorded = receipt["widths"]["1"]["controls"][name]["weak"]["witness"]
            if F(recorded)!=w:
                raise ValueError("order comparison")
        alternatives[name] = dict(q=q, unequal_entries=differences, witness=str(w))
    return dict(manifest_sha256=run,wasm=raw["wasm"],material_sha256=sha256(
        json.dumps(cols,separators=(',',':')).encode()).hexdigest(),terms=len(cols),
        rank=stages,reduced=[[str(x) for x in r] for r in reduced],
        entries=list(map(len,baseline)),alternatives=alternatives)


if __name__=="__main__":
    p=ArgumentParser()
    p.add_argument("--ldc",type=Path,default=LAW.parents[3]/"large-defect-collider")
    p.add_argument("--write",action="store_true")
    args=p.parse_args()
    report=check(args.ldc)
    path=HERE/"selection.json"
    text=json.dumps(report,indent=2)+"\n"
    if args.write:
        path.write_text(text)
    elif path.read_text()!=text:
        raise ValueError("changed selection test")
    print(report["rank"],report["alternatives"])
