"""Level 202 spatial cuts on a proposed charge-conserving link receipt."""

import argparse
from collections import Counter, deque
from itertools import product
import json
from pathlib import Path

import numpy as np

from model.experiments.joined_seam.replay import (
    DOUBLE, VACANT, WEAK_DOWN, WEAK_UP, KAPPA, LOADS, charged_write,
)
from ..fragmentation.measure import LAW, hash_file
from ..regional_moments import calibrated_turns

HERE = Path(__file__).resolve().parent
OUT = HERE / "results.json"
ROUTE = (1597173462,1597173417,1597173419,1597173416,1597173428,1597173396,1597173399)
DONOR = 1597173463
INSIDE, OUTSIDE = ROUTE[3], ROUTE[-1]
SHAPES = (frozenset((1597173416,1597173419,1597173428,1597173460)),
          frozenset((1597173416,1597173418,1597173419,1597173428,1597173460)))
M = 31
SEED = 2026120316
TRIALS = 16384


def edge(a,b):
    assert a!=b
    return min(a,b),max(a,b)


def directed(a,b):
    return 1 if a<b else -1


def fieldput(f,a,b,q):
    e = edge(a,b)
    f[e] += directed(a,b)*q
    if f[e]==0:
        del f[e]


def archive(material):
    suffix = "runs/level202-r3000/level202-central.json"
    manifest = next(p for p in (LAW/suffix,LAW/"v3"/suffix) if p.is_file())
    z = json.loads(manifest.read_text())
    n = z["buffered_owners"]
    names = ("keys.u64","rows.u8","neighbors.u32","reverse.u8","core-mask.u8")
    pins = {k:z["inputs_sha256"][k] for k in names}
    assert all(hash_file(material/k)==pins[k] for k in pins)
    keys,rows,graph,back,core = [
        np.memmap(material/name,mode="r",dtype=d,shape=s)
        for name,d,s in zip(names,("<u8","u1","<u4","u1","u1"),
                            ((n,),(n,48),(n,3),(n,3),(n,)),strict=True)]
    result = {}
    start = int(keys.searchsorted(np.uint64(ROUTE[0])))
    assert keys[start]==ROUTE[0]
    # Ten steps give the complete closed faces used by both rims and controls.
    visited, q = {start}, deque([(start,0)])
    while q:
        i,dep = q.popleft()
        assert core[i]==rows[i,47]==1
        home = int(keys[i])
        links = []
        for slot,j in enumerate(graph[i]):
            t = int(back[i,slot])
            assert graph[j,t]==i and back[j,t]==slot
            r,s = int(rows[i,4+slot]),int(rows[j,4+t])
            rank = int(rows[i,8+2*slot])+256*int(rows[i,9+2*slot])
            assert rank==int(rows[j,8+2*t])+256*int(rows[j,9+2*t])
            en = bool((int(rows[i,7])>>slot)&(int(rows[j,7])>>t)&1)
            assert (rank>0)==en and r>>4==s>>4
            if en:
                assert (r&3,r>>2&3)==(s>>2&3,s&3)
            links.append([int(keys[j]),t,r,s,rank,en])
            if dep<10 and int(j) not in visited:
                visited.add(int(j)); q.append((int(j),dep+1))
        result[str(home)] = [int(rows[i,0]),int(rows[i,1]),int(rows[i,22]),links]
    return {"run_digest":hash_file(manifest),"table_digests":pins,"native_rows":result}


def chart(raw):
    g = {int(k): v[-1] for k,v in raw["native_rows"].items()}
    neigh = {a:tuple(e[0] for e in links) for a,links in g.items()}
    source = ROUTE[0]
    birth = next(e for e in g[DONOR] if e[0]==source)
    assert birth[2:]==[18,24,10,True]  # native double-to-vacancy orientation
    assert [raw["native_rows"][str(p)][2] for p in (source,DONOR)]==[7,3]
    for a,b in zip(ROUTE,ROUTE[1:]):
        assert any(e[0]==b and e[-1] for e in g[a])
    def face(a,i):
        here = a,i
        cycle = []
        for t in range(6):
            cycle.append(here)
            b,j,*_ = g[here[0]][here[1]]
            here = b,(j+1)%3
            if here==(a,i):
                assert len(cycle) in (5,6)
                return tuple(cycle)
        raise AssertionError("Open triangle-corner walk")
    def ordered_cut(region):
        steps = {}
        for a in sorted(region):
            for i,(b,j,*_) in enumerate(g[a]):
                if b not in region:
                    s,t = min(face(a,i)),min(face(b,j))
                    assert s not in steps and s!=t
                    steps[s] = (t,a,b)
        start = min(steps)
        t = start
        order = []
        while t in steps:
            successor,a,b = steps.pop(t)
            order.append([a,b,t,successor])
            t = successor
        assert t==start and not steps
        assert all(INSIDE not in (a,b) and OUTSIDE not in (a,b) for a,b,*_ in order)
        return order
    cuts = [ordered_cut(r) for r in SHAPES]
    assert len(cuts[0])!=len(cuts[1])
    assert [len(set(r)&set(ROUTE)) for r in SHAPES]==[3,3]
    assert all(INSIDE in r and OUTSIDE not in r and DONOR not in r for r in SHAPES)
    # Prepare three coloured reference singles in the excluded side. All
    # reference currents are laid out before the source branch is selected.
    blocked = set(ROUTE)|set.union(*(set(r) for r in SHAPES))
    forbidden = blocked|{p for r in cuts for a,b,*_ in r for p in (a,b)}
    comp = []
    q = deque([(DONOR,)])
    visited = {DONOR}
    while len(comp)<3:
        p = q.popleft()
        if p[-1]!=DONOR and p[-1] not in forbidden:
            comp.append(p)
        for z in sorted(neigh[p[-1]]):
            if z not in visited and z not in blocked:
                q.append((*p,z)); visited.add(z)
    # Geometry-only face crossing a rim. Its oriented circulation writes
    # nonzero entries to at least two cut seams and zero to the cut sum.
    a,b = cuts[0][0][:2]
    j = neigh[a].index(b)
    cycle = face(a,j)
    vertices = [a for a,_ in cycle]
    return cuts,comp,list(zip(vertices,vertices[1:]+vertices[:1]))


def transfer(a,b,old,new,q):
    # Transitions choose their phase character by conjugation with the
    # independently calibrated 3Q generator before/after the contact.
    s = q[new[1]]-q[old[1]]
    assert q[new[0]]-q[old[0]]==-s
    return s


def validate_dressing(q):
    # Source dressing independently reconstructed by direct DFT of the
    # transition phases. Vacuum, colour and weak sectors all participate.
    theta = np.arange(M)*2*np.pi/M
    shifts = np.arange(M)
    dft = np.exp(-1j*np.outer(shifts,theta))/M
    ops = 0
    for a,b in product(range(len(q)),repeat=2):
        stock_terms = [(x,y) for _,_,x,y in charged_write(a,b)] + [(b,a)]
        for x,y in stock_terms:
            q_before, q_after = q[b],q[y]
            expected = transfer(0,1,(a,b),(x,y),q)%M
            turned = np.exp(1j*theta*q_after)*np.exp(-1j*theta*q_before)
            kernel = dft@turned
            np.testing.assert_allclose(kernel,np.eye(M)[expected],atol=2e-14,rtol=0)
            ops+=1
    assert all(KAPPA*(a-b)**2 % 2 == 0 for a,b in product(set(LOADS),repeat=2))
    return ops


def readedge(m):
    # Perfect digital pointer, defined only on the verified no-wrap domain.
    assert abs(m)<M//2
    proj = np.abs(np.exp(2j*np.pi*np.outer(np.arange(-15,16)-m,np.arange(M))/M).mean(axis=1))**2
    assert np.isclose(proj.max(),1,atol=2e-14)
    return int(np.argmax(proj)-15)


def detector(f,cuts):
    result = []
    for cut in cuts:
        rows = []
        for a,b,*_ in cut:
            m = f[edge(a,b)]
            l,r = readedge(directed(a,b)*m), readedge(directed(b,a)*m)
            assert l==-r
            rows.append([a,b,l,r])
        result.append({"compared_reciprocal_readings_in_thirds":rows,
                       "enclosed_thirds":sum(x[2] for x in rows)})
    return result


def run(raw):
    cuts,comp,cycle = chart(raw)
    _,_,charge = calibrated_turns()
    terms = validate_dressing(charge)
    init = Counter()
    for route in comp:
        for a,b in zip(route,route[1:]):
            fieldput(init,a,b,-1)
    def fluxdiv(f):
        out = Counter()
        for (a,b),m in f.items():
            out[a]+=m;out[b]-=m
        return {p:q for p,q in out.items() if q}
    assert fluxdiv(init)=={DONOR:-3, **{p[-1]:1 for p in comp}}
    rng = np.random.default_rng(SEED)
    controls = {}
    born = charged_write(DOUBLE,VACANT)
    cases = ((WEAK_UP,WEAK_DOWN),(WEAK_DOWN,WEAK_UP))
    collar = []
    for weak in cases:
        row = {(coin,d):v for (coin,d,a,b),v in born.items() if (a,b)==weak}
        assert 2*sum(v*v for v in row.values())==1
        collar.append(row)
    assert collar[0].keys()==collar[1].keys()
    assert all(collar[0][a]*collar[0][b]==collar[1][a]*collar[1][b] for a in collar[0] for b in collar[0])
    for c,initial in (("coupled",init),("coupled_plus_face_loop",init),("link_update_disabled",init),
                      ("blank",Counter()),("calibrated_fractional_link",Counter())):
        if c=="calibrated_fractional_link":
            f = Counter()
            # Prepared colour third, with a fixed outside return.
            fieldput(f,DONOR,ROUTE[0],-1)
            color = next(k for k,v in enumerate(charge) if v==1)
            shots = {}
            for i,(a,b) in enumerate(zip(ROUTE,ROUTE[1:]),1):
                fieldput(f,a,b,-transfer(a,b,(color,WEAK_UP),(WEAK_UP,color),charge))
                assert fluxdiv(f)=={DONOR:-1,b:1}
                if i in (3,6):
                    shots["inside_stop" if i==3 else "outside_stop"]=detector(f,cuts)
            assert [[y["enclosed_thirds"] for y in s] for s in shots.values()]==[[1,1],[0,0]]
            controls[c]={"single_link_meter_plus_minus_zero_thirds":[readedge(j) for j in (-1,0,1)],
                         "transported_third_cut_records":shots}
            continue
        rows = []
        for weak in (cases if c != "blank" else (None,)):
            f = initial.copy()
            if c=="coupled_plus_face_loop":
                for a,b in cycle:
                    fieldput(f,a,b,1)
                assert f!=initial and fluxdiv(f)==fluxdiv(initial)
            meter_rows = {"before_birth":detector(f,cuts)}
            state = {p:WEAK_UP for p in ROUTE}
            state[DONOR]=DOUBLE;state[ROUTE[0]]=VACANT
            charge_ref = {p[-1]:1 for p in comp} if c!="blank" else {}
            if c=="blank":
                state = {p:WEAK_UP for p in state}
            else:
                w=(state[DONOR],state[ROUTE[0]])
                if c!="link_update_disabled":
                    # Outward electric field changes by -J on the updated seam.
                    fieldput(f,DONOR,ROUTE[0],-transfer(DONOR,ROUTE[0],w,weak,charge))
                state[DONOR],state[ROUTE[0]]=weak
            for i,(a,b) in enumerate(zip(ROUTE,ROUTE[1:]),1):
                pair=state[a],state[b]
                assert state[b]==WEAK_UP
                swapped=pair[::-1]
                if c!="link_update_disabled":
                    fieldput(f,a,b,-transfer(a,b,pair,swapped,charge))
                state[a],state[b]=swapped
                if c!="link_update_disabled":
                    # Independent Gauss check not used by the cut readout.
                    actual={k:charge[v] for k,v in state.items() if charge[v]}
                    assert fluxdiv(f)==(actual|charge_ref)
                if i in (3,6):
                    meter_rows["inside_stop" if i==3 else "outside_stop"]=detector(f,cuts)
            tag = "no_birth" if weak is None else "upper" if weak[0]==WEAK_UP else "lower"
            rows.append({"partner":tag,"stages":meter_rows})
        controls[c]=rows
    for c in ("coupled","coupled_plus_face_loop","link_update_disabled","blank"):
        for row in controls[c]:
            for stage,rs in row["stages"].items():
                each = -3 if (c.startswith("coupled") and row["partner"]=="upper" and stage=="inside_stop") else 0
                assert [r["enclosed_thirds"] for r in rs]==[each,each], (c,stage,row["partner"])
    base = controls["coupled"][0]["stages"]["inside_stop"]
    cur = controls["coupled_plus_face_loop"][0]["stages"]["inside_stop"]
    assert base[0]["compared_reciprocal_readings_in_thirds"]!=cur[0]["compared_reciprocal_readings_in_thirds"]
    return {"law":"Reciprocal Seam material operations with a proposed persistent gauge-link receipt",
            "archive":raw,"source":[DONOR,ROUTE[0]],"all_transport_stops":ROUTE,"closed_cuts":cuts,
            "interior_sets":list(map(sorted,SHAPES)),"prepared_compensator_paths":comp,
            "changed_circulation_control":cycle,"unmodified_native_collar_identical_in_both_charge_placements":True,
            "nonzero_write_and_full_swap_terms_checked_by_fourier_dressing":terms,
            "finite_meter_period":M,"readouts":controls,
            "sampled_joint_herald_counts_in_replay_order":rng.multinomial(TRIALS,[.5,.5]).tolist(),
            "samples":TRIALS,"seed":SEED,
            "scope":"Local exact detector records and synthetic matched herald counts. The link memory, link update, prepared references and commanded swaps are outside the native archive and no new OpenWave grade follows."}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--material",type=Path)
    p.add_argument("--write",action="store_true")
    args=p.parse_args()
    assert args.material or not args.write
    if args.material:
        raw=archive(args.material)
    else:
        raw=json.loads(OUT.read_text())["archive"]
    text=json.dumps(run(raw),indent=2,sort_keys=True)+"\n"
    if args.write:
        OUT.write_text(text)
    else:
        assert text==OUT.read_text(), "Stored boundary replay differs"
    print("Closed-cut observer readings reproduced")
