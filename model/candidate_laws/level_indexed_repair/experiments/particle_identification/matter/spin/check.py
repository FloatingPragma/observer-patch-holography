"""Proper rotations of the full Level 202 geometry and actual paid lane readings."""
import argparse
from functools import cache
import json
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
ROOT = LAW.parents[2]
sys.path.insert(0,str(LAW))
sys.path.insert(0,str(ROOT/"model/experiments/mamenas_visser_formation"))
from engine import Settlement
from opening import Opening
from ports import LEAN, OPPOSITE, RINGS, PORTS
from reader import peer
from screen import FACES, Screen
sys.path.insert(0,str(ROOT/"code/a5_closure"))
import coset_carrier_certificate as cover

LEVEL = 202
ROOTS = Screen(0)
FIRST = Screen(1)
CONFIG = dict(root_neighbor=ROOTS.across.tolist(),root_reciprocal_slot=ROOTS.back.tolist())


@cache
def adjacent(home):
    return tuple(peer(CONFIG,LEVEL,home,k)[0] for k in range(3))


@cache
def corners(home):
    # Formal root-vertex barycentric coordinates of the finest three corners.
    root,word = divmod(home,4**LEVEL)
    t = [tuple((1<<LEVEL) if i==v else 0 for i in range(12)) for v in FACES[root]]
    for rank in reversed(range(LEVEL)):
        choice = (word>>(2*rank)) & 3
        m = [tuple((a+b)//2 for a,b in zip(t[k],t[(k+1)%3])) for k in range(3)]
        t = m if choice==3 else [t[choice],m[choice],m[(choice-1)%3]]
    return tuple(t)


def rotations():
    pulse = []
    for ring in RINGS:
        g = list(PORTS)
        for a,b in zip(ring,ring[1:]+ring[:1]):
            g[a],g[OPPOSITE[a]] = b,OPPOSITE[b]
        pulse.append(tuple(LEAN[g[LEAN.index(i)]] for i in range(12)))
    group = {tuple(PORTS)}
    for _ in range(3):
        group |= {tuple(r[i] for i in t) for t in group for r in pulse}
    assert len(group)==60
    directed = {f[i:]+f[:i] for f in FACES for i in range(3)}
    assert all(all(tuple(r[i] for i in f) in directed for f in FACES) for r in group)
    return group


def select(order):
    for vertex in (range(12) if order==5 else range(12,FIRST.n_corners)):
        rows,slots = np.where(FIRST.homes==vertex)
        homes = {int(h)*4**201+int(k)*4**200 for h,k in zip(rows,slots)}
        ring = [min(homes)]
        cursor = min(h for h in adjacent(ring[0]) if h in homes)
        while cursor != ring[0]:
            ring.append(cursor)
            cursor, = [h for h in adjacent(cursor) if h in homes and h!=ring[-2]]
        assert set(ring)==homes and len(ring)==(5 if order==5 else 6)
        collar = set(h for u in ring for h in adjacent(u))
        if any(h%257==139 for h in collar|homes):
            continue
        center, = set.intersection(*(set(corners(h)) for h in ring))
        support = [i for i,c in enumerate(center) if c]
        assert len(support)==(1 if order==5 else 2)
        distance = 1 if order==5 else 3
        for r in rotations():
            inverse = tuple(r.index(i) for i in range(12))
            def image(h):
                return {tuple(c[i] for i in inverse) for c in corners(h)}
            if all(image(h)==set(corners(ring[(i+distance)%len(ring)])) for i,h in enumerate(ring)):
                t = tuple(range(12))
                for j in range(1,order+1):
                    t = tuple(r[i] for i in t)
                    assert (t==tuple(range(12))) == (j==order)
                if order==2:
                    assert [r[i] for i in support]==support[::-1]
                return ring,support,r
    raise AssertionError("no working proper orbit")


def compare_cover(axes):
    path = ROOT/"code/a5_closure/manifests/coset_carrier_reference.json"
    source = cover.build_source(cover.load_json(path))
    quotient,_ = cover.central_quotient(source)
    fixture = cover.load_fixture()
    assert fixture.port_action == rotations()
    _,placements,_ = cover.presentation_placements(quotient)
    placement = min(placements,key=cover.placement_key)
    phi,_ = cover.relabel(quotient,placement,cover.build_incidence(quotient,placement),fixture)
    indices,reps = cover.coset_index(quotient,placement[0])
    def row(g):
        return tuple(phi[indices[quotient.mul(quotient.canon(g),reps[phi.index(i)])]] for i in range(12))
    result = {}
    for order,rotation in axes:
        lifts = [g for g in source.elements if row(g)==rotation]
        assert len(lifts)==2
        central = []
        for g in lifts:
            product = source.identity
            for _ in range(order):
                product = source.mul(product,g)
            central.append(product)
        if order==2:
            assert central==[source.minus_identity]*2
        else:
            assert set(central)=={source.identity,source.minus_identity}
        result[order] = dict(lifts=lifts,powers=central)
    return dict(identity=source.identity,minusIdentity=source.minus_identity,axes=result)


def shoot(ring,sequence,tag=None):
    # Every unused register on the complete sphere is parked throughout this
    # prefix. The collar supplies every real sender slot at a visited receiver.
    names = sorted({h for u in ring for h in adjacent(u)} | set(ring) | set(sequence))
    reporter_home = adjacent(0)[1]
    names = sorted(set(names)|{h for u in sequence for h in adjacent(u)}|{0,reporter_home})
    n = len(names)*2
    mapping = {h:2*i for i,h in enumerate(names)}
    def reg(h,lane):
        return mapping[h]+lane
    route = [reg(h,i%2) for i,h in enumerate(sequence)]
    near = np.full((n+1,3),n,dtype=np.int32)
    priority = np.full_like(near,-1)
    for i,h in enumerate(names):
        for lane in range(2):
            u = 2*i+lane
            for k,v in enumerate(adjacent(h)):
                if v in mapping and v%257!=139:
                    near[u,k]=reg(v,1-lane)
            donors = sorted(int(v) for v in near[u] if v!=n)
            priority[u,:len(donors)]=donors
    stock = np.ones(n+1,np.int32)
    stock[-1] = 0
    stock[route[0]] += 1
    active = np.ones(n+1,bool)
    active[-1] = False
    for i,h in enumerate(names):
        if h%257==139:
            active[2*i:2*i+2]=False
            stock[2*i:2*i+2]=0
    hand = np.zeros(n+1,np.int32)
    assert len(set(route[:-1]))==len(route)-1
    for u,v in zip(route,route[1:]):
        hand[u]=near[u].tolist().index(v)
    mask = np.zeros(n+1,np.uint8)
    mask[route[0]]=1
    if tag is not None:
        mask[reg(tag,1)] = 2
    mesh = Opening(LEVEL,1,1477,names,[],reg(reporter_home,1),near,n,stock,hand,active,mask,priority,None)
    bank = Settlement(mesh)
    route_tickets = []
    for u,v in zip(route,route[1:]):
        expected_side = near[u].tolist().index(v)
        assert bank.stock[u] == 2 and sum((bank.stock>1)&mesh.active)==1
        expected_mask = int(bank.mask[u])
        sent_credit, got_credit = int(bank.credit[u]),int(bank.credit[v])+1
        bank.advance(limit=1)
        assert bank.stock[v]==2 and int(bank.credit[v])==got_credit
        issue,receipt = int(bank.words(u)[-1]),int(bank.words(v)[-1])
        assert issue%8==expected_side and priority[v,receipt%8-3]==u
        assert issue//8==receipt//8==expected_mask
        route_tickets.append([names[u//2],u%2,expected_side,int(bank.sent[u,expected_side]),
                              sent_credit,names[v//2],v%2,got_credit,expected_mask])
    def book(u):
        return dict(home=names[u//2],lane=u%2,words=bank.words(u).tolist(),
                    stock=int(bank.stock[u]),mask=int(bank.mask[u]),pages=bank.page[u].tolist(),
                    credit=int(bank.credit[u]),debit=int(bank.debit[u]),hand=int(bank.hand[u]),
                    known=bank.known[u].tolist())
    return dict(tickets=route_tickets,final=book(route[-1]),
                startLaneBooks=[book(reg(sequence[0],i)) for i in (0,1)],
                approach=book(route[-2]))


def study():
    pent,vertex,r5 = select(5)
    hexagon,edge,r2 = select(2)
    p1 = shoot(pent,pent+[pent[0]])
    p2 = shoot(pent,pent+pent+[pent[0]])
    e1 = shoot(hexagon,hexagon+[hexagon[0]])
    assert [x["final"]["lane"] for x in (p1,p2,e1)]==[1,0,0]
    detector, = set(adjacent(hexagon[3]))-set(hexagon)
    arcs = {}
    for sign in (1,-1):
        seq = [hexagon[(i*sign)%6] for i in range(4)]+[detector]
        for tagged in (False,True):
            arcs[f"{sign}/{tagged}"] = shoot(hexagon,seq,hexagon[1] if tagged else None)
    a,b = arcs["1/False"],arcs["-1/False"]
    assert a["final"]==b["final"] and a["tickets"][-1]==b["tickets"][-1]
    assert a["tickets"][-2][0]!=b["tickets"][-2][0]
    assert arcs["1/True"]["final"]["mask"]==3 and arcs["-1/True"]["final"]["mask"]==1
    return dict(vertex=vertex,proper72=r5,pentagon=pent,edge=edge,proper180=r2,hexagon=hexagon,
                algebraicLift=compare_cover(((5,r5),(2,r2))),
                vertexOne=p1,vertexTwo=p2,edgeOne=e1,opposedHalfTurns=arcs)


if __name__=="__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("--record",action="store_true")
    args = cmd.parse_args()
    data = study()
    raw = json.dumps(data,separators=(",",":"))+"\n"
    path = HERE/"readings.json"
    if args.record:
        path.write_text(raw)
    else:
        assert path.read_text()==raw
    print("Vertex",data["vertex"],"edge",data["edge"],"return lanes",
          [data[k]["final"]["lane"] for k in ("vertexOne","vertexTwo","edgeOne")])
