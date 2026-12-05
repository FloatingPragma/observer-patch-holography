"""Test a signed free field waveform on the bounded Level 13 face charts."""

import argparse
from collections import Counter, deque
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path
import json

import sympy as sy

from .....electric import ElectricField, CHARGE_THIRDS, swap_term


HERE = Path(__file__).resolve().parent
STEPS = 28
ON_BAND = (Q(1, 2), Q(3, 4))  # Parameters 18(1 - cos omega), frozen for both charts.
WAIT = 2
SECOND = 5
MANIFEST = "33edffbc88f3cf1bbc61054e9b41337febea1dc2ebf29a16b9cafd01a11e8c45"


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def ordered_sides(face):
    return tuple(zip(face, face[1:]+face[:1], strict=True))


def key(a, b):
    return min(a, b), max(a, b)


def setup(chart):
    faces = tuple(tuple(map(int, f)) for f in chart["faces"])
    edges = tuple(tuple(map(int, e)) for e in chart["edges"])
    sides = tuple(map(ordered_sides, faces))
    require(set(edges) == {key(a, b) for f in sides for a, b in f} and
            len(edges) == len(set(edges)), "Different face or seam ledger")
    require(all(a < b for a,b in edges), "Noncanonical edge orientation")
    require(all(len(f) in (5,6) and len(f)==len(set(f)) for f in faces), "Malformed face")
    incidence = [{key(a,b): 1 if a < b else -1 for a,b in f} for f in sides]
    n = len(faces)
    k = [[sum(sign*incidence[j].get(e,0) for e,sign in incidence[i].items())
          for j in range(n)] for i in range(n)]
    require(all(k[i][i]==len(faces[i]) and all(k[i][j] in (0,-1) for j in range(n) if j!=i)
                for i in range(n)), "Unexpected oriented Gram matrix")
    return faces, edges, k


def shortest_paths(k, src):
    paths = {src: (src,)}
    frontier = deque([src])
    while frontier:
        a = frontier.popleft()
        for b,value in enumerate(k[a]):
            if value == -1 and b not in paths:
                paths[b] = (*paths[a], b)
                frontier.append(b)
    require(len(paths) == len(k), "Phase comparison expects one connected aperture")
    return paths


def advance(k, source):
    """Exact reduced observer circulation transfer at all sampled fields.

    One booked winding changes E by 3 C[source]. For a free run the
    circulation c = C^T E solves c_1=(I-K/9)c_0 and
    c_(n+1)=(2I-K/9)c_n-c_(n-1).
    """
    cur = [3*r[source] for r in k]

    def mul(y):
        return [sum(a*b for a,b in zip(r,y,strict=True) if a) for r in k]

    nxt = [9*a-b for a,b in zip(cur,mul(cur),strict=True)]
    scale = 1
    for _ in range(STEPS):
        yield [Q(c,scale) for c in cur]
        past,cur = cur,nxt
        nxt = [18*a-b-81*c for a,b,c in zip(cur,mul(cur),past,strict=True)]
        scale *= 9


def acquire(faces, edges, source, windings):
    """Execute stock exchanges and native exact field updates independently."""
    f = faces[source]
    mover = f[0]
    graph = {a: set() for a,b in edges for a in (a,b)}
    for a,b in edges:
        graph[a].add(b)
        graph[b].add(a)
    refs = sorted(graph.keys()-set(f))[:3]
    require(len(refs)==3, "Cannot park three compensating charges off winding")
    paths = {mover: (mover,)}
    queue = deque([mover])
    while queue:
        a=queue.popleft()
        for b in sorted(graph[a]-paths.keys()):
            paths[b]=(b,*paths[a])
            queue.append(b)
    require(len(paths)==len(graph), "No common region for the charge reference")
    stock = dict.fromkeys(graph,4)  # Neutral weak stock.
    stock[mover]=5  # -3 thirds.
    e0=Counter()
    for b in refs:
        stock[b]=1  # +1 third.
        for a,b2 in zip(paths[b],paths[b][1:]):
            e0[key(a,b2)]+=1 if a<b2 else -1
    initial = stock.copy()
    charge = {a:CHARGE_THIRDS[t] for a,t in stock.items()}
    field = ElectricField(edges,e0,faces=faces)
    marks = []
    for n in range(STEPS):
        sense = windings.get(n,0)
        if sense:
            for a,b in ordered_sides(f if sense==1 else (f[0],*reversed(f[1:]))):
                term=swap_term(stock[a],stock[b],field.read(a,b))
                stock[a],stock[b]=term.left,term.right
                field.apply_term(a,b,term)
        require(stock==initial and field.divergence()==charge, "Winding perturbs stock or charge")
        require(all(field.read(a,b)==-field.read(b,a) for a,b in edges), "Opposite edge names disagree")
        marks.append([sum(field.read(a,b) for a,b in ordered_sides(f)) for f in faces])
        field.step(Q(1,3))
    return marks


def difference(a,b):
    return [[x-y for x,y in zip(r,s,strict=True)] for r,s in zip(a,b,strict=True)]


def first(samples):
    return next(i for i,z in enumerate(samples) if z)


def tone(k, source, receivers):
    """Certified time-harmonic particular solutions, not transients.

    At cos(omega)=1-lambda/18, the circulation driven by booked windings
    has a common phase factor at every face. The resolvent vector below
    gives exact receiver/source ratios independently of that factor.
    """
    mat = sy.Matrix(k)
    basis = sy.eye(len(k))[:,source]
    out=[]
    for lam0 in ON_BAND:
        lam=sy.Rational(lam0)
        system=mat-lam*sy.eye(len(k))
        require(system.det(method="domain-ge"), "A booked phase frequency hits an exact mode")
        response=system.inv(method="DM")*(mat*basis)
        require(system*response==mat*basis and response[source], "No calibrated tone solution")
        values={str(j):str(response[j]/response[source]) for j in receivers}
        require(all(response[j] for j in receivers), "No qualified tone at selected receiver")
        out.append({"lambda":str(lam),"cos_omega":str(1-lam/18),
                    "exact_real_receiver_over_source_phase_factors":values})
    return out


def report_chart(chart):
    faces,edges,k=setup(chart)
    source=0
    paths=shortest_paths(k,source)
    held=max(paths, key=lambda j: (len(paths[j]), -j))
    path=paths[held]
    require(len(path)>=3,"No independent held route beyond the launch face")
    receivers=path[1:]
    blank=acquire(faces,edges,source,{})
    waves=difference(acquire(faces,edges,source,{0:1}),blank)
    model=list(advance(k,source))
    require(waves==model, "Reduced signed pulse differs from native field updates")
    revsign=difference(acquire(faces,edges,source,{0:-1}),blank)
    require(all(x==-y for r,s in zip(waves,revsign,strict=True) for x,y in zip(r,s,strict=True)),
            "Sign is not preserved")

    hblank=acquire(faces,edges,held,{})
    back=difference(acquire(faces,edges,held,{0:1}),hblank)
    require(back==list(advance(k,held)) and
            all(a[held]==b[source] for a,b in zip(waves,back,strict=True)),
            "Reciprocal held transfer does not match the native arms")
    nudge={}
    for shift in (0,WAIT):
        duo=difference(acquire(faces,edges,source,{0:1,SECOND+shift:-1}),blank)
        second=difference(duo,waves)
        require(second[:SECOND+shift]==[[0]*len(faces)]*(SECOND+shift) and
                second[SECOND+shift:]==[[-v for v in row] for row in waves[:STEPS-SECOND-shift]],
                "Clocked two-mark wait control failed exact propagation")
        nudge[str(shift)]=first([row[held] for row in second])
    require(nudge[str(WAIT)]-nudge["0"]==WAIT,"Held mark fails to recover injected wait")

    def entry(v):
        reads=[z[v] for z in waves]
        start=first(reads)
        fractions=[x/reads[start] for x in reads[start:start+6]]
        return {"face_index":v,"distance_in_face_links":len(paths[v])-1,
                "first_nonzero_signed_reading":start,"first_reading":str(reads[start]),
                "next_six_readings_divided_by_first":list(map(str,fractions)),
                "plain_trace":list(map(str,reads))}
    entries=[entry(j) for j in receivers]
    near,far=entries[0],entries[-1]
    # In a fixed nearest-neighbour stencil each additional face link adds
    # one first possible slot. This checks only onset, then holds shape out.
    far_first_prediction=near["first_nonzero_signed_reading"]+len(path)-2
    require(far_first_prediction==far["first_nonzero_signed_reading"],"Connected support did not propagate")
    compare=list(zip(near["next_six_readings_divided_by_first"],
                     far["next_six_readings_divided_by_first"],strict=True))
    first_shape_miss=next((i for i,(a,b) in enumerate(compare) if a!=b),None)
    return {"root_face_index":source,"path_registered_from_sorted_connected_faces":path,
            "root_face_owners":faces[source],"checked_signed_cross_arm_readings":STEPS,
            "checked_each_face_each_native_update":len(faces)*STEPS,
            "held_face_reads":entries[-1], "earlier_face_reads":entries[:-1],
            "held_onset_from_near_face_link_delay":far_first_prediction,
            "first_held_shape_failure_after_aligned_onsets":first_shape_miss,
            "two_opposite_signed_marks_control": {
                "known_added_source_wait_updates":WAIT,
                "matched_second_mark_initial_arrival_by_added_wait":nudge,
                "compare_second_mark_after_subtracting_frozen_first_waveform":True},
            "two_frequency_bounded_aperture_particular_solution":tone(k,source,(path[1],held))}


def report():
    raw = (HERE/"aperture.json").read_bytes()
    doc=json.loads(raw)
    require(doc["source"]["level13_manifest_sha256"]==MANIFEST and
            doc["release"]=="20261203-electric-seams-v1","Unregistered input manifest")
    return {"scope":"Commissioned balanced stock winding and native electric updates on registered or rebooked face charts. Inferred joint face circulation is not a dated flight or a proper clock.",
            "manifest_sha256":MANIFEST,"aperture_receipt_sha256":sha256(raw).hexdigest(),
            "recorded_enrollment":report_chart(doc),
            "rebooked_control":report_chart(doc["rebooked_control"])}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    args=parser.parse_args()
    measured=json.dumps(report(),indent=2)+"\n"
    if args.verify:
        require(measured==(HERE/"flight.json").read_text(),"Changed signed flight receipt")
        print("Verified both bounded signed field comparisons against native updates")
    else:
        print(measured,end="")


if __name__=="__main__":
    main()
