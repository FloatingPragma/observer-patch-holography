"""Check a metric from signed observer records on the complete registered Level 1 chart."""
import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, maximum_bipartite_matching, shortest_path

from ...row_02.tagged_radar import array, measure as mounts

HERE = Path(__file__).resolve().parent
FLOOR = Fraction(1, 10_000_000)


def distance_table(adjacency):
    d = shortest_path(csr_matrix(adjacency), directed=False, unweighted=True)
    assert np.isfinite(d).all()
    return d.astype(int)


def metric_audit(times, labels):
    n = len(times)
    off = np.triu(np.ones((n, n), dtype=bool), 1)
    excess = times[:, None, :] - times[:, :, None] - times[None, :, :]
    worst = np.unravel_index(np.argmax(excess), excess.shape)
    a,k,b = worst
    comp, parts = connected_components(csr_matrix((times == 0) & ~np.eye(n,dtype=bool)), directed=False)
    return {"diagonal_nonzero": int(np.count_nonzero(np.diag(times))),
            "unordered_asymmetric_pairs": int(np.sum((times != times.T) & off)),
            "unordered_distinct_zero_pairs": int(np.sum((times == 0) & off)),
            "failed_triangles_unordered_endpoints": int(np.sum((excess > 0) & off[:,None,:])),
            "maximum_triangle_excess": int(excess[worst]),
            "worst_witness": {"end_via_end": [int(labels[i]) for i in worst],
               "direct_and_two_legs": [int(times[a,b]), int(times[a,k]), int(times[k,b])]},
            "zero_link_components": int(comp),"zero_link_component_sizes": sorted(np.bincount(parts).tolist())}


def exact_faces(chart, observed_neighbors):
    """Rows receive, columns emit. Both fields have integer units of (3L)^(-tick)."""
    c = chart.C.toarray().astype(int)
    L = math.lcm(*(int(k) for k in chart.area6))
    # One-step electric loop experiment. Every diagonal is negative, every directly
    # reachable other face is positive and all other initial responses are zero.
    first_b = -c.T @ c
    assert np.all(np.diag(first_b) < 0)
    neighbors = first_b > 0
    # Check actual measured one-tick values stay inside this detector's sign resolution.
    first_gain = [Fraction(2 * int(first_b[i,j]),int(chart.area6[i]))
                  for i,j in zip(*np.nonzero(first_b))]
    assert min(abs(k) for k in first_gain) > FLOOR
    np.testing.assert_array_equal(observed_neighbors, neighbors)
    predicted = distance_table(observed_neighbors)

    def table(floor):
        return np.full((chart.F,chart.F), -1,dtype=int),floor
    regular, coarse = table(FLOOR), table(Fraction(1,100))
    e = np.zeros((chart.S,chart.F),dtype=object)
    b = np.eye(chart.F, dtype=int).astype(object)
    scale = 1
    border = [np.flatnonzero(row) for row in c]
    sides = [np.flatnonzero(col) for col in c.T]
    weakest = Fraction(1)
    weak_pair = None
    for n in range(1, 16):
        mid = L * b
        for f, js in enumerate(sides):
            mid[f] -= (2 * L // int(chart.area6[f])) * (c[js,f] @ e[js])
        e = 3 * L * e
        for j, fs in enumerate(border):
            e[j] += c[j,fs] @ mid[fs]
        b = 3 * mid
        scale *= 3 * L
        for out, bound in (regular,coarse):
            new = (out == -1) & (abs(b)*bound.denominator >= scale*bound.numerator)
            out[new] = n
            if out is regular[0] and new.any():
                assert np.all(b[new] > 0)
                for i,j in zip(*np.nonzero(new)):
                    value = Fraction(int(b[i,j]),scale)
                    if value < weakest:
                        weakest,weak_pair = value,[int(j),int(i)]
    t = regular[0]
    np.testing.assert_array_equal(t,predicted+1)
    q = coarse[0]
    theoretical = Fraction(2,3 * int(max(chart.area6))) ** int(predicted.max())
    assert weakest >= theoretical > FLOOR
    return predicted, neighbors, t, {"minimum_first_reading":str(weakest), "emitter_receiver_of_minimum":weak_pair,
            "lower_bound_from_diameter_and_largest_area":str(theoretical), "positive_one_step_loop_floor":str(min(abs(k) for k in first_gain)),
            "coarse_floor":"1/100", "coarse_missed_by_tick15":int(np.sum(q < 0)),
            "coarse_late":int(np.sum((q > 0)&(q > predicted+1)))}


def run_radar(stepper, emitter, receiver, start, sign, wait, enabled=True):
    """Active and no-reply arms on the same background. Each leg samples after its launch."""
    c = stepper.C
    b = np.zeros((c.shape[1],2))
    e = np.zeros((c.shape[0],2))
    received, back, replied = None,None,None
    for tick in range(start+25):
        if tick == start:
            b[emitter] += sign
        if tick > start and received is None and sign*b[receiver,0] >= float(FLOOR):
            received = tick
        if enabled and received is not None and tick == received+wait:
            b[receiver,0] += sign
            replied = tick
        if replied is not None and tick > replied and sign*(b[emitter,0]-b[emitter,1]) >= float(FLOOR):
            back = tick
            break
        stepper.step(e,b)
    return {"launch_tick":start,"detected_by_reflector":received,"relay_tick":replied,
            "return_tick":back,"launch_sign":sign,"extra_wait":wait,"reply_enabled":enabled}


def run(ldc):
    folder = ldc/"science/sphere_light"
    sys.path.insert(0,str(folder))
    import chart as charts
    import light
    wiring = charts.load_wiring(subprocess.check_output(["node",str(folder/"export_wiring.mjs"),"1"]))
    for k,r in zip(("peers","back","enrolled"),mounts.archives.archive(1)):
        np.testing.assert_array_equal(wiring[k],r)
    chart = charts.build(wiring)
    sites = [a for a in range(chart.owners) if chart.member[a] and any(not chart.bridge[s] for s in chart.outward(a)[1])]
    legs, raw = array.calibrate(chart,sites)
    assert np.all(legs>=0)
    old = metric_audit(raw,sites)
    old["asymmetric_one_way_unordered"] = int(np.count_nonzero(np.triu(legs!=legs.T,1)))
    # Repeat the triangle test on triples whose face launch circuits share no seam.
    footprints = [set(np.flatnonzero(mounts.port(chart,a)[1])) for a in sites]
    disjoint = np.array([[not xs & ys for ys in footprints] for xs in footprints])
    triples = disjoint[:,:,None] & disjoint[None,:,:] & disjoint[:,None,:]
    ends = np.triu(np.ones_like(raw,dtype=bool),1)[:,None,:]
    gap = raw[:,None,:] - raw[:,:,None] - raw[None,:,:]
    old["triples_with_pairwise_disjoint_launch_seams"] = int(np.sum(triples & ends))
    old["failed_with_disjoint_launch_seams"] = int(np.sum((gap>0) & triples & ends))
    ia,ib,ic = (int(x) for x in np.unravel_index(np.where(triples & ends,gap,-999).argmax(),gap.shape))
    old["disjoint_witness"] = {"owners":[sites[ia],sites[ib],sites[ic]],
                               "direct_and_two_legs":[int(raw[ia,ic]),int(raw[ia,ib]),int(raw[ib,ic])]}
    # A signed loop and a field-flux impulse are different source preparations.
    stepper = light.Stepper(chart)
    E = chart.C.toarray()
    b = np.zeros((chart.F, chart.F))
    stepper.step(E, b)
    measured_neighbors = b >= float(FLOOR)
    distances, adj, t, protections = exact_faces(chart, measured_neighbors)
    doubled = t + t.T - 2
    assert np.array_equal(doubled,2*distances)
    audit = metric_audit(distances,np.arange(chart.F))
    assert all(audit[k]==0 for k in ("diagonal_nonzero","unordered_asymmetric_pairs","unordered_distinct_zero_pairs",
                                      "failed_triangles_unordered_endpoints"))
    corner = chart.face.reshape(-1,3)
    mounts_at = np.zeros((chart.F,chart.owners),dtype=bool)
    for a in np.flatnonzero(chart.member):
        mounts_at[corner[a],a] = True
    owners = maximum_bipartite_matching(csr_matrix(mounts_at),perm_type="column")
    assert len(set(owners)) == chart.F and np.all(owners>=0)
    emitter, receiver = map(int,np.argwhere(distances == distances.max())[0])
    assert not set(np.flatnonzero(mounts_at[emitter])) & set(np.flatnonzero(mounts_at[receiver]))
    # Distinct owners can share one measured face, and one owner reads several faces.
    own_face = int(corner[0,0])
    other_owner = next(int(a) for a in np.flatnonzero(mounts_at[own_face]) if a!=0)
    neighbor_face = next(int(f) for f in corner[0] if f!=own_face)
    ports_vs_owners = {"two_hosts_same_face":[0,other_owner], "their_face":own_face,
                       "same_port_range":int(distances[own_face,own_face]), "one_host":0,
                       "two_faces_at_that_host":[own_face,neighbor_face], "distinct_port_range":int(distances[own_face,neighbor_face])}
    direct = []
    for i,j in ((emitter,receiver),(receiver,emitter),(emitter,emitter)):
        for start,sign,w,enabled in ((3,1,0,True),(11,-1,3,True),(3,1,0,False)):
            rec = run_radar(stepper,i,j,start,sign,w,enabled)
            predicted = int(2*(distances[i,j]+1)+w)
            assert rec["detected_by_reflector"]-start == int(distances[i,j]+1)
            if enabled:
                assert rec["return_tick"]-start == predicted
            else:
                assert rec["return_tick"] is None
            direct.append({"from_face":i,"to_face":j,"from_owner":int(owners[i]),"to_owner":int(owners[j]),
                           "predicted_duration_if_enabled":predicted,**rec})
    return {"release":"20261203-electric-seams-v1","level":1,"seed":mounts.SEED,
        "archive_sha256":hashlib.sha256((mounts.RER/mounts.archives.RUNS/f"level1-seed{mounts.SEED}.npz").read_bytes()).hexdigest(),
        "manifest_sha256":hashlib.sha256((mounts.RER/mounts.archives.RUNS/"manifest.json").read_bytes()).hexdigest(),
        "raw_seam_round_trips_in_ticks":old,
        "face_distance_ruler":{"owner_for_each_face":owners.tolist(),"observed_one_step_positive_pairs":adj.astype(int).tolist(),
            "all_corrected_radar_distances":distances.tolist(),"total_directed_acquisitions":chart.F**2,
            "metric_checks":audit,"faces_vs_hosts":ports_vs_owners,"diameter":int(distances.max()),"floor":str(FLOOR),"controls":protections,
            "held_radar_replays":direct}}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ldc",type=Path,default=mounts.RER.parent/"large-defect-collider")
    p.add_argument("--write",action="store_true")
    args=p.parse_args()
    out=run(args.ldc.resolve())
    path=HERE/"readings.json"
    if args.write:
        path.write_text(json.dumps(out,indent=2)+"\n")
    elif out!=json.loads(path.read_text()):
        raise ValueError("Distance records differ")
    face=out["face_distance_ruler"]
    print(out["raw_seam_round_trips_in_ticks"],face["controls"],face["held_radar_replays"][:2])


if __name__=="__main__":
    main()
