"""Predict a held receiver's clock and head receipts for the released weak pair."""

import argparse
from hashlib import sha256
import json
from math import atan2, cos, degrees, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from .released_pair_echo import BASE, BOUND_CUT, SURVEY, load_geometry, open_pair_operator


OUT = Path(__file__).with_name("held-view-motion.json")
SHOTS = 1 << 22
ETA = .25
TRAIN_TIMES = (12,60,108)
FUTURE = 156
CONTRASTS = ("selected_first_echo", "all_starts", "late_only")


def held_geometry(stations, held):
    """The two chart placements have identical routed reflectors and clocks."""
    m = len(stations)
    z = 2*pi*np.arange(m)/m
    planar = np.column_stack([np.cos(z),np.sin(z),np.zeros(m)])/(2*sin(pi/m))
    lift = planar.copy()
    a,b = planar[[0,m//2]]
    u = (b-a)/np.linalg.norm(b-a)
    theta = pi/6
    for i in range(1,m//2):
        w = lift[i]-a
        lift[i] = a + cos(theta)*w + sin(theta)*np.cross(u,w) + (1-cos(theta))*np.dot(u,w)*u
    np.testing.assert_allclose(np.linalg.norm(np.roll(planar,1,axis=0)-planar,axis=1),1,atol=1e-12)
    np.testing.assert_allclose(np.linalg.norm(np.roll(lift,1,axis=0)-lift,axis=1),1,atol=1e-12)
    near = [(held-1)%m,held,(held+1)%m]
    np.testing.assert_array_equal(planar[near],lift[near])
    ray = lift[1]-lift[held]
    elevation = degrees(atan2(ray[2],np.linalg.norm(ray[:2])))
    assert abs(elevation)>5
    return {
        "unit_edge_planar_placement":planar.tolist(), "unit_edge_folded_placement":lift.tolist(),
        "observational_equivalence": "All operations in this reader depend on booked routes and local apertures, not on positions in these placements.",
        "same_held_heads_unchanged_under_fold":[stations[i] for i in near],
        "contrasting_direction_from_held_to_launch_aperture_degrees":[0.,elevation],
        "witness_aperture":stations[1],
    }


def straight_line_test(stations, measured):
    """Two shortest branches of a cycle cannot both be straight radar rays."""
    m = len(stations)
    a,b,l,r = [stations[i] for i in (0,m//2,1,m-1)]
    def d(s,t):
        return measured[frozenset((s,t))]
    # Both triangle inequalities saturate. Equal steps from a toward b
    # must coincide under a direct Euclidean ruler of any dimension.
    assert d(a,b)==d(a,l)+d(l,b)==d(a,r)+d(r,b)
    assert d(a,l)==d(a,r)==1
    assert d(l,r)==2
    return {"origin_antipode_left_right":[a,b,l,r],
            "origin_antipode_origin_left_left_antipode_origin_right_right_antipode_left_right":
                [d(a,b),d(a,l),d(l,b),d(a,r),d(r,b),d(l,r)],
            "direct_straight_ruler_implied_left_right":0,
            "scope":"Exact uniform straight-path travel-time ruler in a static flat spatial chart, not an exclusion of effective bulk geometry."}


def panel(panel_data, survey_data, rng):
    n,route,stub,links,stations = load_geometry(panel_data,survey_data)
    states,index,h = open_pair_operator(n,links)
    e,V = eigh(h)
    B = V[:,e<BOUND_CUT]
    assert B.shape[1]==n-1
    m = len(stations)
    A, B_view, C = 0,m-1,m-2
    no = m
    masks = np.zeros((m,len(states)),bool)
    for a,b in links:
        if b==n or route[a][0]!=route[b][0]:
            continue
        masks[stations.index(route[a][0]),index[tuple(sorted((a,b)))]]=True
    assert np.max(masks.sum(axis=0))==1 and np.all(masks.sum(axis=1)==2)
    booked = {frozenset(r["stations"]):r["echo_half_round_trip_ticks"]
              for r in survey_data["ruler_audit"]["pair_comparisons"]}

    def dictionary(view):
        # Receiver-specific display order. The forecaster resolves the local
        # head and half delay through the separate fixed-mount survey.
        out = []
        for walk in range(m):
            j = (view+walk)%m
            d = min(walk,m-walk)
            assert walk==0 or d==booked[frozenset((stations[j],stations[view]))]
            side = "local" if walk==0 else "both" if walk==m//2 else "+" if walk<m//2 else "-"
            out.append((d,side,j))
        out.sort(key=lambda x:x[:2])
        assert len({r[:2] for r in out})==m
        return out

    books = {view:dictionary(view) for view in (A,B_view,C)}
    cache = {}
    def step(time,pinned):
        assert time>=0
        key = (time,pinned)
        if key not in cache:
            cache[key] = np.eye(len(e)) if pinned else (V*np.exp(-1j*time*(e-BOUND_CUT)))@V.T
        return cache[key]

    def probe(v,view,mode,pinned):
        book = books[view]
        if mode=="common_reflection":
            out = [(0,sqrt(ETA)*masks[j]*v) for _,_,j in book]
            out.append((0,(1+(sqrt(1-ETA)-1)*masks.any(axis=0))*v))
        else:
            assert mode=="swept"
            out = [None]*(m+1)
            w = v.copy()
            for d in range(m//2+1):
                active = [(k,j) for k,(q,_,j) in enumerate(book) if q==d]
                for k,j in active:
                    out[k]=(d,sqrt(ETA)*masks[j]*w)
                w *= 1+(sqrt(1-ETA)-1)*masks[[j for _,j in active]].any(axis=0)
                if d<m//2:
                    w=step(1,pinned)@w
            out[no]=(m//2,w)
        assert abs(sum(np.vdot(w,w).real for _,w in out)-np.vdot(v,v).real)<2e-11
        return out

    aperture = np.array([index[tuple(sorted((i,(i+1)%n)))] for i in range(n)])
    origin = float(np.mean(np.flatnonzero(masks[1,aperture])))
    relative = (np.arange(n)-origin+n/2)%n-n/2
    setups = {}
    for setting,heading in (("forward",1),("reverse",-1),("pinned",1)):
        v = np.zeros(len(e),complex)
        v[aperture]=np.exp(-relative**2/(2*1.6**2)+heading*1j*pi*relative/2)
        v=B@(B.T@v)
        v/=np.linalg.norm(v)
        setups[setting]=v
    np.testing.assert_allclose(setups["forward"],setups["reverse"].conj(),atol=1e-12)

    def get_sample(view,t,mode,setting):
        v=setups[setting]
        pinned=(setting=="pinned")
        result = np.zeros((m+1,m+1))
        def probabilities(w):
            return [np.vdot(a,a).real for _,a in probe(w,view,mode,pinned)]
        for i,(r,w) in enumerate(probe(v,A,"swept",pinned)):
            result[i] = probabilities(step(t-r,pinned)@w)
        single = np.array(probabilities(step(t,pinned)@v))
        assert abs(result.sum()-1)<1e-11 and abs(single.sum()-1)<1e-11
        return {"joint_first_A_and_final_receipts":rng.multinomial(SHOTS,result.ravel()/result.sum()).reshape(result.shape).tolist(),
                "late_only":rng.multinomial(SHOTS,single/single.sum()).tolist()}

    select=next(k for k,(d,h,j) in enumerate(books[A]) if (d,h,j)==(1,"+",1))

    def record_pdf(data,contrast):
        if contrast=="selected_first_echo":
            row = np.array(data["joint_first_A_and_final_receipts"][select])
        elif contrast=="all_starts":
            row = np.sum(data["joint_first_A_and_final_receipts"],axis=0)
        else:
            row = np.array(data["late_only"])
        assert row.sum()>0
        return row/row.sum(),int(row.sum())

    def decode(view,data,contrast):
        q,_ = record_pdf(data,contrast)
        route_counts = np.zeros(m+1)
        for k,(_,_,j) in enumerate(books[view]):
            route_counts[j]=q[k]
        route_counts[no]=q[no]
        return route_counts

    def encode(view,q):
        # Writes receiver-specific time + head outcomes. Never uses the
        # held receiver's target counts, rendered geometry or latent state.
        return np.array([q[j] for _,_,j in books[view]]+[q[no]])

    def advection(series):
        phases = np.unwrap(np.angle(series[:,:m]@np.exp(2j*pi*np.arange(m)/m)))
        slope = float(np.polyfit(TRAIN_TIMES,phases,1)[0]*m/(2*pi))
        whole,sub = divmod(slope*(FUTURE-TRAIN_TIMES[-1]),1.)
        end = series[-1].copy()
        end[:m] = (1-sub)*np.roll(end[:m],int(whole))+sub*np.roll(end[:m],int(whole)+1)
        return slope,end

    def score(held,pred,contrast):
        actual,denom = record_pdf(held,contrast)
        return {"forecast_receipt_distribution":pred.tolist(),
                "held_comparison_count":denom, "total_variation":float(np.abs(pred-actual).sum()/2),
                "predicted_and_observed_modal_receipt_idx":[int(x) for x in (np.argmax(pred[:m]),np.argmax(actual[:m]))]}

    results = []
    for mode in ("swept","common_reflection"):
        for setup in setups:
            training = {v:{t:get_sample(v,t,mode,setup) for t in TRAIN_TIMES} for v in (A,B_view)}
            forecasts = {}
            for contrast in CONTRASTS:
                series = np.array([np.mean([decode(v,training[v][t],contrast) for v in training],axis=0)
                                   for t in TRAIN_TIMES])
                slope,end=advection(series)
                forecasts[contrast]={
                    "drift_in_gateway_intervals_per_supplied_tick":slope,
                    "forecast":{t:encode(C,p) for t,p in zip(TRAIN_TIMES,series,strict=True)},
                    "future_prediction_using_drift":encode(C,end),
                    "future_persistence_control":encode(C,series[-1]),
                }
            # Only open the target-receiver acquisition after closing the
            # forecasts. A fresh continuation shares A's first instrument.
            held = {t:get_sample(C,t,mode,setup) for t in (*TRAIN_TIMES,FUTURE)}
            scores = {}
            for contrast,f in forecasts.items():
                scores[contrast] = {
                    "drift_in_gateway_intervals_per_supplied_tick":f["drift_in_gateway_intervals_per_supplied_tick"],
                    "held_view_only":{t:score(held[t],q,contrast) for t,q in f["forecast"].items()},
                    "view_and_epoch_held_future_drift":score(held[FUTURE],f["future_prediction_using_drift"],contrast),
                    "view_and_epoch_held_persistence":score(held[FUTURE],f["future_persistence_control"],contrast),
                }
            results.append({"probe_mode":mode,"launch":setup,
                            "training_receipts_by_view_index_then_epoch":training,
                            "held_receiver_receipts_by_epoch":held,"predictions":scores})
    return {"ring_ports":n,"native_footprint":panel_data["birth"],"open_stub":stub,
            "training_view_indices":[A,B_view],"held_view_index":C,"stations_for_calibration":stations,
            "receipt_keys_by_view_index":{v:[{"echo_round_trip_ticks":2*d,"head":h,"surveyed_aperture":stations[j]}
                                            for d,h,j in book]+[{"no_echo":True}] for v,book in books.items()},
            "first_A_selected_receipt_index":select,
            "straight_line_ruler_control":straight_line_test(stations,booked),
            "equal_route_length_fold_control":held_geometry(stations,C),
            "experiments":results}


def run():
    raw,cal = BASE.read_bytes(),SURVEY.read_bytes()
    survey=json.loads(cal)
    assert survey["collision_input_sha256"]==sha256(raw).hexdigest()
    rng=np.random.default_rng(202612031345)
    return {"scope":"Held-view receiver forecasts for fresh controlled Level 13 releases. The clocks, reflector and route-reader are supplied. No proper distance or native reflection is assumed.",
            "source_and_ruler_inputs_sha256":[sha256(raw).hexdigest(),sha256(cal).hexdigest()],
            "shots_per_acquisition":SHOTS,"coupling_efficiency":ETA,"training_epochs":TRAIN_TIMES,
            "future_held_epoch":FUTURE,
            "epoch_record_dictionary":{
                "swept": "Local launch at t, return at t+2r, with r the recorded half delay.",
                "common_reflection": "Separately addressed launches at t-r for each calibrated aperture range r, local return at t+r.",
            },
            "panels":[panel(p,q,rng) for p,q in zip(json.loads(raw)["panels"],survey["cohorts"],strict=True)]}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify",action="store_true")
    verify=parser.parse_args().verify
    raw=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if verify:
        assert raw==OUT.read_text()
        print("Verified held-view and future-epoch forecasts and the route-preserving fold.")
    else:
        OUT.write_text(raw)
