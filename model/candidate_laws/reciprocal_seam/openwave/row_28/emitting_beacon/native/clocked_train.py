"""Date repeated signed releases and independent receipts on a settled Level 1 sphere."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from math import log, pi, sqrt
from pathlib import Path
import json

import numpy as np
from scipy.linalg import expm

from .....electric import CHARGE_THIRDS
from ...volume_readout.level13_hands import GAPS, SHOTS, hand_chip, outward
from ...volume_readout.level13_field_signal.aperture import ARCHIVE, LAYOUTS, RELEASE, component, incidence, native_graph
from ...volume_readout.level13_field_signal.named_signal import edge, prepare, require, sides, wind


HERE = Path(__file__).resolve().parent
MANIFEST = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
WINDOW = 16
STEPS = 4*WINDOW+7
SEED = 2026120551
SOURCE = (2,5,21,62,24)
OFFSET = 2
SIGNS = ((1,-1),(1,1),(-1,1),(-1,-1))


def locate(archive):
    root = archive/"level1"
    raw = (root/"manifest.json").read_bytes()
    require(sha256(raw).hexdigest() == MANIFEST, "Different Level 1 input")
    manifest = json.loads(raw)
    require(manifest["release"] == RELEASE and manifest["closure_certified"]
            and manifest["owners"] == manifest["reporting_owners"] == 80, "Expected complete settled sphere")
    mats = {}
    hashes = {}
    for fname, (dtype, columns) in LAYOUTS.items():
        b = (root/"material"/fname).read_bytes()
        record = manifest["files"][f"level1/material/{fname}"]
        require(len(b) == record["bytes"] and sha256(b).hexdigest() == record["sha256"],
                "Different archived table")
        hashes[fname] = record["sha256"]
        mats[fname] = np.frombuffer(b,dtype=dtype).reshape(80,columns)

    def row(a):
        return tuple(tuple(map(int,mats[fname][a])) for fname in LAYOUTS)

    face, lookup, missing, adjacent = native_graph(row)
    require(SOURCE == face(2, row(2)[0].index(5)) and not missing(SOURCE), "Lost nominated source")
    dist = component(SOURCE, adjacent, lambda f:not missing(f))
    faces = [SOURCE,*sorted(set(dist)-{SOURCE})]
    edges, gram = incidence(faces)
    owners = set(SOURCE)
    all_facing = {e:lookup(*e) for e in edges}
    require(all(q[1] and q[2][0] == -q[2][1] for q in all_facing.values()),
            "Aperture has a missing reciprocal signed enrollment")

    def private_rim(distance):
        rooms = [f for f in faces if dist[f] == distance and not set(f)&owners]
        supports = [{edge(*e) for e in sides(f)} for f in faces]
        card = {rim:sum(rim in support for support in supports) for rim in edges}
        endpoints = sorted((a,b) for f in rooms for a,b in sides(f)
                           if card[edge(a,b)] == 1)
        require(endpoints, "No frozen remote private side")
        return endpoints[0]

    return faces,edges,gram,private_rim(2),private_rim(4),hashes


def releases(gaps, signword):
    # Trigger each tagged pair at the start and next whole turn of the
    # source phase controller. Read only a gated pair in each window.
    # The program that re-arms the gate is separate from every clock hand.
    ticks = []
    for j,(d,(s,t)) in enumerate(zip(gaps,signword,strict=True)):
        first = OFFSET+j*WINDOW
        ticks.append((first,s))
        phase = Q(0)
        for step in range(first+1,first+WINDOW):
            phase += Q(1,d)
            if phase >= 1:
                require(phase == 1,"Phase controller is not registered for this discretization")
                ticks.append((step,t))
                break
    require(len(ticks) == 2*len(signword), "A held source event is outside its window")
    return dict(ticks)


def acquire(faces, edges, readers, schedule):
    field, stocks, refs = prepare(faces,edges,0)
    charges = {a:CHARGE_THIRDS[v] for a,v in stocks.items()}
    marks = []
    trace = [[],[]]
    for n in range(STEPS):
        before = field.read(*sides(SOURCE)[0])
        if n in schedule:
            wind(field,stocks,SOURCE,schedule[n])
        after = field.read(*sides(SOURCE)[0])
        jump = (after-before)/3
        require(jump in (-1,0,1),"Unknown source marker")
        if jump:
            marks.append((n,int(jump)))
        require(dict(field.divergence()) == charges, "Winding changed the fixed charge reference")
        for out, pair in zip(trace,readers,strict=True):
            a,b = pair
            out.append(field.read(a,b))
            require(out[-1] == -field.read(b,a),"Two ends do not agree on the orientation")
        field.step(Q(1,3))
    return marks,trace,refs


def independent_receipt(faces, gram, reader):
    # The reader is private to one face. Compute its pilot without using
    # the acquisition output for that rim. K is the oriented face Gram.
    named = [(i, 1 if reader in sides(f) else -1) for i,f in enumerate(faces)
             if reader in sides(f) or reader[::-1] in sides(f)]
    require(len(named) == 1, "Receiver is not a single private rim")
    j,s = named[0]
    v = [Q(0) for _ in faces]
    v[0] = Q(3)
    p = v.copy()
    damp = [[Q(c,9) for c in row] for row in gram]
    trace = []
    for n in range(STEPS):
        trace.append(s*v[j])
        p,v = v,[2*a-b-sum(c*x for c,x in zip(row,v,strict=True))
                  for a,b,row in zip(v,p,damp,strict=True)]
    return trace


def match(trace, pilot):
    """Recover mark time and sign from the receiver alone and a fixed impulse response."""
    lag = next(i for i,x in enumerate(pilot) if x)
    marks = []
    for n,y in enumerate(trace):
        fit = sum(s*pilot[n-a] for a,s in marks)
        residue = y-fit
        if n<lag:
            require(not residue, "Response before the registered detector support")
        elif residue:
            sense = residue/pilot[lag]
            require(sense in (-1,1), "Unexplained or merged signed read")
            marks.append((n-lag,int(sense)))
    return [(n+lag,s) for n,s in marks]


def quadratures(rng, times, phase_zero):
    h, states = hand_chip()
    counts = []
    for t in times:
        u = expm(-1j*float(t+phase_zero)*h)
        probs = [np.abs((u@v)[0])**2 for v in states]
        counts.append(rng.binomial(SHOTS,probs).tolist())
    return counts


def decode_clock(raw, eps):
    d = np.asarray(raw)/SHOTS-1/6
    z = d[:,:,0]+1j*d[:,:,1]
    require(np.all(np.abs(z)>sqrt(2)*eps),"No independently resolved clock phase")
    angle = np.unwrap(np.angle(z),axis=0)
    err = np.arcsin(sqrt(2)*eps / np.abs(z))
    gap = np.diff(angle,axis=0)
    e = err[1:]+err[:-1]
    require(np.all(gap-e>0) and np.all(gap+e<pi), "Two clock modes cannot unwrap the booked hand")
    return angle,err


def elapsed_records(panel, pairs):
    phase,err = panel
    words = []
    for (a,_), (b,_) in pairs:
        delta = (phase[b]-phase[a])/GAPS
        uncert = (err[b]+err[a])/GAPS
        lo,hi = max(delta-uncert),min(delta+uncert)
        require(0<lo<=hi,"Two independent gap lines did not agree")
        words.append(outward((lo,hi)))
    return words


def retiming(held_readouts):
    # Same E,B data. This arm moves only the witness hand at the receiver.
    # Reflector, field schedule and signed detector do not use this duty.
    times = [Q(0)]
    calibrated_periods = (4,5,7,11)
    for n in range(STEPS-1):
        which = next((j for j,a in enumerate(held_readouts) if a <= n < a+WINDOW),None)
        if which is None:
            gain = Q(1,5)
        else:
            # Increase only the first four samples of the booked hand.
            # Compensate over the remaining twelve to preserve all
            # independent start-to-start exposure calibrations.
            gap = calibrated_periods[which]
            gain = Q(gap,20) if n < held_readouts[which]+4 else Q(WINDOW-gap,5*(WINDOW-4))
        times.append(times[-1]+gain)
    return times


def force(emission, pilot):
    # Independent operator prediction. The held receiver also has no
    # single-pulse calibration dependence.
    return [sum(s*pilot[n-i] for i,s in emission if i<=n) for n in range(STEPS)]


def extrapolate(intervals):
    a,b,c = intervals[:3]
    d1 = b[0]-a[1],b[1]-a[0]
    d2 = c[0]-b[1],c[1]-b[0]
    if d1[0]<=0 or d2[0]<=0:
        return None
    q = d2[0]/d1[1],d2[1]/d1[0]
    return {"ratio_of_positive_differences":outward(q),
            "held_period_prediction":outward((c[0]+q[0]*d2[0],c[1]+q[1]*d2[1]))}


def frequency_ratios(source, received):
    return [outward((a/d,b/c)) for (a,b),(c,d) in zip(source,received,strict=True)]


def book_periods(raw, marks, eps):
    require(len(marks)==2*len(SIGNS),"Wrong tagged readout window count")
    panel=decode_clock(raw,eps)
    intervals=elapsed_records(panel,zip(marks[::2],marks[1::2],strict=True))
    starts=marks[::2]
    epochs=elapsed_records(panel,zip(starts[:-1],starts[1:],strict=True))
    require(all(a <= WINDOW/5 <= b for a,b in epochs),"Independent hand rejects equal epochs")
    return intervals,epochs


def report(archive=ARCHIVE):
    faces,edges,gram,near,held,hashes = locate(archive)
    readers=(near,held)
    blank_source,blank,refs=acquire(faces,edges,readers,{})
    _,raw_pilot,_=acquire(faces,edges,readers,{0:1})
    _,raw_reverse,_=acquire(faces,edges,readers,{0:-1})
    require(not blank_source,"Blank is not a stationary source")
    pilots=[[y-b for y,b in zip(w,bulk,strict=True)] for w,bulk in zip(raw_pilot,blank,strict=True)]
    reverse=[[y-b for y,b in zip(w,bulk,strict=True)] for w,bulk in zip(raw_reverse,blank,strict=True)]
    checked=[independent_receipt(faces,gram,r) for r in readers]
    require(pilots==checked and reverse==[[-x for x in p] for p in checked],
            "Native pilot signs differ from independently predicted kernel")
    pulse_seqs=(("stationary",(4,4,4,4)),("source_chirp",(4,5,7,11)),("receiver_duty",(4,4,4,4)))
    ordinary=[Q(n,5) for n in range(STEPS)]
    rng=np.random.default_rng(SEED)
    eps=sqrt(log(2*len(pulse_seqs)*3*STEPS*4/.01)/(2*SHOTS))
    arms={}
    durations={}
    for name,gaps in pulse_seqs:
        emission,waves,_=acquire(faces,edges,readers,releases(gaps,SIGNS))
        signals=[[y-b for y,b in zip(w,bulk,strict=True)] for w,bulk in zip(waves,blank,strict=True)]
        require(signals==[force(emission,p) for p in checked],
                "Free field convolution was not a held native prediction")
        received=[match(signals[0],pilots[0]), match(signals[1],checked[1])]
        for r,gap in zip(received,(2,4),strict=True):
            require(r==[(n+gap,s) for n,s in emission],"Signed mark identity changed between observers")
        source=quadratures(rng,ordinary,Q(117,1000))
        rt=retiming([n for n,_ in received[0][::2]]) if name=="receiver_duty" else ordinary
        receiver=quadratures(rng,rt,Q(387,1000))
        independent_witness=quadratures(rng,ordinary,Q(243,1000))
        tS,epochsS=book_periods(source,emission,eps)
        tR,epochsR=book_periods(receiver,received[0],eps)
        tF,epochsF=book_periods(independent_witness,received[1],eps)
        pred=extrapolate(tR)
        require((pred is None) == (name=="stationary"), "Unexpected period-contrast result")
        if pred is not None:
            lo,hi=pred["held_period_prediction"]
            require(lo<=tR[-1][0]<=tR[-1][1]<=hi and pred["ratio_of_positive_differences"][0]>1,
                    "Held clock sample did not pass the increasing-period spoof")
        exactS=[ordinary[b]-ordinary[a] for (a,_),(b,_) in zip(emission[::2],emission[1::2],strict=True)]
        exactR=[rt[b]-rt[a] for (a,_),(b,_) in zip(received[0][::2],received[0][1::2],strict=True)]
        exactF=[ordinary[b]-ordinary[a] for (a,_),(b,_) in zip(received[1][::2],received[1][1::2],strict=True)]
        for data,exp in ((tS,exactS),(tR,exactR),(tF,exactF)):
            require(all(a<=float(z)<=b for (a,b),z in zip(data,exp,strict=True)),
                    "Independent verifier missed a held clock-control period")
        require((extrapolate(tF) is not None)==(name=="source_chirp"),
                "Independent distant clock did not distinguish the two central-record spoofs")
        pair_ratios=frequency_ratios(tS,tR)
        require(all(a<=float(x/y)<=b for (a,b),x,y in zip(pair_ratios,exactS,exactR,strict=True)),
                "Cross-checked source/receiver period ratio missed programmed control")
        durations[name]=exactS,exactR
        arms[name]={"source_marks":emission,"near_marks":received[0],"held_remote_marks":received[1],
                    "signed_signal_by_reader":[list(map(str,t)) for t in signals],
                    "source_witness_quadrature_counts":source,"receiver_witness_quadrature_counts":receiver,
                    "held_remote_witness_quadrature_counts":independent_witness,
                    "source_periods_verified_from_counts_outward":tS,
                    "receiver_periods_verified_from_counts_outward":tR,
                    "held_remote_periods_verified_from_counts_outward":tF,
                    "source_start_gaps_verified_from_counts_outward":epochsS,
                    "receiver_start_gaps_verified_from_counts_outward":epochsR,
                    "held_remote_start_gaps_verified_from_counts_outward":epochsF,
                    "near_frequency_over_source_from_periods_outward":pair_ratios,
                    "forecast_from_first_three_receiver_periods":pred}
    require(durations["source_chirp"][1]==durations["receiver_duty"][1] and
            durations["source_chirp"][0]!=durations["receiver_duty"][0],
            "Two distinct interventions do not share the central period record")
    require(arms["stationary"]["signed_signal_by_reader"]==arms["receiver_duty"]["signed_signal_by_reader"],
            "Changing detection duty secretly changed field acquisition")
    require(extrapolate(arms["source_chirp"]["source_periods_verified_from_counts_outward"]) is not None
            and extrapolate(arms["receiver_duty"]["source_periods_verified_from_counts_outward"]) is None,
            "Independent source clock cannot break the central-record degeneracy")
    return {"release":RELEASE,"level1_manifest_sha256":MANIFEST,"material_hashes":hashes,
            "source_oriented_face":SOURCE,"source_witness_seam":sides(SOURCE)[0],
            "near_detector_outward":near,"held_detector_outward":held,
            "parked_balancing_references":refs,
            "enrolled_aperture_faces":faces,"enrolled_aperture_edges":edges,
            "full_signed_pilot_as_seen_by_receivers":[list(map(str,t)) for t in pilots],
            "active_trials":arms,"field_samples":STEPS,
            "acquisition_window_start_spacing":WINDOW,
            "witness_shots_per_quadrature":SHOTS,"witness_seed":SEED,"witness_spectral_gaps":GAPS,
            "family_confidence_on_simulated_count_model":0.99,
            "clock_scope":"Separately sampled commissioned hands date local marks in booked exposure units, not seconds.",
            "source_scope":"Source-only phase-controlled integer windings on balanced replicas of enrolled wiring. No mirror, free motion or metric is installed."}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,default=ARCHIVE)
    p.add_argument("--verify",action="store_true")
    args=p.parse_args()
    out=json.dumps(report(args.archive),indent=2)+"\n"
    if args.verify:
        require(out==(HERE/"clocked-train.json").read_text(),"Changed native train receipt")
        print("Verified signed mark transfer, three independently sampled clocks and both drift spoof controls")
    else:
        print(out,end="")


if __name__=="__main__":
    main()
