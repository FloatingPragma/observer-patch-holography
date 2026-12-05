"""Check the passive signed field, without relay, at both held Level 1 owners."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path

import numpy as np

from .......electric import CHARGE_THIRDS, ElectricField
from ....native.clocked_train import MANIFEST
from .....volume_readout.level13_field_signal.aperture import (
    ARCHIVE, LAYOUTS, RELEASE, component, edge, native_graph,
)
from .....volume_readout.level13_field_signal.named_signal import (
    independent_impulse, prepare, require, wind,
)


HERE = Path(__file__).resolve().parent
EMITTER, RECEIVER = 8, 1
CAP = 16


def aperture(archive):
    root = archive / "level1"
    raw = (root / "manifest.json").read_bytes()
    require(sha256(raw).hexdigest() == MANIFEST, "Different Level 1 release")
    j = json.loads(raw)
    require(j["release"] == RELEASE and j["closure_certified"] is True and j["owners"] == 80,
            "Need the complete electric Level 1 sphere")
    mats = {}
    digests = {}
    for name,(kind,n) in LAYOUTS.items():
        b = (root/"material"/name).read_bytes()
        record = j["files"][f"level1/material/{name}"]
        digest = sha256(b).hexdigest()
        require(len(b) == record["bytes"] and record["sha256"] == digest,
                f"Input hash mismatch at {name}")
        mats[name] = np.frombuffer(b,dtype=kind).reshape(80,n)
        digests[name] = digest

    def row(a):
        return tuple(tuple(map(int,mats[name][a])) for name in LAYOUTS)

    face,lookup,missing,adj = native_graph(row)
    every_face = sorted({face(o,k) for o in range(80) for k in range(3)})
    every_edge = sorted({edge(o,b) for o in range(80) for b in row(o)[0]})
    closed = [f for f in every_face if not missing(f)]
    src, = [f for f in closed if EMITTER in f]
    dst, = [f for f in closed if RECEIVER in f]
    src_comp = component(src,adj,lambda f: not missing(f))
    dst_comp = component(dst,adj,lambda f: not missing(f))
    source_edges = {edge(a,b) for f in src_comp for a,b in pairwise((*f,f[0]))}
    receivers = [(RECEIVER,b) for b in sorted(row(RECEIVER)[0])]
    require(all(edge(*e) not in source_edges for e in receivers),
            "The complete recorded face component reaches a receiver seam")

    one_booking = []
    for e in every_edge:
        if lookup(*e)[1]:
            continue
        new_comp = component(src,adj,lambda f: missing(f)<={e})
        target_faces = [(d,f) for f,d in new_comp.items() if RECEIVER in f]
        if target_faces:
            one_booking.append((min(target_faces)[0],e,len(new_comp)))
    require(one_booking and len(src_comp)==17 and len(dst_comp)==1,
            "Current wiring changed the scope of the archived control")
    added = min(one_booking)[1]
    require(added==(2,3), "Expected the registered positive edge control")
    pivot = src.index(EMITTER)
    rotated = src[pivot:]+src[:pivot]
    live = [rotated,*[f for f in closed if f!=src]]
    rebooked = [rotated,*[f for f in every_face if f!=src and missing(f)<={added}]]
    return (live, rebooked, sorted(e for e in every_edge if lookup(*e)[1]), added,
            receivers, tuple(src_comp), tuple(dst_comp), one_booking, digests)


def compare(faces,edges,e0,stocks,receivers,free=True):
    fields = [ElectricField(edges,e0,faces=faces) for _ in range(3)]
    wind(fields[1],stocks,faces[0],1)
    wind(fields[2],stocks,faces[0],-1)
    div = {a:CHARGE_THIRDS[s] for a,s in stocks.items()}
    source_check = (4,7)    # One oriented side of the emitter's enrolled face.
    require(any(set(source_check) == {a,b} for a,b in pairwise((*faces[0],faces[0][0]))),
            "Positive source-monitor seam is not on the launch face")
    kinds = [source_check,*receivers]
    seq = [[] for _ in kinds]
    for _ in range(CAP+1):
        require(all(dict(f.divergence()) == div for f in fields), "Lost balance")
        for e,stream in zip(kinds,seq,strict=True):
            values = [f.read(*e) for f in fields]
            require(all(v==-f.read(*e[::-1]) for f,v in zip(fields,values,strict=True)),
                    "Unpaired signed comparison")
            b,p,m=values
            require(p-b==-(m-b),"Polarity does not reverse")
            stream.append(str(p-b))
        if free:
            for f in fields:
                f.step(Q(1,3))
    require(any(Q(x) for x in seq[0]), "Source monitor cannot detect the winding")
    orient = {(a,b):i for i,(a,b) in enumerate(edges)}
    supports = [dict((edge(a,b),1 if a<b else -1)
                     for a,b in pairwise((*f,f[0]))) for f in faces]
    inc = [[r.get(e,0) for r in supports] for e in edges]
    oracle = list(independent_impulse(inc,0))
    require(len(oracle) == CAP+1,"Independent impulse covers a different window")
    for (a,b), observed in zip(kinds,seq,strict=True):
        direction = 1 if a<b else -1
        first = orient[edge(a,b)]
        expected = [(v if free else oracle[0])[first]*direction for v in oracle]
        require(list(map(Q,observed)) == expected,"Incidence recurrence mismatch")
    return seq


def report(archive):
    live, rebooked, edges, added, receivers, src, dst, choices, hashes = aperture(archive)
    baseline, stocks, references = prepare(live,edges,0)
    e0 = {e:baseline.read(*e) for e in edges}
    a = compare(live,edges,e0,stocks,receivers)
    new_edges = sorted(set(edges)|{added})
    b = compare(rebooked,new_edges,e0,stocks,receivers)
    c = compare(rebooked,new_edges,e0,stocks,receivers,free=False)
    require(not any(Q(x) for z in a[1:]+c[1:] for x in z),
            "Unexpected receiver response in a null control")
    first = [(k, n, v) for k,z in enumerate(b[1:]) for n,v in enumerate(z) if Q(v)]
    require(first and min(x[1] for x in first) == 2, "Held positive response changed")
    return {"release":RELEASE,"manifest_sha256":MANIFEST,"material_table_sha256":hashes,
            "source_owner":EMITTER,"receiver_owner":RECEIVER,"outward_receiver_seams":receivers,
            "source_connected_closed_faces":len(src),"receiver_connected_closed_faces":len(dst),
            "receiver_edges_in_source_face_component":0,
            "native_launch_face":live[0],
            "balanced_charge_witnesses":references,"held_arm_record_keys":[[8,2],[1,6]],
            "signed_monitor_at":[[4,7],*receivers],
            "independent_signed_seam_comparisons_checked":3*(CAP+1)*(1+len(receivers)),
            "active_archived_face_reads":a,"newly_booked_face_reads":b,"rebooked_but_free_curl_off_reads":c,
            "rebooked_received_first_contrasts":[{"seam":receivers[k],"appointment":n,"contrast_in_thirds_e":v}
                                                for k,n,v in first if n==2],
            "single_enrollment_positive_controls_distance_edge_face_count":sorted(choices),
            "chosen_extra_enrollment":added,
            "scope":"The new controlled winding and curl replay inherits archive wiring, not its primary preparation or clock. "
                    "Arms are indexed by independent field appointments, not either journal version or proper duration."}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path,default=ARCHIVE)
    p.add_argument("--verify",action="store_true")
    a=p.parse_args()
    r=json.dumps(report(a.archive),indent=2,sort_keys=True)+"\n"
    if a.verify:
        require(r==(HERE/"field-arm.json").read_text(),"Changed field discriminator")
        print("Verified named Level 1 passive field null and minimally rebooked positive control")
    else:
        print(r,end="")


if __name__=="__main__":
    main()
