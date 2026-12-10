"""Run face-echo gates only on signed endpoint reports delivered to two named hosts."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from . import measure as calibration

HERE = Path(__file__).resolve().parent


def reporters(chart, host, face, receipts, alternate):
    """Give each seam its own endpoint pointer, orientation and a path to the host."""
    col = chart.C[:,face].toarray().ravel()
    ports = []
    for s in np.flatnonzero(col):
        # Select the endpoint whose own outward read has the wanted boundary sign.
        low = col[s] > 0
        owner = int(chart.seam_a[s] if low != alternate else chart.seam_b[s])
        slots, seams, orientations = chart.outward(owner)
        index = int(np.flatnonzero(seams==s)[0])
        sign = int(orientations[index])
        peer = int(chart.peers[owner, slots[index]])
        # Replay the original supplier slots backwards from this host to the
        # reporter's archived home witness. Version uses the high twelve bits.
        reverse_path = [host]
        while reverse_path[-1] != owner:
            at = reverse_path[-1]
            word = int(receipts[at,owner])
            supplier = word & 3
            assert word != 65535 and supplier < 3 and chart.enrolled[at,supplier]
            peer_on_route = int(chart.peers[at,supplier])
            assert (int(receipts[peer_on_route,owner]) >> 4) + 1 == word >> 4
            reverse_path.append(peer_on_route)
        path = reverse_path[::-1]
        assert len(path)-1 == int(receipts[host,owner]) >> 4
        ports.append({"seam":int(s),"owner":owner,"slot":int(slots[index]),"other_endpoint":peer,
                      "owner_outward_sign":sign,"boundary_orientation":int(col[s])*sign,"relay_path":path})
    return ports


def trial(chart, stepper, panel, emitter, target, *, start, sign, wait=0, reply=True, lost=False, save=False):
    # Every pulse uses an active and a no-reply copy with the same previous field.
    e = np.zeros((chart.S,2))
    b = np.zeros((chart.F,2))
    host_faces = (emitter,target)
    # The direct native readings are checked after the trial, and never enter a gate.
    truth = [b.copy()]
    local = {f:np.zeros(2) for f in host_faces}
    drives = defaultdict(lambda:np.zeros(2))
    packets = defaultdict(list)
    inbox = defaultdict(dict)
    trace = []
    propagated = 0
    max_residual = 0.0
    reb = {f:{} for f in host_faces}
    remote_read = fired = home_read = None
    remote_stamp = home_stamp = None
    for t in range(40):
        # A fresh packet advances one enrolled edge per comparison, with zero-hop
        # reporters delivering locally. Each route is checked against native receipts.
        for f,n,k,pos,value in packets.pop(t,[]):
            path = panel[f]["ports"][k]["relay_path"]
            if pos+1 < len(path):
                packets[t+1].append((f,n,k,pos+1,value))
                propagated += 1
            else:
                inbox[f,n][k] = value
        for f in host_faces:
            n = t-panel[f]["latency"]
            if n<1 or len(inbox[f,n])!=len(panel[f]["ports"]):
                continue
            if n>1 and n-1 not in reb[f]:
                continue
            # The local drive log contains only pulses actually applied to this face.
            signed = sum(inbox[f,n][k] * p["boundary_orientation"] for k,p in enumerate(panel[f]["ports"]))
            local[f] = local[f]+drives[f,n]-(stepper.h/stepper.area[f])*signed
            reb[f][n] = local[f].copy()
            if f==target and remote_read is None and n>start and sign*local[f][0]>=float(calibration.FLOOR):
                remote_stamp,remote_read = n,t
            if f==emitter and fired is not None and n>fired and home_read is None:
                if sign*(local[f][0]-local[f][1])>=float(calibration.FLOOR):
                    home_stamp,home_read = n,t
        if t==start:
            b[emitter] += sign
            drives[emitter,t+1] += sign
        if reply and remote_read is not None and fired is None and t==remote_read+wait:
            b[target,0] += sign
            drives[target,t+1][0] += sign
            fired = t
        if home_read is not None:
            break
        for f in host_faces:
            sample=[]
            for k,p in enumerate(panel[f]["ports"]):
                # Both owners can corroborate one value with opposite outward signs.
                val = e[p["seam"]].copy()*p["owner_outward_sign"]
                other = p["other_endpoint"]
                ss,js,ori = chart.outward(other)
                other_sign = int(ori[np.flatnonzero(js==p["seam"])[0]])
                np.testing.assert_array_equal(other_sign*e[p["seam"]],-val)
                sample.append([float(x) for x in val])
                if not (lost and f==target and k==0):
                    packets[t+1].append((f,t+1,k,0,val))
            if save:
                trace.append({"stamp":t+1,"face":f,"outward_active_and_parked":sample})
        stepper.step(e,b)
        truth.append(b.copy())
    for f in host_faces:
        for n, val in reb[f].items():
            err = max(abs(truth[n][f]-val))
            max_residual = max(err,max_residual)
            assert err < 1e-12
    return {"launch":start,"sign":sign,"wait":wait,"reply_enabled":reply,
            "withheld_one_target_reporter":lost,"remote_field_stamp":remote_stamp,"remote_host_read":remote_read,
            "reply_at":fired,"home_echo_field_stamp":home_stamp,"home_host_read":home_read,
            "max_register_crosscheck_error_less_than_1e_minus_12":bool(max_residual<1e-12),
            "packet_edge_deliveries":propagated,"outward_samples":trace}


def decode_receipt(branch, emitter, target):
    """Decode the stored primary receipt without a field register, updater or adjacency."""
    record = branch["trials"][0]
    stamps = {f: [r for r in record["outward_samples"] if r["face"]==f]
              for f in (target,emitter)}
    faces = branch["faces"]
    sign, start = record["sign"], record["launch"]
    returned = {}
    remote_host = None
    for f in (target,emitter):
        geometry = faces[str(f)]
        area_sixths = geometry["area_sixths"]
        orientations = [p["boundary_orientation"] for p in geometry["ports"]]
        travel = max(len(p["relay_path"])-1 for p in geometry["ports"])
        active = blank = 0.0
        for n, row in enumerate(stamps[f], start=1):
            assert row["stamp"]==n
            samples = row["outward_active_and_parked"]
            assert len(samples)==len(orientations)
            if f==emitter and n==start+1:
                active += sign
                blank += sign
            active -= (2/area_sixths)*sum(o*v[0] for o,v in zip(orientations,samples))
            blank -= (2/area_sixths)*sum(o*v[1] for o,v in zip(orientations,samples))
            # The remote's own later reply cannot affect its first trigger.
            if f==target and n>start and sign*active>=float(calibration.FLOOR):
                remote_host = n+travel
                returned["remote"] = [n,remote_host]
                break
            if f==emitter and n>remote_host+record["wait"] and sign*(active-blank)>=float(calibration.FLOOR):
                returned["home"] = [n,n+travel]
                break
    assert returned["remote"] == [record["remote_field_stamp"],record["remote_host_read"]]
    assert returned["home"] == [record["home_echo_field_stamp"],record["home_host_read"]]
    return returned


def acquire(ldc):
    folder = ldc/"science/sphere_light"
    sys.path.insert(0,str(folder))
    import chart as charts
    import light

    book = json.loads((HERE/"readings.json").read_text())["face_distance_ruler"]
    w = charts.load_wiring(subprocess.check_output(["node",str(folder/"export_wiring.mjs"),"1"]))
    chart = charts.build(w)
    archive = calibration.mounts.RER/calibration.mounts.archives.RUNS/f"level1-seed{calibration.mounts.SEED}.npz"
    with np.load(archive,allow_pickle=False) as data:
        distances = data["first_receipts"].astype(int)
        np.testing.assert_array_equal(w["peers"],data["neighbors"])
    stepper = light.Stepper(chart)
    witness = book["held_radar_replays"][0]
    emitter,target = witness["from_face"], witness["to_face"]
    branches = []
    for alternate in (False,True):
        panel = {}
        for f in (emitter,target):
            host = book["owner_for_each_face"][f]
            ports = reporters(chart,host,f,distances,alternate)
            panel[f] = {"host":host,"ports":ports,"area_sixths":int(chart.area6[f]),
                        "latency":max(len(p["relay_path"])-1 for p in ports)}
        cases = []
        for sign,wait,reply,lost in ((1,0,True,False),(-1,3,True,False),(1,0,False,False),(1,0,True,True)):
            read = trial(chart,stepper,panel,emitter,target,start=3,sign=sign,wait=wait,
                         reply=reply,lost=lost,save=not alternate and reply and not lost and sign==1)
            d = book["all_corrected_radar_distances"][emitter][target]
            expected = 2*(1+d)+panel[emitter]["latency"]+panel[target]["latency"]+wait
            if reply and not lost:
                assert read["home_host_read"]-read["launch"]==expected
                duration = read["home_host_read"]-read["launch"]
                read["corrected_range"] = (duration-panel[emitter]["latency"]-panel[target]["latency"]-wait-2)//2
                assert read["corrected_range"]==d
            else:
                assert read["home_host_read"] is None
            if lost:
                assert read["remote_host_read"] is None
            cases.append(read)
        branches.append({"opposite_endpoints_report":alternate,"faces":{str(k):v for k,v in panel.items()},"trials":cases})
    audit = decode_receipt(branches[0],emitter,target)
    return {"raw_report_decode_field_stamp_and_host_tick":audit,
            "release":"20261203-electric-seams-v1","level":1,"seed":calibration.mounts.SEED,
            "archive_sha256":hashlib.sha256(archive.read_bytes()).hexdigest(),
            "event_semantics":"comparison t reads the outgoing seam components, advancing the face sample at stamp t+1; reports then traverse one enrolled gateway per comparison",
            "branches":branches}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ldc",type=Path,default=calibration.mounts.RER.parent/"large-defect-collider")
    p.add_argument("--write",action="store_true")
    args=p.parse_args()
    out=acquire(args.ldc.resolve())
    dst=HERE/"boundary.json"
    if args.write:
        dst.write_text(json.dumps(out,indent=2)+"\n")
    elif out!=json.loads(dst.read_text()):
        raise ValueError("Boundary replay differs")
    for item in out["branches"]:
        print([(f,v["latency"]) for f,v in item["faces"].items()],
             [(v["remote_host_read"],v["home_host_read"],v.get("corrected_range")) for v in item["trials"]])


if __name__=="__main__":
    main()
