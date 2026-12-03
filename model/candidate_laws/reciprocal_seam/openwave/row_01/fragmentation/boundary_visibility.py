"""Can existing terminal or journal records read an unreached released charge?"""

import argparse
import json
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP, charged_write
from .measure import HERE, LAW, hash_file


OUT = HERE / "boundary-visibility.json"
HELD = (1597173462, 1597173463)
BOOKED = (1430275750, 1430275929)


def extract(material):
    rel = "runs/level202-r3000/level202-central.json"
    source = next(p for p in (LAW / rel, LAW / "v3" / rel) if p.is_file())
    manifest = json.loads(source.read_text())
    n = manifest["buffered_owners"]
    names = ("keys.u64", "rows.u8", "neighbors.u32", "reverse.u8", "core-mask.u8")
    assert all(hash_file(material/k) == manifest["inputs_sha256"][k] for k in names)
    arrays = [np.memmap(material/k,mode="r",dtype=dt,shape=shape)
              for k,dt,shape in zip(names,("<u8","u1","<u4","u1","u1"),
                  ((n,), (n,48), (n,3), (n,3), (n,)),strict=True)]
    keys,rows,neighbors,reverse,core = arrays
    output = {}
    for label,pair in (("held",HELD),("booked",BOOKED)):
        obs = {}
        for a in pair:
            i = int(keys.searchsorted(np.uint64(a)))
            assert keys[i]==a and rows[i,47]==core[i]==1
            r = rows[i]
            edges = []
            for s,j in enumerate(neighbors[i]):
                t = int(reverse[i,s])
                z = rows[j]
                assert neighbors[j,t]==i and reverse[j,t]==s and z[47]==core[j]==1
                lrank = int(r[8+2*s])+256*int(r[9+2*s])
                rrank = int(z[8+2*t])+256*int(z[9+2*t])
                u,v = int(r[4+s]),int(z[4+t])
                assert lrank==rrank and u>>4==v>>4
                if lrank:
                    assert (u & 3,(u >> 2)&3) == ((v >> 2)&3,v & 3)
                assigned = z[22]==1 and z[23]==t
                assert assigned == (r[37+s]!=255)
                edges.append({"peer":int(keys[j]),"reciprocal_slots":[s,t],"rank":lrank,
                              "primary_bytes":[u,v],"peer_terminal_booking_into_this_observer":bool(assigned),
                              "peer_terminal_status":int(z[22])})
            obs[str(a)] = {"home_load":int(r[0]),"closed_load":int(r[1]),"paired_tag":int(r[2]),
                           "birth_slot":int(r[3]),"terminal_status":int(r[22]),"terminal_slot":int(r[23]),
                           "incoming_terminal_copies":r[37:40].tolist(),
                           "held_partner_terminal_settings_and_bits":r[45:47].tolist(),"edges":edges}
        output[label] = obs
    return {"manifest_sha256":hash_file(source),"observations":output}


def proof(evidence):
    data = evidence["observations"]
    left,right = (data["held"][str(k)] for k in HELD)
    assert [left["terminal_status"],right["terminal_status"]]==[7,3]
    assert [left["home_load"],right["home_load"]]==[0,2]
    for p,q in zip((left,right),reversed(HELD),strict=True):
        assert p["closed_load"]==1 and p["paired_tag"]==2
        assert p["incoming_terminal_copies"]==[255]*3 and p["held_partner_terminal_settings_and_bits"]==[255]*2
        assert not any(e["peer_terminal_booking_into_this_observer"] for e in p["edges"])
        birth = p["edges"][p["birth_slot"]]
        assert birth["peer"]==q and birth["rank"]==10 and birth["primary_bytes"][0]>>4==1
        assert all(e["primary_bytes"][0]>>4==0 for e in p["edges"] if e["rank"]>10)
    assert data["booked"][str(BOOKED[0])]["terminal_status"]==1

    # Contract both alternatives directly from the native strict write.
    words = charged_write(VACANT,DOUBLE)
    loc = {(WEAK_UP,WEAK_UP):0,(WEAK_UP,WEAK_DOWN):1,
           (WEAK_DOWN,WEAK_UP):2,(WEAK_DOWN,WEAK_DOWN):3}
    rho = sp.zeros(4)
    rows_by_coin = []
    for coin in (0,1):
        ray = sp.zeros(4,1)
        for (c,_,i,j),v in words.items():
            if c==coin:
                ray[loc[i,j]]=v
        row = ray*ray.H
        rows_by_coin.append(row)
        rho += row
    a,b = (sp.diag(*(int(i==k) for i in range(4))) for k in (1,2))
    conditionals = [p*rho*p/sp.trace(p*rho) for p in (a,b)]
    assert [sp.trace(p*rho) for p in (a,b)]==[sp.S.Half]*2
    assert all(sp.trace(p*row) == sp.Rational(1,4) for row in rows_by_coin for p in (a,b))
    delta = conditionals[0]-conditionals[1]
    assert delta != sp.zeros(4) and sp.trace(delta)==0
    q = sp.kronecker_product(sp.diag(0,-1),sp.eye(2))
    assert [sp.trace(q*p) for p in conditionals]==[0,-1]
    # An arbitrary complement operation has the same result, even a joint
    # adaptive measurement of all completed native records. Test a generic
    # two-state exterior slice to independently verify the factorization.
    e00,e01,e10,e11 = sp.symbols("e00 e01 e10 e11")
    f00,f01,f10,f11 = sp.symbols("f00 f01 f10 f11")
    effect=sp.Matrix([[e00,e01],[e10,e11]])
    ext=sp.Matrix([[f00,f01],[f10,f11]])
    assert sp.expand(sp.trace(sp.kronecker_product(sp.eye(4),effect) *
                              sp.kronecker_product(delta,ext)))==0
    return {"law":"Reciprocal Seam","registered_evidence":evidence,"refused_formation":HELD,"booked_control":BOOKED,
            "observer_comparisons":{
                "new_direct_charge_readings_at_first_owner_in_e":[0,-1],
                "exact_total_variation_all_native_completed_exterior_records":0,
                "native_primary_and_sealed_home_records_change":False,
                "native_terminal_aperture_on_either_original_pair_member":False},
            "scope":("Matched complementary weak branches on one authenticated terminal-refused strict formation. "
                     "A defining boundary index inferred only from those existing native records must give the "
                     "same value in the two charge placements. This does not rule out an added comparison or a "
                     "field-coupled construction; it does not deny a direct booked stock reading elsewhere.")}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--material",type=Path)
    p.add_argument("--write",action="store_true")
    a=p.parse_args()
    assert a.material or not a.write
    evidence=extract(a.material) if a.material else json.loads(OUT.read_text())["registered_evidence"]
    out=json.dumps(proof(evidence),indent=2,sort_keys=True)+"\n"
    if a.write:
        OUT.write_text(out)
    else:
        assert out==OUT.read_text()
    print("Row 1 native boundary visibility checked")


if __name__=="__main__":
    main()
