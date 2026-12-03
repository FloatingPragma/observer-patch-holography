"""Reconstruct a single calorimetric capture from its observer's receipts."""

import argparse
from hashlib import sha256
from itertools import permutations
import json
from math import hypot, sqrt
from pathlib import Path

import numpy as np

from .impulse_shell_bench import OUT as GUIDE, meter_calibration, overlap, read_line, sq


OUT = Path(__file__).with_name("mass-capture-event.json")


def reconstruct(delivery):
    """Use one tag's sealed receipts, not the generator of the experiment."""
    inbox = {}
    for row in delivery:
        k = row["kind"]
        if k in inbox and inbox[k] != row:
            return {"status":"conflicting copies"}
        inbox[k] = row
    wanted = ("ready","capture","recoil","energy")
    if any(k not in inbox for k in wanted):
        return {"status":"missing comparison"}
    a,b,c,d = [inbox[k] for k in wanted]
    if len({r["tag"] for r in (a,b,c,d)})!=1:
        return {"status":"different tags"}
    if not all(x["local_commit"]+1==y["local_commit"] for x,y in zip((a,b,c),(b,c,d))):
        return {"status":"unverified event order"}
    if b["hits"]!=1 or b["unaccounted_channel_flag"]:
        return {"status":"capture not closed"}
    initial,final,work = [x["phase_energy_interval"] for x in (a["empty_catcher"],d["loaded_catcher"],d["brake_energy_store"])]
    q = c["reference_pointer"]["impulse_interval_on_reference"]
    p2 = sq(q)
    rise = [final[0]-initial[2],final[1]-initial[1],final[2]-initial[0]]
    energy = [x+y for x,y in zip(rise,work,strict=True)]
    # The brake calorimeter and the recoil meter never estimate each other.
    # This redundant check tests the loaded catcher's motion ledger.
    def brake(rest,p_squared):
        return p_squared/(sqrt(rest**2+p_squared)+rest)
    brake_prediction = [brake(final[2],p2[0]),brake(final[0],p2[1])]
    if not overlap(brake_prediction,work):
        return {"status":"brake ledger inconsistent"}
    mass_square = [energy[0]**2-p2[1],energy[1]**2-q[1]**2,energy[2]**2-p2[0]]
    if min(energy)<=0 or min(mass_square)<=0:
        return {"status":"positive rest energy not resolved"}
    return {"status":"mass resolved on commissioned bench","internal_energy_rise":rise,
            "brake_energy_predicted_from_independent_recoil":brake_prediction,
            "incident_energy":energy,"signed_recoil":q,
            "mass_interval_at_c_equals_one":[sqrt(x) for x in mass_square]}


def capture(tag,rest,p,read_impulse,rng):
    # Declared relativistic capture, followed by closed braking into the
    # recorded energy store. These parameters generate the bench only.
    empty = 4.
    incident = hypot(rest,p)
    caught = sqrt((empty+incident)**2-p**2)
    brake = empty+incident-caught
    rows = [
        {"kind":"ready","local_commit":0,"tag":tag,"empty_catcher":read_line(empty,rng)},
        {"kind":"capture","local_commit":1,"tag":tag,"hits":1,"unaccounted_channel_flag":False},
        {"kind":"recoil","local_commit":2,"tag":tag,"reference_pointer":read_impulse(p)},
        {"kind":"energy","local_commit":3,"tag":tag,"loaded_catcher":read_line(caught,rng),
         "brake_energy_store":read_line(brake,rng)},
    ]
    outcome = reconstruct(rows)
    assert outcome["status"]=="mass resolved on commissioned bench"
    assert overlap(outcome["mass_interval_at_c_equals_one"],[rest,rest])
    for order in permutations(rows):
        assert reconstruct((*order,rows[-1])) == outcome
    assert reconstruct(rows[:2]+rows[3:])["status"]=="missing comparison"
    assert reconstruct(rows[:1]+[{**rows[1],"unaccounted_channel_flag":True}]+rows[2:])["status"]=="capture not closed"
    assert reconstruct(rows[:2]+[{**rows[2],"tag":"different-source"}]+rows[3:])["status"]=="different tags"
    return {"copies_of_observer_records":rows,"observer_mass_comparison":outcome,
            "reorderings_with_one_duplicate_checked":24,"negative_controls":["missing recoil","unaccounted output","different tag"]}


def run():
    rng=np.random.default_rng(202612032254)
    read_impulse,cal=meter_calibration(rng)
    source_rest=1.3
    a=capture("capture-A",source_rest,.95,read_impulse,rng)
    b=capture("withheld-capture-B",source_rest,-1.55,read_impulse,rng)
    G=a["observer_mass_comparison"]["mass_interval_at_c_equals_one"]
    second=b["observer_mass_comparison"]
    p2=sq(second["signed_recoil"])
    forecast=[sqrt(G[0]**2+p2[0]),sqrt(G[2]**2+p2[1])]
    assert overlap(forecast,second["incident_energy"])
    raw=GUIDE.read_bytes()
    guide=json.loads(raw)
    old=guide["panels"][0]["sharp_tag_on_closed_guide_with_parked_colour"]["single_mobile_weak_tag"]["6"]
    return {"scope":"Commissioned calorimetric capture with c=hbar=1 and a supplied inertial local clock and momentum standard. Not an archived v3 capture or a Standard Model assignment.",
            "actuator_calibration":cal,"one_capture":a,"held_repeat_with_opposite_incident_momentum":b,
            "held_incident_energy_prediction_from_first_mass_and_new_recoil":forecast,
            "generation_rest_mass_disclosed_after_reconstruction":source_rest,
            "nearest_level13_comparison":{"raw_input_sha256":sha256(raw).hexdigest(),
                 "matched_colour_referenced_guide_energy":old["target_energy_above_same_colour_reference"],
                 "guide_stopping_actuator_recoil":old["impulse_meter"]["impulse_interval_on_reference"],
                 "status":"mass not identified",
                 "missing":"A closed capture in an inertial chart with all energy accounted for and the recipient's physical recoil in that chart. The guide impulse is not that measurement."}}


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--verify",action="store_true")
    verify=ap.parse_args().verify
    raw=json.dumps(run(),indent=2,allow_nan=False)+"\n"
    if verify:
        assert raw==OUT.read_text()
        print("Verified observer capture, independent brake ledger, held prediction and refusal controls.")
    else:
        OUT.write_text(raw)
