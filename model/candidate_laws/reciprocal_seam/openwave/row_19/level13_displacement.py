"""Matched terminal displacement and bidirectional work on one interior Level 13 source."""
import argparse
from collections import Counter
from fractions import Fraction as F
from functools import cache
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp

from model.experiments.joined_seam.replay import VACANT, DOUBLE
from ...thermal_probes.work.work_probe import MAX_WEIGHT, instrument, observed, step, trial
from ..row_02.common_port import strict_components
from ..row_30.cross_level import level13_rows, require
from .overlap_meter import FAIR, CORRELATED, mean
from .resting_stress.bidirectional import instrument_effects

HERE = Path(__file__).resolve().parent
V3 = HERE.parents[1]
SOURCE = V3 / "thermal_probes/material/level13-source.json"
OUT = HERE / "level13-displacement.json"
WORDS = ("00", "01", "10", "11")


def history_in_arm(reader, spec, word):
    """Overlay only the authenticated initial, changed contact and release words."""
    arm = spec["arms"][word]
    initials = dict(zip(spec["source_sites"], spec["arm_inputs"][word], strict=True))
    changed = {}
    for event in arm["changed_contacts"]:
        a, b = event["sites"]
        q, p, status = event["arm"]
        changed[a, b] = q + 4*p + 16*status
        changed[b, a] = p + 4*q + 16*status
    @cache
    def records(owner):
        peers, old = reader(owner)
        row = old.copy()
        row[0] = initials.get(owner, int(old[0]))
        row[1] = arm["terminal_changes"].get(str(owner), [0, int(old[1])])[1]
        for slot, peer in enumerate(peers):
            row[4 + slot] = changed.get((owner, peer), int(old[4 + slot]))
        return peers, row
    return observed(records)


def summaries(values):
    first, second = (mean(values, weights) for weights in (FAIR, CORRELATED))
    return {"by_word":list(map(str, values)), "fair_mean":str(first),
            "three_quarters_mean":str(second), "connected_change":str(second-first)}


def possible_local_contrasts(reader, spec, histories):
    """An exhaustive support check for additive functions of a single site or enrolled seam."""
    changed_sites = sorted({int(owner) for arm in spec["arms"].values() for owner in arm["terminal_changes"]})
    changed_services = {tuple(event["sites"]) for arm in spec["arms"].values() for event in arm["changed_contacts"]}
    terminal_edges = {tuple(sorted((owner,int(peer)))) for owner in changed_sites
                      for _,peer,_,_,_ in histories["11"](owner)[2]}
    def mixed(values):
        return Counter((values[0],values[3])) != Counter((values[1],values[2]))
    sites = {}
    for owner in changed_sites:
        values = [histories[w](owner)[1] for w in WORDS]
        if mixed(values):
            sites[str(owner)] = values
    releases, services = {}, {}
    for a,b in sorted(terminal_edges):
        values = [tuple(histories[w](o)[1] for o in (a,b)) for w in WORDS]
        if mixed(values):
            releases[f"{a}-{b}"] = values
    for a,b in sorted(changed_services):
        peers, archived = reader(a)
        slot = peers.index(b)
        old = int(archived[4+slot])
        values = []
        for word in WORDS:
            values.append(next((tuple(event["arm"]) for event in spec["arms"][word]["changed_contacts"]
                                if event["sites"]==[a,b]),(old&3,(old>>2)&3,old>>4)))
        if mixed(values):
            services[f"{a}-{b}"] = values
    return {"terminal_sites_potentially_affected":changed_sites,
            "incident_enrolled_terminal_edges_checked":len(terminal_edges),
            "changed_primary_contact_sites_checked":len(changed_services),
            "terminal_one_site_able_to_report_connected_change":sites,
            "terminal_enrolled_pair_able_to_report_connected_change":releases,
            "primary_service_able_to_report_connected_change":services,
            "scope":"Applies to sums of an arbitrary fixed function of each named terminal sharp site, each enrolled terminal pair, or each named primary pair reading. Identical readings outside the exact changed set contribute zero."}


def outward(history, moving, destination, held):
    """Move the stock one enrolled seam away from its partner and measure both directions."""
    nodes = (moving, destination)
    local = tuple(history(o)[1] for o in nodes)
    energy = instrument(history, nodes)
    bonds = sorted({tuple(sorted((o,peer))) for o in nodes for _,peer,_,_,_ in history(o)[2]})
    require(tuple(sorted((held,moving))) in bonds and tuple(sorted((held,destination))) not in bonds,
            "Move does not separate the two sites by two enrolled links")
    before = {o:history(o)[1] for edge in bonds for o in edge}
    after = {**before, moving:local[1], destination:local[0]}
    boundary = []
    for a, b in bonds:
        gone = int({before[a], before[b]} == {0,2})
        appeared = int({after[a], after[b]} == {0,2})
        boundary.append([a,b,gone,appeared])
    result = {}
    for model in ("site", "bond"):
        reserve = MAX_WEIGHT//2
        swapped, opened = step(local, reserve, "swap", energy, model)
        restored, closed = step(swapped, opened, "swap", energy, model)
        require(swapped == tuple(reversed(local)) and restored == local and closed == reserve,
                "Stroke did not complete and reverse")
        gain = F(opened-reserve,2)
        if model == "bond":
            require(2 * gain == sum(start-end for _,_,start,end in boundary),
                    "Boundary account disagrees with the independent weight")
        # Apply the same outward command to calibrating vacancy/double inputs
        # in the intact outside environment, in both orientations.
        calibration = []
        for loads in ((0,2),(2,0)):
            final, w = step(loads, reserve, "swap", energy, model)
            require(final == tuple(reversed(loads)) and step(final,w,"swap",energy,model) == (loads,reserve),
                    "Ordinary control was clipped")
            calibration.append(str(F(w-reserve,2)))
        result[model] = {"outward_weight_gain_gaps":str(gain),"inward_weight_gain_gaps":str(-gain),
                         "vacancy_double_controls_gaps":calibration}
    return {"moving_station":moving,"destination":destination,"station_held":held,
            "outward_loads":list(local),"return_loads":list(reversed(local)),
            "terminal_separation_in_enrolled_links":[1,2,1],
            "incident_bonds_and_extreme_flags_before_after":boundary, **result}


def assay(folder):
    spec = json.loads(SOURCE.read_bytes())
    a, b = spec["meter_sites"]
    identity = V3.parent / "reciprocal_seam_history/coupled_v2/level13-material-identity.json"
    reader, used = level13_rows(folder,folder/"manifest.json",identity)
    histories = {w:history_in_arm(reader,spec,w) for w in WORDS}
    routes = {moving:[peer for _,peer,_,_,_ in histories["11"](moving)[2] if peer != held]
              for moving,held in ((a,b),(b,a))}
    records = {}
    terminal = {}
    receipts = {}
    forward = []
    for word, history in histories.items():
        terminal[word] = [history(o)[1] for o in (a,b)]
        receipts[word] = []
        for moving, held in ((a,b),(b,a)):
            service = next(s for s in history(moving)[2] if s[1] == held)
            require(service[4] == 0 and service[2:4] == tuple(
                history(o)[1] for o in (moving,held)), "Mixed contact disagrees with release")
            receipts[word].append(list(service))
        require(terminal[word] == list(map(int, word)), "Four preparations failed")
        records[word] = [outward(history,moving,peer,held) for moving,held in ((a,b),(b,a))
                         for peer in routes[moving]]
    joint_factors, births = [], []
    for owner in (a,b):
        events = [s for s in histories["11"](owner)[2] if s[4]==1]
        require(len(events)==1, "Weak stock has no unique formation")
        rank, peer, own, other, _ = events[0]
        births.append(peer)
        order = [DOUBLE if q==2 else VACANT for q in (own,other)]
        pieces = strict_components(*order).values()
        rho = sum((v*v.H for v in pieces), sp.zeros(4))
        joint_factors.append(sp.Matrix(2,2,lambda i,j:sum(rho[2*i+k,2*j+k] for k in range(2))))
        sites = [owner,peer] if own==0 else [peer,owner]
        scale = instrument(histories["11"], sites, rank=rank)
        forward.append({"pair_in_vacancy_double_order":sites,"native_rank":rank,
                        **{model:trial((0,2),["repair"],scale,model,initial=0) for model in ("site","bond")}})
    require(len(set([a,b,*births]))==4 and max(x["native_rank"] for x in forward)<receipts["11"][0][0],
            "Independent births do not precede the quiet work appointment")
    joint = sp.kronecker_product(*joint_factors)
    require(joint==sp.eye(4)/4,"Unexpected regional weak state")
    rates = instrument_effects(joint)
    strokes = {}
    for index,route in enumerate(records["11"]):
        key = f'{route["moving_station"]}-{route["destination"]}'
        strokes[key] = {model:summaries([F(records[w][index][model]["outward_weight_gain_gaps"]) for w in WORDS])
                        for model in ("site","bond")}
    source_keys = ("source_sites","arm_inputs","meter_sites","baseline_input","identity_manifest_sha256",
                   "used_shards_sha256","arms")
    source_hash = sha256(json.dumps({k:spec[k] for k in source_keys},sort_keys=True).encode()).hexdigest()
    return {"law":spec["law"],"level":13,"full_sphere_observers":20*4**13,
            "selected_sharp_source_fields_sha256":source_hash, "shard_sha256":used,
            "meter": [a,b],"source_bits_and_controls":spec["arm_inputs"],"source_sites":spec["source_sites"],
            "terminal_loads":terminal,"quiet_reciprocal_contacts":receipts,"ordinary_formation_controls":forward,
            "empty_weight_gain_probability":summaries([value[0] for value in rates]),
            "full_weight_loss_probability":summaries([value[1] for value in rates]),
            "outward_stroke_gaps":strokes,"all_supported_strokes":records,
            "complete_sharp_local_support":possible_local_contrasts(reader,spec,histories),
            "proper_volumes":None,"pressure":None,
            "scope":"One post-settlement apparatus on four matched Level 13 material releases. Its source and support stocks are specified. Reversible stock relocations preserve the wiring and all native appointments. An independent change in mechanical proper volume and a corresponding equilibrium pressure remain unmeasured."}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("cache",type=Path,help="Authenticated Level 13 manifest and shard zero")
    cli.add_argument("--verify",action="store_true")
    args = cli.parse_args()
    result = assay(args.cache)
    if args.verify:
        require(json.loads(json.dumps(result)) == json.loads(OUT.read_bytes()),"Level 13 displacement differs")
        print("Verified four native preparations, both work directions and all incident bonds")
    else:
        print(json.dumps(result,indent=2,allow_nan=False))
