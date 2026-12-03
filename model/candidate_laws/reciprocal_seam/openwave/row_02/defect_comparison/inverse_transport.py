"""Trace sixteen named weak readings through their original birth partners and booked routes."""
import argparse
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import DOUBLE, VACANT
from ....coupled.spin_test.native import NUMERIC_OFFSET, PROBABILITIES, SPIN_SHAPE
from ....experiments.neutral_current.native_preparation import build_table, TABLE_HASH
from ....particles.charge_shape_panel import PUBLIC, SHA
from ..common_port import strict_components
from ..herald import single_pair_laws, require
from .catalogue import fetch_checked, sha256
from .recoil_readiness import run as ordinary_history


HERE = Path(__file__).resolve().parent
OUTPUT = HERE / "inverse-transport.json"
REPEATS = 256
SEED = 2026120316


def correlated_laws(order):
    formed = strict_components(*order)
    native = sum((v*v.H for v in formed.values()), sp.zeros(4))
    minus = sp.Matrix([0,1,-1,0])/sp.sqrt(2)
    require(native == minus*minus.H, "Published strict write failed the singlet contraction")
    z = sp.diag(1,-1)
    x = sp.Matrix([[0,1],[1,0]])
    # Joint ZZ and XX parity projectors commute, even though the single-site
    # Pauli measurements require separate copies. Their common opposite
    # eigenspace identifies one correlated two-stock code.
    project_z = (sp.eye(4)-sp.kronecker_product(z,z))/2
    project_x = (sp.eye(4)-sp.kronecker_product(x,x))/2
    require(project_z*project_x == project_x*project_z == native and native.rank() == 1,
            "Two-axis inverse fails to identify the registered two-stock singlet")
    # 1 - Psing ≤ (1-Pz) + (1-Px) as operators.
    require(sp.eye(4)-project_z-project_x+native == (sp.eye(4)-project_z)*(sp.eye(4)-project_x)
            and (sp.eye(4)-project_z-project_x+native).is_positive_semidefinite,
            "Two-axis finite fidelity bound failed")
    def correlation(rho, axis):
        return sp.trace(rho*sp.kronecker_product(axis,axis))
    states = (native, sp.eye(4)/4, sp.diag(*native.diagonal()))
    labels = ("native_formed_pair", "independent_single_stock_product", "Z_dephased_formed_pair")
    exact = {}
    for name, rho in zip(labels, states, strict=True):
        for k in (x,z):
            require(sp.trace(rho*sp.kronecker_product(k,sp.eye(2))) == 0 and
                    sp.trace(rho*sp.kronecker_product(sp.eye(2),k)) == 0, "One-site marginal changed")
        exact[name] = {"Z": int(correlation(rho,z)), "X": int(correlation(rho,x))}
    pair = single_pair_laws(order)
    require(sum(pair["formed"].diagonal()) == 0 and sum(pair["product_of_marginals"].diagonal()) == sp.S.Half,
            "Original partner herald control differs")
    return exact


def read_native_receipts(cache, board, wanted):
    name = board+"-receipts.csv.gz"
    source = json.loads((cache/"catalogue.json").read_bytes())["files"][name]
    path = fetch_checked(cache/name,source["url"],source["sha256"])
    hits = {}
    with gzip.open(path,"rt") as f:
        for row in csv.DictReader(f):
            key = int(row["component_id"]), int(row["source_offset"])
            if key in wanted:
                require(key not in hits, "Ambiguous booking")
                hits[key] = row
    require(set(hits) == wanted,"The named route is absent from the signed receipt ledger")
    return hits


def quota(draws):
    return np.bincount(draws, minlength=4).tolist()


def sample_joint(prob_same, seed):
    # Each bit is separately fair. One RNG read assigns the active bit, the
    # second specifies whether the held partner agrees. Retain all outcomes.
    rng = np.random.default_rng(np.random.SeedSequence(seed))
    active = rng.integers(0,2,REPEATS)
    equal = rng.random(REPEATS) < prob_same
    held = np.where(equal,active,1-active)
    return quota(active+2*held)


def run(cache13, cache202, table):
    archive = fetch_checked(cache13/"property-measurements.json",PUBLIC,SHA)
    bookings = json.loads(archive.read_bytes())["measurements"]["charge_panel"]["bookings"]
    route = ordinary_history(cache13,cache202)
    sites = {(r["board"],r["component_id"]): r for r in route["sources"]}
    receipts = {board:read_native_receipts(cache, board, {
        (b["component_id"],b["source_offset"]) for b in bookings if b["board"] == board})
        for board, cache in (("l13",cache13),("l202",cache202))}
    require(sha256(table) == TABLE_HASH, "Different native detector compiler table")
    tensor = np.frombuffer(table.read_bytes(),"<f8",offset=NUMERIC_OFFSET+8*PROBABILITIES).reshape(SPIN_SHAPE)
    exact = {sign:correlated_laws((DOUBLE,VACANT) if sign == 1 else (VACANT,DOUBLE)) for sign in (1,-1)}
    require(exact[1] == exact[-1], "Orientation changed the predicted spin laws")
    controls = dict(exact[1])
    # Parking the booking after formation leaves an added fair comparison
    # stock at the third receiver independent of the original held partner.
    controls["parked_route_independent_receiver"] = {"Z":0,"X":0}
    totals = {arm:{axis:np.zeros(4,dtype=int) for axis in ("Z","X")} for arm in controls}
    panels = []
    identical = zero_curls = 0
    recorded_counts = Counter()
    for b in bookings:
        board, key, chart = b["board"], b["component_id"], b["chart"]
        at = sites[board,key]
        native = receipts[board][key,b["source_offset"]]
        require(at["source_partner_receiver_offsets"] == [b[k+"_offset"] for k in ("source","partner","receiver")]
                and all(int(native[k+"_offset"]) == b[k+"_offset"] for k in ("source","partner","receiver"))
                and (int(native["seam_sign"]),int(native["chart"])) == (b["signed_seam_increment"],chart),
                "Source, contour orientation or transport chart differs")
        archived = b["archived_terminal"]
        require(int(native["raw_active"])+2*int(native["raw_partner"]) == archived["raw_joint"] and
                int(native["corrected_active"])+2*int(native["corrected_partner"]) == archived["corrected_joint"]
                and int(native["incoming_byte"]) == archived["incoming_byte"]
                and native["active_axis"] == archived["active_axis"] and native["partner_axis"] == archived["partner_axis"]
                and int(native["trial"]) == archived["trial"], "Addressed readout differs")
        registered = b["new_idle_corrected_ZZ"]
        same_setting = archived["trial"] == 0 and archived["active_axis"] == archived["partner_axis"] == "Z"
        word = registered["original_seed_replayed_bits"]
        require(word in (1,2) and registered["archived_setting_was_identical"] == same_setting and
                (not same_setting or word == archived["corrected_joint"]), "Idle control mismatch")
        identical += same_setting
        zero_rim = all(q == 0 for q in b["receiver_face_sums"])
        zero_curls += zero_rim
        recorded_counts[str(word)] += 1
        fresh = {}
        for design, (arm, corr) in enumerate(controls.items()):
            fresh[arm] = {}
            for setting,axis in enumerate(("Z","X")):
                clicks = sample_joint((1+corr[axis])/2, [SEED,int(board[1:]),key,design,setting])
                fresh[arm][axis] = clicks
                totals[arm][axis] += clicks
        outward, corrected = map(float,tensor[chart,0,2,2])
        require(abs(corrected + 1)<1e-12, "Idle inverse chart fails the aligned ZZ correlation")
        panels.append({"board":board, "component_id":key, "shape":b["shape"],
                       "source_partner_receiver_offsets":at["source_partner_receiver_offsets"],
                       "marked_orientation":b["signed_seam_increment"], "source_face_sums":b["source_seam_face_sums"],
                       "receiver_face_sums":b["receiver_face_sums"], "formation_rank":at["formation_rank"],
                       "subsequent_ordinary_contacts_at_source_and_partner":[len(at["later_ordinary_services"][k])
                                                                             for k in ("source","partner")],
                       "chart":chart, "archived_command_and_analyzers":[archived[k] for k in ("trial","active_axis","partner_axis")],
                       "archived_corrected_joint_word":archived["corrected_joint"], "archived_receiver_copy":archived["incoming_byte"],
                       "published_idle_corrected_ZZ_word":word, "idle_matches_archived_setting":same_setting,
                       "native_unheralded_idle_opposite_ZZ_outward_and_corrected":
                           [round((1-outward)/2,12),1], "fresh_control_counts":fresh})
    return {"law":"Reciprocal Seam v3", "source_panel_sha256":SHA, "compiler_table_sha256":TABLE_HASH,
            "meters":route["boards"], "metered_archived_bookings":len(panels),
            "bookings_already_idle_and_both_Z":identical, "archived_idle_replay_word_histogram":dict(recorded_counts),
            "named_deliveries_with_three_zero_settled_receiver_face_sums":zero_curls,
            "source_replacement": "At the cut after the witnessed strict write on replicas, retain the same named "
                "route, source and partner single stocks and reservation. The product comparison independently "
                "prepares two maximally mixed weak singles. The dephasing comparison retains the anticorrelated "
                "Z populations of the formed pair. Both comparisons keep the source and receiver one-stock marginals.",
            "aperture": "On fresh replicas park the drive pulse, apply the same booked chart and compare corrected "
                "outcomes on genuine partners in Z/Z or X/X. The outward native Z axis also has its own tabulated "
                "chart-dependent correlation. The incoming byte copies active-end outcomes; it supplies provenance "
                "and is not a second statistically independent detection. For the parked-route control an added "
                "independent fair weak comparison stock is read at the third station.",
            "bit_histogram_order":"00,10,01,11 with active bit first and held bit second",
            "receiver_alone_lower_probability_on_each_unheralded_arm":"1/2",
            "receiver_alone_trace_distance_between_formed_and_product":0,
            "exact_corrected_spin_product_expectations":controls,
            "corrected_ZZ_joint_total_variation_formed_vs_product":"1/2",
            "corrected_ZZ_joint_total_variation_formed_vs_dephased":0,
            "corrected_XX_joint_total_variation_formed_vs_dephased":"1/2",
            "positive_two_axis_inverse_on_known_weak_code": {
                "rank_of_joint_opposite_ZZ_and_XX_subspace":1,
                "identified_operational_code":"The transported active weak stock and the original named partner form the weak singlet in their corrected two-qubit chart when both equal-sign rates vanish on the same preparation.",
                "finite_source_weight_bound":"Singlet weight >= 1 - P(equal Z signs) - P(equal X signs). The identity follows from the commuting opposite-parity projectors, whose product is exactly the registered strict-write singlet projector.",
                "simultaneous_95_per_route_weight_floor_from_all_zero_coincidence_replica_controls":
                    1-2*(1-(0.05/(2*len(panels)))**(1/REPEATS)),
                "confidence_model":"One-sided zero-success binomial upper bounds on independent trials for each listed source and axis, combined by a union bound. These are fresh simulated signal preparations."},
            "independent_generated_replica_draws_per_route_per_arm_per_axis":REPEATS,
            "control_sampler_seed":SEED, "pooled_fresh_replica_counts":{arm:{ax:v.tolist() for ax,v in readings.items()}
                     for arm,readings in totals.items()}, "sources":panels,
            "scope":"Formation and bookings are native observer histories. The newly sampled comparisons implement "
                    "explicit added preparations and analyzers. Original-pair correlations survive ordinary quiet "
                    "services and booked delivery on these routes. A receiver-only lower tag neither identifies "
                    "the source footprint nor distinguishes production histories with identical carried records. "
                    "Time-dependent measurements of the same material invariant on independently deformed receiving "
                    "contours would be needed to attribute its travel. No ongoing seam repair is registered on those "
                    "post-formation quiet contacts."}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--l13-cache",type=Path,required=True)
    p.add_argument("--l202-cache",type=Path,required=True)
    p.add_argument("--tables",type=Path)
    p.add_argument("--verify",action="store_true")
    args = p.parse_args()
    with TemporaryDirectory() as temp:
        record = run(args.l13_cache,args.l202_cache,args.tables or build_table(Path(temp)))
    serial = json.dumps(record,indent=2,allow_nan=False)+"\n"
    if args.verify:
        require(OUTPUT.read_text()==serial,"Inverse source/transport result differs")
        print("Verified all sixteen inverse source and transport controls.")
    else:
        OUTPUT.write_text(serial)
        print(record["pooled_fresh_replica_counts"])
