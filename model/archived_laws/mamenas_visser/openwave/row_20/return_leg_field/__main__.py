"""Predict the original marker field drops from archived target-to-source clocks."""
import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.sparse.linalg import spsolve

from ..far_field_audit import audit

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[5]
FIELD = HERE.parent / "comparison_green/results.json"
TIMING = HERE.parent / "return_rod/results.json"
DESIGN_SHA = "745465fc59b2146b46c649f1c039a9bc594773b6911f349b3c27a5041cd40f8e"


def outward(lo, hi):
    """Allow arithmetic and display rounding to twelve decimal places."""
    guard = 8 * math.ulp(max(1., abs(lo), abs(hi)))
    return [math.floor((lo-guard)*1e12)/1e12, math.ceil((hi+guard)*1e12)/1e12]


def time_certificate(cells, age):
    """Independently bound the error in all home-directed first-passage means."""
    lap, step, _, menu_size = audit.board_matrices(cells)
    n = lap.shape[0]
    degree = int(lap[0,0])
    factor = 2*degree*n
    ground = lap[1:,1:].tocsc()
    rhs = 2.*degree
    h = np.r_[0., spsolve(ground, np.full(n-1,rhs))]
    eps = np.finfo(float).eps
    residual = max(abs(ground@h[1:]-rhs))
    row_roundoff = 32*eps*(2*lap.diagonal().max()*max(h)+rhs)
    error_fraction = (residual+row_roundoff)/rhs
    if error_fraction >= 1e-5 or min(h[1:]) <= 0:
        raise ArithmeticError("grounded clock failed its positive-inverse check")
    # A^{-1} >= 0 bounds the true solution between h/(1+e) and h/(1-e).
    errors = h*error_fraction/(1-error_fraction)
    normalized = h/factor
    centered = normalized-normalized.mean()
    # A uniform shift cancels exactly in an oscillation. Paying twice the
    # greatest componentwise error suffices for any two terminal averages.
    mixing_error = 8*eps*max(1.,max(abs(normalized)))
    steps = 0
    while steps < age and np.ptp(centered) > 1e-15:
        mixing_error += 16*eps*np.max(np.abs(centered))
        centered = step@centered
        steps += 1
    cap = float(np.ptp(centered) + 2*(max(errors)/factor+mixing_error))
    cap = outward(0., cap)[1]
    stats = {"ports":n, "home_degree":degree, "uniform_menu_size":menu_size,
             "age":age, "voltage_denominator":factor,
             "grounded_max_equation_residual":float(residual),
             "grounded_relative_residual_bound":float(error_fraction),
             "max_return_time_equation_error_home_offers":float(max(errors)),
             "mixing_steps_evaluated":steps, "mixed_oscillation_in_working_precision":float(np.ptp(centered)),
             "finite_age_drop_error_cap":cap}
    return h, errors, audit.distance(lap,0), stats


def original_shells(held, expected, errors, distance):
    """Average only the already archived inward leg, with uniform target enrollment."""
    shells = {}
    for radius, measurement in held["shells"].items():
        rows = measurement["target_outward_return_half_lo_hi"]
        ids = [r[0] for r in rows]
        values = np.array([r[2] for r in rows])
        if sorted(ids) != np.flatnonzero(distance==int(radius)).tolist():
            raise ValueError("recorded return receivers differ from the original field enrollment")
        discrepancies = abs(values-expected[ids])
        if (discrepancies > errors[ids]+2e-12).any():
            raise ArithmeticError("archived inward leg falls outside grounded time enclosure")
        mean = math.fsum(values)/len(ids)
        margin = math.fsum(discrepancies+errors[ids])/len(ids) + 8*math.ulp(mean)
        shells[radius] = {"receivers":len(ids), "mean_return_home_offers":mean,
                          "mean_return_interval":outward(mean-margin,mean+margin),
                          "largest_difference_from_independent_solve":float(max(discrepancies))}
    return shells


def detector_drop(raw, gain, a, c, weight):
    readings = raw["panels"]["0"]["reads"]
    earlier, held = (readings[f"shell_{r}"] for r in (a,c))
    result = {}
    for channel in ("clock","sector"):
        result["direct_"+channel] = outward(*audit.sub(earlier[channel+"_99"],held[channel+"_99"]))
    # The two original uniform cohorts have the same expectation. A direct
    # difference of the two active-source dark rates therefore cancels the
    # reference and idle baseline; its common gain enters only once.
    for channel,instrument in (("clock","X"),("sector","sector")):
        probabilities = [audit.bin_interval(bank["source"][instrument],1,"binomial") for bank in (earlier,held)]
        difference = audit.sub(*probabilities)
        if channel=="clock":
            difference = audit.gain_divide(difference,gain)
        result["shared_blank_"+channel] = outward(*audit.scale(difference,weight))
    return result


def run():
    if sha256((HERE/"DESIGN.md").read_bytes()).hexdigest()!=DESIGN_SHA:
        raise ValueError("local design changed")
    times = json.loads(TIMING.read_bytes())
    field = json.loads(FIELD.read_bytes())
    by_lab = {str(lab["seed"]):({b["cells"]:b for b in lab["boards"]},audit.measured_gain(lab,"binomial"))
              for lab in field["labs"]}
    boards = {}
    for name, timing in times["boards"].items():
        cells = int(name)
        original = field["labs"][0]["boards"]
        exposure = next(b for b in original if b["cells"]==cells)["ages"]
        expected,errors,dist,board = time_certificate(cells,exposure)
        shells = original_shells(timing,expected,errors,dist)
        factor,cap = board["voltage_denominator"],board["finite_age_drop_error_cap"]
        board["shells"] = shells
        board["windows"] = {}
        boards[name] = board
        for region, triplet in timing["cohorts"].items():
            earlier, middle, held = triplet
            window = {"shells":triplet, "drops":[], "old_inverse_hop_and_inverse_round_trip":{}}
            board["windows"][region] = window
            for lab_no, (lab, (raw,gain)) in enumerate(by_lab.items()):
                old = raw[cells]["panels"]["0"][region+"_hop_fit"]
                if old["radii"]!=triplet:
                    raise ValueError("different voltage and timing receiver cohorts")
                old_rod = times["labs"][lab_no]["held_voltage_tests"][name][region]
                window["old_inverse_hop_and_inverse_round_trip"][lab] = {
                    "inverse_hop_held_residual":old["held_minus_forecast"],
                    "inverse_round_trip_held_residual":old_rod["held_minus_forecast"]}
            for start in (earlier,middle):
                vi,vj = (shells[str(i)] for i in (start,held))
                value = (vj["mean_return_home_offers"]-vi["mean_return_home_offers"])/factor
                sta = outward(*audit.scale(audit.sub(vj["mean_return_interval"],vi["mean_return_interval"]),1/factor))
                finite = outward(sta[0]-cap,sta[1]+cap)
                row = {"from":start,"to":held,"return_time_drop_in_volts":value,
                       "stationary_voltage_difference":sta,"predicted_voltage_difference":finite,"labs":{}}
                for lab,(raw,gain) in by_lab.items():
                    tests = detector_drop(raw[cells],gain,start,held,exposure/(2*board["uniform_menu_size"]))
                    tests["outcome"] = {
                        mode: ("encloses_prediction" if bounds[0]<=finite[0] and finite[1]<=bounds[1]
                               else "disjoint" if bounds[1]<finite[0] or finite[1]<bounds[0] else "overlap")
                        for mode,bounds in tests.items()}
                    row["labs"][lab] = tests
                window["drops"].append(row)
    counts = {}
    for b in boards.values():
        for w in b["windows"].values():
            for drop in w["drops"]:
                for lab in drop["labs"].values():
                    for status in lab["outcome"].values():
                        counts[status] = counts.get(status,0)+1
    carrier = ROOT/"model/executable_model"
    files=[HERE/"DESIGN.md",HERE/"__main__.py",FIELD,TIMING,Path(audit.__file__),
           ROOT/"model/candidate_laws/mamenas_visser/candidate.py",carrier/"carrier.py",
           *(carrier/"carriers"/f"FEDERATION_LEVEL{i}.npz" for i in range(3))]
    return {"schema":"oph.mv.row20.return-leg-field.v1","sha256":{str(p.relative_to(ROOT)):
            sha256(p.read_bytes()).hexdigest() for p in files},"source_port":0,
            "definition":"drop is V(from) minus V(to); return clock counts home offers, including arrival",
            "boards":boards,"summary":{"reported_interval_outcomes":counts,
            "unique_drops_excluding_the_duplicate_cell_near_far_window":14}}


def main():
    flags=argparse.ArgumentParser(description=__doc__)
    mode=flags.add_mutually_exclusive_group()
    mode.add_argument("--write",action="store_true")
    mode.add_argument("--check",action="store_true")
    args=flags.parse_args()
    data=audit.canonical(run())
    path=HERE/"results.json"
    serialized=json.dumps(data,indent=2,allow_nan=False)+"\n"
    if args.write:
        path.write_text(serialized)
    elif args.check:
        if serialized!=path.read_text():
            raise SystemExit("directed return-leg field receipt differs")
        print("Return-leg field drops reproduced.")
    else:
        print(json.dumps(data["summary"],indent=2))


if __name__=="__main__":
    main()
