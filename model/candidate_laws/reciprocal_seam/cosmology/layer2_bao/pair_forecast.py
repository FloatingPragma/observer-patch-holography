"""Check a held optical pair in two supplied completions of the electric archive."""

import argparse
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import acos, degrees
from pathlib import Path

from .. import readout_geometry as geom

HERE = Path(__file__).resolve().parent
RUNS = {
    "level202-r3000": "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47",
    "level202-r7904": geom.MANIFEST,
}
COS_CUT = Q(-12, 25)
LINE_CUT = Q(101, 100)
DEPTH = 40
SLOPE = Q(1, 50)


def require(test, message):
    if not test:
        raise ValueError(message)


def manifest_check(archive):
    for run, digest in RUNS.items():
        raw = (archive / run / "manifest.json").read_bytes()
        require(sha256(raw).hexdigest() == digest, f"Wrong manifest: {run}")
        data = json.loads(raw)
        require(data["release"] == geom.RELEASE and data["run"] == run, f"Wrong law: {run}")


def optical(target_x, depth, speed, receive):
    """One inertial emitter, rest-line reference, and stationary receiver (c=1)."""
    t, x, z, beta = map(Decimal, (receive, target_x, depth, speed.numerator))
    beta /= speed.denominator
    x += beta * (t-100)
    rdot = beta * x
    den = 1-beta*beta
    flight = ((rdot*rdot+den*(x*x+z*z)).sqrt()-rdot)/den
    ray = ((x-beta*flight)/flight, Decimal(0), z/flight)
    require(abs(geom.dot(ray, ray)-1) < Decimal("1e-48"), "Ray does not lie on its null cone")
    wave_ratio = (1+beta*ray[0])/den.sqrt()
    return t-flight, ray, wave_ratio


def reference(x, y):
    x, y = Decimal(x), Decimal(y)
    norm = (x*x+y*y).sqrt()
    return (x/norm, y/norm, Decimal(0))


def exact_gates(reference_x, reference_y, time):
    """Certify bins without Decimal rounding or inferred cosmological distances."""
    a, b = Q(reference_x), Q(reference_y)
    require(a < 0, "Expected negative reference x")
    planar_cos_squared = a*a/(a*a+b*b)
    require(planar_cos_squared > COS_CUT**2, "Stationary chart missed its cosine bin")
    # The true retarded emission of the moving target is between these
    # endpoints. The null residual decreases on this interval.
    lo, hi = Q(300), Q(320)
    source_x = lambda t: Q(75)+SLOPE*(t-100)
    residual = lambda t: (time-t)**2-source_x(t)**2-DEPTH**2
    require(residual(lo) > 0 > residual(hi), "Null emission not isolated by the bracket")
    # Absolute cosine to the fixed reference increases monotonically with
    # positive x on a ray with fixed z; its max is at the upper bracket.
    top = source_x(hi)**2
    cos_sq_upper = planar_cos_squared*top/(top+DEPTH**2)
    require(cos_sq_upper < COS_CUT**2, "Raised chart missed its cosine bin")
    lo2 = source_x(lo)**2
    require(lo2/(lo2+DEPTH**2) > Q(1, 4), "Expected n_x strictly above a half")
    require(1+SLOPE/2 == LINE_CUT, "Line gate mismatch")
    # Thus (1+beta*n_x)/sqrt(1-beta²) > 1.01, while the stationary arm is 1.
    return {"moving_emission_time_exact_open_bracket": [str(lo), str(hi)],
            "static_pair_cosine_squared": str(planar_cos_squared),
            "moving_pair_cosine_squared_upper_bound": str(cos_sq_upper)}


def run(archive):
    manifest_check(archive)
    basis = geom.measure()
    past, past_sha = geom.read(geom.HERE / "causal-order.json.gz")
    fit, fit_sha = geom.read(geom.LAW / "observer_tests/causality/order-geometry.json")
    home = basis["home"]
    target, left, right = basis["target_and_two_references"]
    events, relation = geom.diamond(past, home)
    coords = dict(zip(map(tuple, fit["events_in_coordinate_order"]),
                      fit["flat_two_space_one_time_coordinates_t_x_y"], strict=True))
    require(events == coords.keys() and len(events)==19, "Wrong archived interval")
    receive = coords[(home, 4)][0]
    x, y = coords[(left, 1)][1:]
    xx, yy = coords[(right, 1)][1:]
    require(coords[(target, 1)] == [100, 75, 0] and receive == 400, "Target/epoch branch changed")
    require(all(t==100*j and (x0,y0)==(75,0) for (o,j),(t,x0,y0) in coords.items() if o==target),
            "Base target is not stationary at the declared addresses")
    require(all((x0,y0)==(0,0) and t==100*j for (o,j),(t,x0,y0) in coords.items() if o==home),
            "Central clock or receiver moved")
    require(all((x0,y0)==(x,y) if o==left else (x0,y0)==(xx,yy)
                for (o,j),(t,x0,y0) in coords.items() if o in (left,right)), "Reference moved")
    outputs = {}
    with localcontext() as ctx:
        ctx.prec = 60
        refs = (reference(x,y),reference(xx,yy))
        ref_cos = geom.dot(*refs)
        for label, depth, speed in (("stationary_planar",0,Q(0)),("raised_receding",DEPTH,SLOPE)):
            def place(e):
                t, x0, y0 = coords[e]
                if e[0]==target:
                    return t, x0+speed*(t-100), y0, depth
                return t, x0, y0, 0
            inferred, margin = set(), []
            for a, b in combinations(sorted(events), 2):
                dt,*ds = [v-u for u,v in zip(place(a),place(b),strict=True)]
                signed = dt**2-geom.dot(ds,ds)
                margin.append(abs(signed))
                if signed > 0:
                    inferred.add((a,b) if dt>0 else (b,a))
            require(inferred==relation and min(margin)>0, "Original causal comparisons don't match")
            emission, ray, ratio = optical(75,depth,speed,receive)
            cosine = geom.dot(ray,refs[0])
            outputs[label] = {
                "common_order_pairs_checked": len(margin),
                "min_abs_squared_interval": str(min(margin)),
                "target_emission_chart_time": round(float(emission),9),
                "reserved_pair_cosine": round(float(cosine),9),
                "reserved_pair_angle_degrees": round(degrees(acos(float(cosine))),9),
                "reserved_pair_wavelength_ratio_larger_to_smaller": round(float(ratio),9),
                "bin": ["angle_above_cut" if cosine <= Decimal("-0.48") else "angle_below_cut",
                        "line_above_cut" if ratio >= Decimal("1.01") else "line_below_cut"],
            }
        require(outputs["stationary_planar"]["bin"]==["angle_above_cut","line_below_cut"],
                "Stationary controls missed predictions")
        require(outputs["raised_receding"]["bin"]==["angle_below_cut","line_above_cut"],
                "Moving controls missed predictions")
    row = geom.LAW / "openwave" / "row_27" / "field-clock-endpoints.json"
    hands, hand_sha = geom.read(row)
    require(hands["release"]==geom.RELEASE and hands["manifest_sha256"]==RUNS["level202-r7904"],
            "Clock endpoints belong to a different release")
    acquired = sorted(r["address"] for r in hands["records"] if "booked_hand" in r)
    require(len(acquired) == hands["owners_with_booked_hand"] and
            not set(hands["birth_edge"]+[hands["work_receiver"]]) & set(acquired),
            "The missing emitter-receiver hand result changed")
    return {
        "scope": "Optical countermodels of the finite recorded handoff order and assigned reference optics. "
                 "No native line, sky angle, DESI fit or late cosmological epoch is measured.",
        "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "release": geom.RELEASE,
        "manifest_sha256": RUNS,
        "input_sha256": {"order_uncompressed":past_sha,"original_placement":fit_sha,"clock_endpoint_receipt":hand_sha},
        "native_observer_offsets": {"receiver":home,"target":target,"references":[left,right],
                                    "reserved_pair":[target,left]},
        "central_own_version":4,
        "common_assigned_central_elapsed_time_in_chart_units":receive,
        "common_optical_reference_pair_angle_degrees":round(degrees(acos(float(ref_cos))),9),
        "common_optical_reference_wavelength_over_rest":[1,1],
        "cosine_cut":str(COS_CUT),
        "wavelength_ratio_cut":str(LINE_CUT),
        "exact_gate_certificate":exact_gates(x,y,Q(receive)),
        "alternative_predictions_not_measurements":outputs,
        "separate_rank49_archive_clock_check": {
            "clocked_terminal_owners":acquired,
            "birth_edge":hands["birth_edge"],"work_receiver":hands["work_receiver"],
            "birth_or_remote_work_receiver_with_terminal_hand":False,
        },
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("--verify", action="store_true")
    p.add_argument("--output", type=Path, default=HERE / "pair-forecast.json")
    args = p.parse_args()
    d = run(args.archive)
    if args.verify:
        require(d==json.loads(args.output.read_text()),"Labeled pair forecast no longer matches")
    else:
        args.output.write_text(json.dumps(d,indent=2,allow_nan=False)+"\n")
