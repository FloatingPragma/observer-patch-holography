"""Compare observed radial potentials using independent pulse ranges and owner directions."""
import argparse
import gzip
import hashlib
import io
import json
import math
from pathlib import Path

import numpy as np

from model.executable_model import federation
from ..comparison_green import __main__ as field
from ..comparison_green.instrument import occupation, schedule
from .metrology import TRIALS, angle_chart, pulse

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent/"comparison_green/results.json"
SHAPES = ("flat_3d", "flat_2d", "chord_3d", "sphere_2d", "sphere_3d")


def shape_values(r, max_arc):
    r = np.asarray(r, dtype=float)
    chi = np.pi*r/max_arc
    chord = 2*np.sin(chi/2)
    # The compact three-sphere shape is -1 at the antipodal limit.
    from_pole = np.pi-chi
    f3 = np.full_like(r, -1.0)
    away = abs(from_pole) > 1e-7
    f3[away] = from_pole[away]*np.cos(chi[away])/np.sin(chi[away])
    return dict(zip(SHAPES, (1/r,-np.log(r),1/chord,-np.log(chord),f3),strict=True))


def model_compatibility(cohorts, observed, xs):
    # Intersect every slope constraint obtained by eliminating the common gauge.
    low, high = -math.inf, math.inf
    for i, k in enumerate(cohorts):
        for j in cohorts[:i]:
            if xs[k] == xs[j]:
                if max(observed[k][0],observed[j][0]) > min(observed[k][1],observed[j][1]):
                    return False
                continue
            pair = sorted(((observed[k][0]-observed[j][1])/(xs[k]-xs[j]),
                           (observed[k][1]-observed[j][0])/(xs[k]-xs[j])))
            low, high = max(low,pair[0]), min(high,pair[1])
    return bool(low <= high+1e-12)


def assess(cohorts, anchors, observed, functions):
    if len(cohorts) < 3:
        return {"indices":cohorts, "decision":"fewer than three distinct radii"}
    a,b = anchors
    out = {}
    for shape, xs in functions.items():
        checks = {}
        scale = abs(np.mean(observed[a])-np.mean(observed[b]))
        for k in cohorts:
            if k in anchors:
                continue
            t = (xs[k]-xs[b])/(xs[a]-xs[b])
            forecasts = [t*i+(1-t)*j for i in observed[a] for j in observed[b]]
            residual = [float(observed[k][0]-max(forecasts)-1e-10),
                        float(observed[k][1]-min(forecasts)+1e-10)]
            checks[str(k)] = {"predicted":[float(min(forecasts)),float(max(forecasts))],
                              "held_minus_prediction":residual, "contains_zero":residual[0]<=0<=residual[1],
                              "absolute_midpoint_error_over_anchor_drop":float(abs(np.mean(residual))/scale)}
        out[shape] = {"held":checks, "all_intervals_one_gain_gauge":model_compatibility(cohorts,observed,xs),
                      "passing":sum(int(x["contains_zero"]) for x in checks.values()),
                      "max_relative_error":max(x["absolute_midpoint_error_over_anchor_drop"] for x in checks.values())}
    return {"indices":cohorts, "anchors":[a,b], "shapes":out}


def pulse_windows(archived, distance):
    maximum = int(distance.max())
    # Each completed echo at the same shell has precisely the same observed duration.
    labels = list(range(1, maximum+1))
    values = shape_values(labels, maximum)
    xs = {name:dict(zip(labels, v,strict=True)) for name,v in values.items()}
    observed = {k:archived["reads"][f"shell_{k}"]["clock_99"] for k in labels}
    suites = {}
    for name in ("near","far"):
        ids = archived[name+"_hop_fit"]["radii"]
        suites["archived_"+name] = assess(ids,ids[:2],observed,xs)
    for name, first, last in (("inner",6,maximum//4),("broad",4,maximum//2)):
        ids = list(range(first,last+1))
        anchors = [ids[0],ids[(len(ids)-1)//2]] if len(ids)>=3 else []
        suite = assess(ids,anchors,observed,xs)
        suite["at_least_factor_two"] = bool(ids and last>=2*first)
        suites[name] = suite
    return suites


def angular_readings(board, angles, prepared, rounds, gain, rng):
    stop = np.clip(np.ceil(6*angles/np.pi).astype(int),0,6)
    if stop[0] != 0 or np.sum(stop==0) != 1:
        raise ValueError("unresolved source owner or antipodal bin")
    values = shape_values(angles[1:], np.pi)
    families = {k:{} for k in SHAPES}
    rows, observed = {}, {}
    weight = rounds/(2*len(schedule(board)))
    for band in range(1,7):
        mask = stop==band
        count = int(mask.sum())
        if count == 0:
            rows[str(band)] = {"owner_cells":0}
            continue
        ports = np.repeat(mask, 12)
        true_p = float(np.mean(prepared[ports]))
        source = field.read_meter(true_p, rng)
        reference = field.read_meter(1/board.n,rng)
        volt = field.voltage(source,reference,gain,weight)
        finite = float(weight*(true_p-1/board.n))
        if not all(lo <= finite <= hi for lo,hi in volt.values()):
            raise ArithmeticError("field reader misses its true finite-age signal")
        for name,x in values.items():
            families[name][band] = float(np.mean(x[mask[1:]]))
        rows[str(band)] = {"owner_cells":count,"terminal_ports":12*count,
                           "angles":[float(min(angles[mask])),float(max(angles[mask]))],
                           "model_means":{k:families[k][band] for k in SHAPES},
                           "source":source, "uniform":reference, **volt, "finite_clock":finite}
        observed[band] = volt["clock_99"]
    return {"bins":rows, "forecasts":assess(list(observed),[2,4],observed,families)}


def frozen():
    record = json.loads((HERE/"PREREG.json").read_bytes())
    for name, sha in record["sha256"].items():
        if hashlib.sha256((HERE/name).read_bytes()).hexdigest() != sha:
            raise ValueError("registered input changed "+name)


def make():
    frozen()
    old = json.loads(ARCHIVE.read_bytes())
    optics_seed = (2020311,2020313)
    field_seed = (2020321,2020323)
    optical = [np.random.default_rng(s) for s in optics_seed]
    clocks = [np.random.default_rng(s) for s in field_seed]
    boards = {}
    for l in range(3):
        board = federation(l)
        angles = angle_chart(board,l)
        rounds = field.AGES[board.cells]
        p, _ = occupation(board,[0],rounds,schedule(board))
        labs = []
        for i, archive in enumerate(old["labs"]):
            timed, ranges = pulse(board,optical[i])
            field_old = next(v for v in archive["boards"] if v["cells"]==board.cells)
            if int(ranges.max())!=field_old["hop_eccentricity"]:
                raise ValueError("disagreement between field and pulse source addresses")
            suite = pulse_windows(field_old["panels"]["0"], ranges)
            fresh = angular_readings(board,angles,p[:,0],rounds,archive["common_dark_gain_99"],clocks[i])
            labs.append({"archived_seed":archive["seed"],"pulse_seed":optics_seed[i],"new_field_seed":field_seed[i],
                         "pulse_records":timed, "archived_clock_with_pulse_ranges":suite,"angular_field":fresh})
        boards[str(board.cells)] = {"total_ports":board.n,"angular_centres":angles.tolist(),"labs":labs}
    return {"schema":"mv.ow20.pulse-ranged-field.v1","archive_sha256":hashlib.sha256(ARCHIVE.read_bytes()).hexdigest(),
            "prereg_sha256":hashlib.sha256((HERE/"PREREG.json").read_bytes()).hexdigest(),
            "pulse_launches_per_target":TRIALS,"angular_field_starts_per_bank":field.N,"boards":boards}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--write",action="store_true")
    group.add_argument("--check",action="store_true")
    args = parser.parse_args()
    result = make()
    raw = (json.dumps(result,sort_keys=True,separators=(",",":"))+"\n").encode()
    path = HERE/"records.json.gz"
    if args.write:
        buffer = io.BytesIO()
        with gzip.GzipFile(fileobj=buffer, mode="wb",mtime=0) as z:
            z.write(raw)
        path.write_bytes(buffer.getvalue())
    elif gzip.decompress(path.read_bytes()) != raw:
        raise SystemExit("pulse or field receipt differs")
    print("All pulse ranges, archived radial forecasts, new owner-band fields and five shapes reproduced.")


if __name__ == "__main__":
    main()
