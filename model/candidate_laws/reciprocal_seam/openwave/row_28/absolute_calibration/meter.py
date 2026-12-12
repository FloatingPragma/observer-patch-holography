"""A one-counter test of a shared optical and proper area standard."""

import argparse
from base64 import b64decode
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
from struct import iter_unpack

from model.cosmology import C, MPC, PI, PIXEL_AREA, PLANCK_LENGTH
from model.executable_model.spherical_carrier import COSMOLOGICAL_CARRIER

HERE = Path(__file__).resolve().parent
ROW = HERE.parent
ROOT = ROW.parents[4]
SAVED = HERE / "meter.json"
INDEX = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
MANIFEST = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
QUANTUM = F(1, 10**6)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def sqrt_bounds(x):
    """Outward rational square roots for all inequalities."""
    scale = 10**28
    lo = isqrt(x.numerator * scale**2 // x.denominator)
    return F(lo, scale), F(lo+1, scale)


def show(x):
    if isinstance(x, F):
        x = D(x.numerator) / D(x.denominator)
    return format(x, ".13g")


def bounds(lo, hi):
    """Outward decimal display of nonnegative intervals."""
    scale = 10**12
    a, b = lo * scale, hi * scale
    return [str(D(a.numerator // a.denominator) / scale),
            str(D(-(-b.numerator // b.denominator)) / scale)]


def corner(chart, endpoints, edges):
    # A complete cycle of enrolled edges around one primitive corner rules
    # out a merge across any of those edges, including at a fivefold site.
    rim = {tuple(endpoints[e]) for e in edges}
    a, b = min(rim)
    for start in [(a, b), (b, a)]:
        x, y = start
        path = []
        for _ in range(len(rim)):
            path.append(x)
            x, y = y, chart[y][(chart[y].index(x) + 1) % 3]
        if (x, y) == start and {
            tuple(sorted(pair)) for pair in zip(path, path[1:] + [path[0]])
        } == rim:
            return path
    raise ValueError("Response face is not an unmerged primitive corner")


def read(chart, survey):
    check(survey["division"] == float(QUANTUM), "Counter calibration")
    endpoints = survey["seam_endpoints"]
    sensor = endpoints.index([9, 37])
    loops = list(map(dict, survey["signed_loops_by_face"]))
    rings = {f: corner(chart, endpoints, edges)
             for f, edges in enumerate(loops) if sensor in edges}
    check(sorted(map(len, rings.values())) == [5, 6], "Two adjacent faces")
    counts = {}
    for series in ("fit", "held"):
        vector = survey[series+"_change_in_counter_divisions_seams_by_launch"][sensor]
        counts.update(zip(survey[series+"_faces"], vector, strict=True))
    check(sorted(counts) == list(range(len(loops))), "Incomplete launch series")

    def response(j, uniform=False):
        result = F(0)
        for f, path in rings.items():
            gram = sum(sign * loops[j].get(e, 0) for e, sign in loops[f].items())
            weight = F(6, len(path)) if not uniform else F(1)
            result -= loops[f][sensor] * gram * weight
        return result

    check(response(0) == response(0, True) == -1, "Mixed calibration")
    h2 = -counts[0] * QUANTUM
    lo, hi = h2 - QUANTUM/2, h2 + QUANTUM/2
    check(lo > 0, "Unresolved pulse")
    rejected, examples = [], []
    for f, n in sorted(counts.items()):
        actual = n * QUANTUM
        k, flat = response(f), response(f, True)
        check(abs(k*h2 - actual) <= (1 + abs(k)) * QUANTUM/2,
              f"Failed impulse prediction at launch {f}")
        if abs(flat*h2 - actual) > (1 + abs(flat)) * QUANTUM/2:
            rejected.append(f)
        if k or flat:
            examples.append([f, str(k), str(flat), n])
    return (lo, hi), {
        "owners": endpoints[sensor], "cycles": {str(f): v for f, v in rings.items()},
        "step_squared": bounds(lo, hi), "further_launches": len(counts) - 1,
        "launch_coefficient_uniform_coefficient_divisions": examples,
        "uniform_face_failures": rejected,
    }


def match(interval, pixel):
    """Regular chart and a single field step per comparison."""
    lo, hi = interval
    root_lo, root_hi = sqrt_bounds(F(3))
    area_lo, area_hi = root_lo/(6*hi), root_hi/(6*lo)
    tau_lo = sqrt_bounds(pixel/area_hi)[0]
    tau_hi = sqrt_bounds(pixel/area_lo)[1]
    return {
        "area_in_Planck_units": show(pixel),
        "exact_unit_tick_can_match": lo**2 <= F(1, 12)/pixel**2 <= hi**2,
        "area_crossing_tick_can_match": lo**2 <= F(1, 12) <= hi**2,
        "required_tick_in_Planck_times": bounds(tau_lo, tau_hi),
        "proper_over_optical_area_at_unit_tick": bounds(pixel/area_hi, pixel/area_lo),
        "unit_tick_required_step_squared": bounds(root_lo/(6*pixel), root_hi/(6*pixel)),
    }


def inference(interval, maps):
    lo, hi = interval
    root_lo, root_hi = sqrt_bounds(F(3))
    area_lo, area_hi = root_lo/(6*hi), root_hi/(6*lo)
    phi = (1 + D(5).sqrt()) / 2
    P = {"model": F(PIXEL_AREA)}
    for k, x in maps.items():
        P[k] = F(phi + PI.sqrt()/D(x))
    level = COSMOLOGICAL_CARRIER.level
    cells = COSMOLOGICAL_CARRIER.cells
    factor = C * MPC / (1000 * PLANCK_LENGTH) * (4*PI / cells).sqrt()
    cases = {k: match(interval, x) for k, x in P.items()}
    for k, x in P.items():
        cases[k]["conditional_rate_km_s_Mpc"] = show(factor/(D(x.numerator)/D(x.denominator)).sqrt())
    check(all(not d["exact_unit_tick_can_match"] and not d["area_crossing_tick_can_match"]
              for d in cases.values()), "Calendar comparison changed")
    check(match(interval, F(3)*root_lo/2)["exact_unit_tick_can_match"],
          "Matched area control failed")
    a = F(PIXEL_AREA)
    # Identical absolute horizon and local meter if the physical conversion
    # is allowed to change between refinements, with the clock held fixed.
    check(cells*a == (20*4**(level+1))*(a/4), "Rescaling")
    return {
        "declared_level": level,
        "regular_owner_area_in_light_ticks_squared": bounds(area_lo, area_hi),
        "regular_light_travel_per_sqrt_area_in_one_tick": bounds(
            sqrt_bounds(1/area_hi)[0], sqrt_bounds(1/area_lo)[1]),
        "calibrations": cases,
        "conditional_rate_at_unit_tick_for_registered_step_km_s_Mpc":
            show(factor / (3*D(3).sqrt()/2).sqrt()),
        "pixels_preserving_total_area_if_proper_optical_ratio_changes": {
            str(level-1): show(a*4), str(level): show(a), str(level+1): show(a/4)},
    }


def run():
    hashes = {}

    def data(path):
        path = path.resolve()
        b = path.read_bytes()
        hashes[str(path.relative_to(ROOT))] = sha256(b).hexdigest()
        return b

    def record(path):
        return json.loads(data(path))

    index = ROW.parents[1] / "runs/manifest.json"
    archive = record(index)
    check(sha256(index.read_bytes()).hexdigest() == INDEX, "Run index")
    first = next(x for x in archive["runs"] if x["level"] == 1)
    optical = record(ROW / "optical_area/readings.json")
    survey = record(ROW / "carrier_ruler/readings.json")
    check(archive["release"] == optical["release"] == survey["release"] ==
          "20261203-electric-seams-v1", "Release")
    check(first["archive_sha256"] == optical["archive_sha256"] ==
          sha256(data(index.parent / first["archive"])).hexdigest(), "Complete sphere")
    check(MANIFEST == optical["level_release_manifest_sha256"] ==
          survey["manifest_sha256"]["level1"], "Level 1 identity")
    raw = b64decode(record(ROW / "carrier_ruler/charts.json")["complete"]["level1"],
                    validate=True)
    check(sha256(raw).hexdigest() ==
          "b7a1ad4779a0b600253d398703626c3da3654f3cbd24b0d8df2d2f70d7b7b808", "Ports")
    interval, fit = read(list(iter_unpack("<3I", raw)), optical["electric_readings"])
    check(F(1, 9) >= interval[0] and F(1, 9) <= interval[1], "Registered step")
    check(fit["uniform_face_failures"], "Uniform control not resolved")
    route = ROOT / "code/P_derivation"
    alphas = {"measured_endpoint": record(route/"codata_2022_alpha_fixture.json")[
        "inverse_fine_structure_constant"]["value"]}
    for x in record(route/"runtime/selection_accounting.json")["historical_outputs"]:
        if x["support"] == "interval_certified_fixed_point":
            alphas[x["id"]] = x["alpha_inv_point_display"]
    check(len(alphas) == 3, "Comparison list")
    data(ROOT / "model/cosmology.py")
    data(ROOT / "model/executable_model/spherical_carrier.py")
    with localcontext() as context:
        context.prec = 60
        assumptions = inference(interval, alphas)
    return {"level1_manifest_sha256": MANIFEST, "inputs_sha256": hashes,
            "detector": fit, "conditional_regular_transfer": assumptions}


if __name__ == "__main__":
    cli = argparse.ArgumentParser()
    cli.add_argument("--create", action="store_true")
    args = cli.parse_args()
    result = run()
    payload = json.dumps(result, indent=2) + "\n"
    if args.create:
        with SAVED.open("x") as out:
            out.write(payload)
    check(SAVED.read_text() == payload, "Changed reading")
    print(json.dumps(result["conditional_regular_transfer"], indent=2))
