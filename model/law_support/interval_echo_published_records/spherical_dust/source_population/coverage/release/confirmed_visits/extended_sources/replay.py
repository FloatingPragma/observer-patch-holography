"""Decode observer counts and recompute aperture bounds using only the standard library."""

import argparse
from functools import lru_cache
from hashlib import sha256
import json
from math import atanh, cos, expm1, log, pi, prod, sqrt, tanh
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PARENT = (
    HERE.parent
    if (HERE.parent / "galaxies.json").is_file()
    else HERE.parent / "confirmed_visits"
)
CI = runpy.run_path(str(PARENT / "replay.py"), run_name="_confirmed_reader")["ci"]
apertures = runpy.run_path(str(HERE / "apertures.py"), run_name="_gas_apertures")
proof = runpy.run_path(str(HERE / "proof_bounds.py"), run_name="_exact_apertures")
orbits = runpy.run_path(str(HERE / "disk_bounds.py"), run_name="_orbit_enclosures")


def read(path):
    return json.loads(path.read_bytes())


def intersects(a, b):
    return a[0] <= b[1] and b[0] <= a[1]


def response(x, L):
    if x <= 0:
        return 0.0
    h = sqrt(-expm1(-x))
    return h * tanh(L * atanh(h)) if h < 1 else 1.0


def endpoints(intervals):
    return list(zip(*intervals, strict=True))


def one_quiet(q, a, slots):
    return prod((1 - v * h) ** n for v, h, n in zip(q, a, slots, strict=True))


def two_quiet(s, lag, q, a, slots):
    return prod(
        ((1 - v * h) ** 2 + s**lag * v * (1 - v) * h * h) ** n
        for v, h, n in zip(q, a, slots, strict=True)
    )


def infer_retention(hist, one, qs, reads, slots):
    # A parity meter uses both the quiet-quiet and the paid-paid records.
    # P(00)-B² = (P(equal)-1/2)/2-(B-1/2)², where B is the one-visit quiet rate.
    lo, hi = CI(hist[0] + hist[3], sum(hist))
    squared = [(b - 0.5) ** 2 for b in one]
    delta_lo = (lo - 0.5) / 2 - max(squared)
    delta_hi = (hi - 0.5) / 2 - (0 if one[0] <= 0.5 <= one[1] else min(squared))
    assert delta_hi >= 0
    joint = [1 + max(0.0, delta_lo) / one[1] ** 2, 1 + delta_hi / one[0] ** 2]
    limits = []
    for (ql, qh), (al, ah) in zip(qs, reads, strict=True):

        def coefficient(q, a):
            return q * (1 - q) * a * a / (1 - q * a) ** 2

        lower = min(coefficient(q, al) for q in (ql, qh))
        peak = min(qh, max(ql, 1 / (2 - ah)))
        limits.append((lower, coefficient(peak, ah)))
    small, large = endpoints(limits)

    def inverse(value, coefficients):
        def f(s):
            return prod(
                (1 + s * c) ** n for c, n in zip(coefficients, slots, strict=True)
            )

        if value <= f(0):
            return 0.0
        if value >= f(1):
            return 1.0
        low, h = 0.0, 1.0
        for _ in range(51):
            m = (low + h) / 2
            if f(m) < value:
                low = m
            else:
                h = m
        return (low + h) / 2

    assert (
        joint[0] <= prod((1 + c) ** n for c, n in zip(large, slots, strict=True))
        and joint[1] >= 1
    )
    return [
        max(0.0, inverse(joint[0], large) - 1e-12),
        min(1.0, inverse(joint[1], small) + 1e-12),
    ]


@lru_cache(maxsize=1)
def return_law():
    alive = [1.0] + [0.0] * 22
    weights = []
    for _ in range(9000):
        alive = [
            (2 * v + alive[i - 1] + alive[(i + 1) % 23]) / 4
            for i, v in enumerate(alive)
        ]
        weights.append(alive[0])
        alive[0] = 0.0
        if sum(alive) < 1e-12:
            break
    assert sum(alive) < 1e-12 and abs(sum(weights) - 1) < 2e-12
    return weights


def stopped(s, q, read, slots):
    """Independent positive two-state recursion for each occupied or empty material slot."""
    n = len(q)
    last0 = [1 - v for v in q]
    last1 = list(q)
    transition = [((1 - s) * v, (1 - s) * (1 - v)) for v in q]
    total = 0.0
    for weight in return_law():
        quiet = 1.0
        for i in range(n):
            new, old = transition[i]
            u, v = last0[i], last1[i]
            last0[i] = u * (1 - new) + v * old
            last1[i] = (u * new + v * (1 - old)) * (1 - read[i])
            quiet *= (last0[i] + last1[i]) ** slots[i]
        total += weight * (1 - quiet)
    return total


def native(data):
    slots = data["slots"]
    assert data["clock_half_length"] == 23 and len(slots) == 3
    q = [CI(x, data["stock"]["per_site"]) for x in data["stock"]["filled"]]
    qlo, qhi = endpoints(q)
    gate = data["native_contact"]
    contacts = {k: CI(x, gate["enrolled"]) for k, x in gate["crossed"].items()}
    assert all(
        lo <= p <= hi
        for k, p in (("single", 0.25), ("redraw", 1.0), ("double", 0.0))
        for lo, hi in (contacts[k],)
    )
    a_lo, a_hi = contacts["single"]
    views = []
    one = []
    for r, counts in enumerate(data["ordinary"]["hits"]):
        visits = [CI(x, data["ordinary"]["per_site"]) for x in counts]
        reads = [(a_lo * p[0] ** 4, a_hi * p[1] ** 4) for p in visits]
        lo, hi = endpoints(reads)
        quiet = CI(
            data["one_appointment"]["enrolled"] - data["one_appointment"]["paid"][r],
            data["one_appointment"]["enrolled"],
        )
        assert intersects(quiet, (one_quiet(qhi, hi, slots), one_quiet(qlo, lo, slots)))
        views.append(reads)
        one.append(quiet)
    total_energy = {}
    estimated = {}
    all_rows = {}
    for k, arm in data["arms"].items():
        training = infer_retention(arm["pairs"]["1"], one[0], q, views[0], slots)
        sel = [1 - contacts[k][1], 1 - contacts[k][0]]
        assert intersects(sel, training), (k, sel, training)
        # Predict from the independent native retention calibration. Also test
        # predictions that use only the first unlabelled pair and the stock meters.
        intervals = [sel, training]
        for lag_string, hist in arm["pairs"].items():
            lag = int(lag_string)
            if lag == 1:
                continue
            actual = CI(hist[0], sum(hist))
            lo, hi = endpoints(views[0])
            for start, end in intervals:
                assert intersects(
                    actual,
                    (
                        two_quiet(start, lag, qhi, hi, slots),
                        two_quiet(end, lag, qlo, lo, slots),
                    ),
                ), (k, lag)
        records = []
        for r, entry in enumerate(arm["returns"]):
            records.append(return_read(r, entry, intervals, views, q, slots))
        total_energy[k] = [
            sum(v["energy_interval"][i] for v in records) for i in range(2)
        ]
        estimated[k] = dict(quiet_pair_retention=training, native_retention=sel)
        all_rows[k] = records
    assert (
        estimated["redraw"]["quiet_pair_retention"][1]
        < estimated["single"]["quiet_pair_retention"][0]
    )
    assert (
        estimated["single"]["quiet_pair_retention"][1]
        < estimated["double"]["quiet_pair_retention"][0]
    )
    control = data["arms"]["single"]["double_report_control"]
    assert control[0] == sum(control) == 2**15 and sum(control[1:]) == 0
    joined = data["joined"]
    joined_read = return_read(
        joined["receiver"],
        joined,
        [
            estimated["single"]["native_retention"],
            estimated["single"]["quiet_pair_retention"],
        ],
        views,
        q,
        slots,
    )
    m = sum(-log(b[1]) for b in one)
    second = sum(log(b[0]) ** 2 for b in one)
    c = second / m
    storage_floor = m * response(c, 23) / c
    measured_fresh = sum(v["observed"][1] for v in all_rows["redraw"])
    assert (
        measured_fresh >= storage_floor
        and total_energy["redraw"][1] >= 8.5 * storage_floor
    )
    return dict(
        retention=estimated,
        stopped=all_rows,
        aggregate_energy=total_energy,
        joined=joined_read,
        fresh_aperture=dict(
            first_lower=m,
            second_upper=second,
            lower_paid_cells=storage_floor,
            lower_energy=8.5 * storage_floor,
        ),
        trials_in_pair=sum(data["arms"]["single"]["pairs"]["1"]),
    )


def return_read(r, entry, intervals, views, qs, slots):
    assert r == entry["receiver"] and entry["appointments"] >= entry["enrolled"]
    n, k = entry["enrolled"], entry["paid"]
    out = CI(k, n)
    ql, qh = endpoints(qs)
    lo, hi = endpoints(views[r])
    predicted = []
    for sl, sh in intervals:
        band = [
            max(0.0, stopped(sh, ql, lo, slots) - 1e-9),
            min(1.0, stopped(sl, qh, hi, slots) + 1e-9),
        ]
        assert intersects(out, band), (r, out, band)
        predicted.append(band)
    assert all(el["quiet_dark"] == 0 for el in entry["phase"])
    # On a vacant written contact the two energies are 8 and 9. At the
    # pi delay the dark rail reads the weight on 9. Both joint counts
    # share their original-start denominator and include every quiet trial.
    for el, p in zip(entry["phase"], ((3 + cos(pi / 8)) / 4, 0.5), strict=True):
        assert CI(el["paid_dark"], k)[0] <= p <= CI(el["paid_dark"], k)[1]
    odd = CI(entry["phase"][1]["paid_dark"], n)
    energy = [8 * out[i] + odd[i] for i in range(2)]
    assert intersects(energy, [8.5 * x for x in predicted[0]])
    return dict(
        paid=k,
        enrolled=n,
        observed=out,
        predicted_from_contact=predicted[0],
        predicted_from_quiet_pair=predicted[1],
        energy_per_start=(8 * k + entry["phase"][1]["paid_dark"]) / n,
        energy_interval=energy,
    )


def astronomy(data, forecasts):
    fit = read(PARENT / "galaxies.json")["a0.8/v4/L23/finite"]
    maps = read(PARENT / "maps.json")
    assert fits_equal(fit, forecasts["fits"]["fresh"])
    measured = forecasts["fits"]["measured_lifetime"]
    assert (measured["m0"], measured["rho"]) == (
        fit["emitter_mass_msun"],
        fit["density_coefficient"],
    )
    disk = forecasts["disks"]
    assert set(disk["galaxies"]) == set(maps["maps"]) and len(disk["galaxies"]) == 10
    recalculated = {}
    for case in forecasts["fits"]:
        matches = 0
        held = 0
        for name, row in disk["galaxies"].items():
            obs = maps["maps"][name]
            speeds = row[case]["predicted_kms"]
            coincidences = sum(
                abs(v - o) <= 2 * e
                for v, o, e in zip(
                    speeds, obs["observed_kms"], obs["error_kms"], strict=True
                )
            )
            assert coincidences == row[case]["summary"]["within_2"]
            if name != "NGC3198":
                matches += coincidences
                held += len(speeds)
        assert matches == disk["held"][case]["within_2"] and held == 332
        recalculated[case] = matches
    assert set(data["clusters"]) == set(data["xcop_sample"]) & set(
        data["lensing_apertures"]
    )
    assert len(data["xcop_sample"]) == 12 and len(data["lensing_apertures"]) == 100
    exact = proof["certify"](data, HERE)
    nominal = apertures["cluster_bounds"](data, fit)
    for name, c in exact.items():
        assert c["centre_distance_upper_kpc"] >= nominal[name]["centre_separation_kpc"]
        cc = forecasts["clusters"][name]
        for history, fit_key in (
            ("fresh", "fresh"),
            ("renewed", "measured_lifetime"),
            ("fixed", "same_scale_fixed"),
        ):
            sphere = cc["cases"][fit_key]
            central = sphere["xray_center_msun"]
            assert (
                sphere["centre_and_kernel_range_msun"][0]
                <= central
                <= sphere["centre_and_kernel_range_msun"][1]
            )
            assert c["cases"][history + "_smooth"]["enclosed_lower_msun"] <= central
            assert (
                nominal[name]["cases"]["nominal"][history]["total_lower_msun"]
                <= sphere["centre_and_kernel_range_msun"][1]
            )
        co = cc["cases"]
        assert (
            co["same_scale_fixed"]["xray_center_msun"]
            <= co["measured_lifetime"]["xray_center_msun"]
            <= co["fresh"]["xray_center_msun"]
        )
    bands = orbits["certify"](maps, fit)
    for name, check in bands["galaxies"].items():
        intervals = check["speed_squared_interval_in_1e3_kms_squared"]
        for key in ("fresh", "measured_lifetime", "same_scale_fixed"):
            speeds = disk["galaxies"][name][key]["predicted_kms"]
            assert all(
                lo <= 1000 * v * v <= hi
                for (lo, hi), v in zip(intervals, speeds, strict=True)
            )
    return dict(
        held_counts=recalculated,
        finite_integer_certificates=exact,
        apertures=nominal,
        all_lifetimes_orbit_enclosures=bands,
    )


def fits_equal(fit, other):
    return (other["m0"], other["rho"]) == (
        fit["emitter_mass_msun"],
        fit["density_coefficient"],
    )


def run():
    for name in ("records.json", "inputs.json", "forecasts.json"):
        assert (HERE / name).is_file()
    f = read(HERE / "forecasts.json")
    for name, path in (
        ("inputs.json", HERE / "inputs.json"),
        ("maps.json", PARENT / "maps.json"),
        ("galaxies.json", PARENT / "galaxies.json"),
    ):
        assert sha256(path.read_bytes()).hexdigest() == f["input_sha256"][name]
    return dict(
        native=native(read(HERE / "records.json")),
        astronomy=astronomy(read(HERE / "inputs.json"), f),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    result = run()
    path = HERE / "analysis.json"
    if args.write:
        path.write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
    else:
        assert result == read(path)
    print("Quiet-pair retention", result["native"]["retention"])
    print("Held ring counts", result["astronomy"]["held_counts"])
    sky_bounds = result["astronomy"]["all_lifetimes_orbit_enclosures"]
    print(
        "Held radii below and above for every lifetime:",
        sky_bounds["held_below"],
        sky_bounds["held_above"],
        "of",
        sky_bounds["held_rings"],
    )
    print(
        "Equal radial mass, two directional counts:",
        sky_bounds["fixed_radial_inventory_angular_control"],
    )
    print(
        "Integer lower mass / widened lens upper (fresh, measured lifetime, persistent)"
    )
    for key, rr in result["astronomy"]["finite_integer_certificates"].items():
        print(
            key,
            [
                rr["cases"][k + "_smooth"]["ratio_lower_1e4"] / 1e4
                for k in ("fresh", "renewed", "fixed")
            ],
        )
