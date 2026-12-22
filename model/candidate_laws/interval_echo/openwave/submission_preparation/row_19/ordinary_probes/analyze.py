"""Reduce the recorded count banks. Saved separating weights replay with Python alone."""

import argparse
from hashlib import sha256
import json
from math import acos, asin, log, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
N = 2**48
L = log(2 * 200000 / 0.01)
W = sqrt(L / (2 * N))
NUMERIC = 5e-9
CHI = (1, -1, -1, 1)
WORDS = ("00", "01", "10", "11")
PHASE = (1, -1, 0)
PRODUCT = tuple(a * b for a in PHASE for b in PHASE)
DIRECTION = (1, 0, 0, -1)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def sub(a, b):
    return a[0] - b[1], a[1] - b[0]


def mul(a, b):
    values = [x * y for x in a for y in b]
    return min(values), max(values)


def scale(a, v):
    return mul(a, (v, v))


def ratio(a, b):
    assert b[0] > 0 or b[1] < 0
    return mul(a, (1 / b[1], 1 / b[0]))


def mean(a):
    return (a[0] + a[1]) / 2


def total(intervals):
    out = (0.0, 0.0)
    for v in intervals:
        out = add(out, v)
    return out


def score(counts, values, dynamic=False):
    assert sum(counts) == N and len(counts) == len(values) and min(counts) >= 0
    x = sum(k * v for k, v in zip(counts, values)) / N
    err = (max(values) - min(values)) * (W + (NUMERIC if dynamic else 0))
    return x - err, x + err


def rare_bin(count):
    # Two-sided Bernstein, using p(1-p) <= min(p,1-p). Bound the unknown
    # variance by first solving the one-sided inequality for p and 1-p.
    p = count / N
    h, b = sqrt(2 * L / N), 2 * L / (3 * N)

    def upper(q):
        return q + b + h * h / 2 + h * sqrt(q + b + h * h / 4)

    radius = b + h * sqrt(min(upper(p), upper(1 - p))) + NUMERIC
    return max(0, p - radius), min(1, p + radius)


def arrival(counts):
    broad = score(counts, DIRECTION, True)
    narrow = sub(rare_bin(counts[0]), rare_bin(counts[3]))
    return max(broad[0], narrow[0]), min(broad[1], narrow[1])


def extract(bank):
    return {k: score(v, bank["scores"]) for k, v in bank["counts"].items()}


def choose_witness(observed, vertices, keys):
    import numpy as np
    from scipy.optimize import linprog

    rows = np.asarray([[mean(sub(observed[k], v[k])) for k in keys] for v in vertices])
    n = len(keys)
    A = np.c_[-rows * 1e6, rows * 1e6, np.ones(len(vertices))]
    A = np.vstack([A, np.r_[np.ones(2 * n), 0]])
    solution = linprog(
        np.r_[np.zeros(2 * n), -1],
        A_ub=A,
        b_ub=np.r_[np.zeros(len(vertices)), 1],
        bounds=[(0, None)] * (2 * n) + [(None, None)],
        method="highs",
    )
    assert solution.success
    c = np.round(solution.x[:n] - solution.x[n : 2 * n], 8)
    return {k: float(v) for k, v in zip(keys, c) if v}


def panel(p, kappa, saved=None):
    sensors = list(map(str, p["sensors"]))
    keys = p["sources"]
    energy = extract(p["source_energy"])
    for k, target in zip(keys, p["exact_calorimetric_means"]):
        assert energy[k][0] <= target <= energy[k][1]
    dE = {arm: sub(energy[arm], energy["dense"]) for arm in ("facing", "reversed")}
    allwork = {x: extract(b) for x, b in p["work"].items()}
    summed = {
        name: total(allwork[str(x)][name] for x in p["work_ports"]) for name in energy
    }
    paired = extract(p["paired_work"])
    covariance = {
        k: sub(paired[k], mul(allwork[sensors[0]][k], allwork[sensors[1]][k]))
        for k in paired
    }
    res = dict(energy_contrast=dE)
    dcov = {a: sub(covariance[a], covariance["dense"]) for a in dE}
    q = 4 * kappa + 0.5
    res["clock_covariance_change"] = dcov
    facing = p["rails_by_word"][-1]
    gains = [
        sub(allwork[x]["empty"], allwork[x]["at" + str(v)])
        for x, v in zip(sensors[:2], facing)
    ]
    q_measured = (max(g[0] for g in gains), min(g[1] for g in gains))
    assert q_measured[0] <= q <= q_measured[1]
    res["ordinary_clock_gain"] = q_measured
    res["energy_from_work_covariance"] = {
        a: ratio(scale(dcov[a], -2), q_measured) for a in dE
    }
    res["independently_paired_covariance"] = {
        a: sub(extract(b)["read"], mul(allwork[sensors[0]][a], allwork[sensors[1]][a]))
        for a, b in p["independent_work"].items()
    }
    res["work_census_change"] = {a: sub(summed[a], summed["dense"]) for a in dE}

    additions = [
        (k, "at" + str(v)) for k, pair in zip(WORDS, p["rails_by_word"]) for v in pair
    ]
    energies = [sub(energy[k], energy[v]) for k, v in additions]
    assert min(v[0] for v in energies) > 0 and dE["reversed"][0] > 0
    ordinary_census = [
        mul(dE["reversed"], ratio(sub(summed[k], summed[v]), e))
        for (k, v), e in zip(additions, energies)
    ]
    res["ordinary_work_census_hull"] = (
        min(i[0] for i in ordinary_census),
        max(i[1] for i in ordinary_census),
    )
    res["exact_visible_spectators"] = len(p["work_ports"])
    res["unchanged_single_frequencies_at_launch"] = p["spectators"]
    res["clock_appointments"] = {}
    observations = {}
    joint = {}
    independently = {}
    for t, data in p["readings"].items():
        z, y = (score((n, N - n), (1, -1), True) for n in data["timer"])
        lower = max(acos(min(1.0, z[1])), asin(y[0]))
        upper = min(acos(max(-1.0, z[0])), asin(y[1]))
        assert lower <= float(t) <= upper
        res["clock_appointments"][t] = (lower, upper)
        joint[t] = {
            name: score(v, PRODUCT, True) for name, v in data["joint_y"].items()
        }
        independently[t] = {
            name: score(v, PRODUCT, True) for name, v in data["independent_y"].items()
        }
        for x in sensors:
            for i, tag in enumerate(("X", "Y", "D")):
                observations[f"{x}/{t}/{tag}"] = {
                    name: (
                        arrival(banks[i]) if i == 2 else score(banks[i], PHASE, True)
                    )
                    for name, banks in data["ports"][x].items()
                }
    primary = joint[str(1 / 16)]
    gain = total(scale(primary[w], v) for w, v in zip(WORDS, CHI))
    res["two_clock_gain"] = gain
    estimate = {a: ratio(sub(primary[a], primary["dense"]), gain) for a in dE}
    res["change_in_joint_facing_probability"] = estimate
    res["energy_from_finite_clocks"] = {
        a: mul(scale(estimate[a], -2), q_measured) for a in dE
    }
    distance_gains = {
        key: total(scale(val[w], c) for w, c in zip(WORDS, CHI))
        for key, val in observations.items()
        if key.endswith("/D")
    }
    res["arrivals"] = {}
    for key, g in distance_gains.items():
        row = {}
        for a in dE:
            forecast = mul(estimate[a], g)
            measured = sub(observations[key][a], observations[key]["dense"])
            discrepancy = sub(measured, forecast)
            assert discrepancy[0] <= 0 <= discrepancy[1]
            row[a] = dict(forecast=forecast, held=measured)
        res["arrivals"][key] = row
    res["finite_repairing_control"] = {}
    for a in dE:
        t = str(1 / 16)
        # At positive delay the individual marginal clock means may drift.
        # A randomly re-paired bank therefore reads their product at that delay.
        predicted = mul(
            observations[f"{sensors[0]}/{t}/Y"][a],
            observations[f"{sensors[1]}/{t}/Y"][a],
        )
        rem = sub(independently[t][a], predicted)
        assert rem[0] <= 0 <= rem[1]
        res["finite_repairing_control"][a] = dict(
            repaired_minus_product=rem,
            paired_minus_repaired=sub(joint[t][a], independently[t][a]),
        )
    observed = {k: sub(v["reversed"], v["dense"]) for k, v in observations.items()}
    vertices = [
        {
            i: mul(dE["reversed"], ratio(sub(o[k], o[v]), e))
            for i, o in observations.items()
        }
        for (k, v), e in zip(additions, energies)
    ]
    res["ordinary_probes"] = {}
    for group, fields in {
        "clocks_and_flight": list(observations),
        "flight_only": [i for i in observations if i.endswith("/D")],
        "exterior_flight": [
            i
            for i in observations
            if i.startswith(sensors[-1] + "/") and i.endswith("/D")
        ],
        "mean_near_cosine": [f"{x}/{1 / 8}/X" for x in sensors[:2]],
        "mean_near_flight": [f"{x}/{1 / 8}/D" for x in sensors[:2]],
    }.items():
        if group.startswith("mean_near_"):
            weights = {k: 0.5 for k in fields}
        else:
            weights = (
                choose_witness(observed, vertices, fields)
                if saved is None
                else saved[group]["weights"]
            )
        assert (
            set(weights) <= set(fields) and sum(map(abs, weights.values())) <= 1.000001
        )

        def projection(points):
            return total(scale(points[key], v) for key, v in weights.items())

        held = projection(observed)
        ordinary = [projection(v) for v in vertices]
        res["ordinary_probes"][group] = dict(
            weights=weights,
            observed=held,
            positive_ordinary_hull=[
                min(v[0] for v in ordinary),
                max(v[1] for v in ordinary),
            ],
            certified_separation=held[0] - max(v[1] for v in ordinary),
        )
    # Independent positive control with the same sensors and ordinary stocks.
    ord_residual = []
    left, right = (
        "at" + str(p["rails_by_word"][0][0]),
        "at" + str(p["rails_by_word"][3][1]),
    )
    for val in [energy, summed, *observations.values()]:
        expected = scale(
            add(sub(val["00"], val[left]), sub(val["11"], val[right])), 1 / 64
        )
        error = sub(sub(val["ordinary_excess"], val["ordinary_base"]), expected)
        assert error[0] <= 0 <= error[1]
        ord_residual.append(error)
    res["ordinary_positive_control_channels"] = len(ord_residual)
    for a in dE:
        for key in ("energy_from_work_covariance", "energy_from_finite_clocks"):
            residual = sub(dE[a], res[key][a])
            assert residual[0] <= 0 <= residual[1]
    return res


def run(counts, saved=None):
    data = json.loads(counts.read_bytes())
    assert (data["trials"], data["confidence"], data["comparison_budget"]) == (
        N,
        0.99,
        200000,
    )
    out = {
        k: panel(
            v,
            int(k.split("/")[1]),
            None if saved is None else saved[k]["ordinary_probes"],
        )
        for k, v in data["panels"].items()
    }
    return dict(counts_sha256=sha256(counts.read_bytes()).hexdigest(), panels=out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--counts", type=Path, default=HERE / "counts.json")
    parser.add_argument("--results", type=Path, default=HERE / "analysis.json")
    args = parser.parse_args()
    saved = None if args.write else json.loads(args.results.read_bytes())
    result = run(args.counts, None if saved is None else saved["panels"])
    result = json.loads(json.dumps(result))
    if args.write:
        args.results.write_text(json.dumps(result, indent=1) + "\n")
    else:
        assert result == saved
    for name, p in result["panels"].items():
        print(
            name,
            "positive energy",
            p["energy_contrast"]["reversed"],
            "native flight separation",
            p["ordinary_probes"]["flight_only"]["certified_separation"],
        )
