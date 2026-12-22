"""Enclose all observable mass, tracer and bond comparisons on one confidence event."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def probability(k, n, budget, alpha):
    """Invert binomial Bernstein bounds on the observed count and its complement."""
    assert type(k) is int and 0 <= k <= n
    L = log(4 * budget / alpha)
    a, b = sqrt(2 * L / n), 2 * L / (3 * n)

    def ends(x):
        lo = (2 * max(0, x - b) / (sqrt(a * a + 4 * max(0, x - b)) + a)) ** 2
        hi = ((a + sqrt(a * a + 4 * (x + b))) / 2) ** 2
        return lo, hi

    lo, hi = ends(k / n)
    lbar, hbar = ends((n - k) / n)
    return (max(0, max(lo, 1 - hbar) - 3e-15), min(1, min(hi, 1 - lbar) + 3e-15))


def times(c, x):
    return (c * x[0], c * x[1]) if c >= 0 else (c * x[1], c * x[0])


def add(*args):
    return tuple(map(sum, zip(*args, strict=True)))


def sub(x, y):
    return add(x, times(-1, y))


def overlap(x, y):
    return x[0] <= y[1] and y[0] <= x[1]


def profiles(panel, bank, count, limits, time):
    raw = bank["selected_double"]
    assert all(
        len(s) == 2
        and all(len(b) == 3 and all(type(v) is int and v >= 0 for v in b) for b in s)
        for s in raw
    )
    assert sum(sum(b) for s in raw for b in s) == count
    k = 4 * panel["kappa"]
    output = []
    occupied = bonds = 0
    for i, (s, C, w, odd, meter) in enumerate(
        zip(raw, panel["cap"], panel["seams"], bank["odd"], bank["energy"], strict=True)
    ):
        occupied += sum(map(sum, s))
        bonds += sum(s[1])
        N = times(2, limits(occupied))
        B = limits(bonds)
        K = times(w, limits(odd))
        E = times(C, limits(meter))
        inward = sum(b[0] for b in raw[i + 1]) if i + 1 < len(raw) else 0
        outward = sum(b[2] for b in s)
        surface = (
            times(k, sub(limits(inward), limits(outward)))
            if i + 1 < len(raw)
            else (0.0, 0.0)
        )
        predicted = add(times(6 * k, N), times(-2 * k, B), K, surface)
        assert overlap(E, predicted), (time, i, E, predicted)
        output.append(dict(key=[time, i], N=N, E=E, B=B, K=K, surface=surface))
    return output


def midpoint(box):
    return (box[0] + box[1]) / 2


def order(history):
    # For each strict tracer comparison, both measured energies must be
    # ordered. E(lambda) = E(mid-seam) - lambda * boundary correction.
    best = {k: None for k in ("symmetric", "occupied_endpoint", "both")}
    allowed = [0.0, 1.0]
    tested = 0
    for a in history:
        for b in history:
            if a["N"][1] >= b["N"][0]:
                continue
            tested += 1
            lo = a["E"][0] - b["E"][1]
            slope = b["surface"][0] - a["surface"][1]
            if slope > 0:
                allowed[1] = min(allowed[1], -lo / slope)
            elif slope < 0:
                allowed[0] = max(allowed[0], -lo / slope)
            elif lo > 0:
                allowed = [1.0, 0.0]
            for key, gap in (
                ("symmetric", lo),
                ("occupied_endpoint", lo + slope),
                ("both", min(lo, lo + slope)),
            ):
                if gap > 0 and (best[key] is None or gap > best[key]["energy_lower"]):
                    best[key] = dict(
                        fewer=a["key"],
                        more=b["key"],
                        fewer_N=a["N"],
                        more_N=b["N"],
                        fewer_E=a["E"],
                        more_E=b["E"],
                        tracer_separation=b["N"][0] - a["N"][1],
                        energy_lower=gap,
                    )
    # A constructive upper bound fixes horizontal positions at their interval
    # midpoints and computes the smallest vertical enlargement by a prefix maximum.
    groups = {}
    for p in history:
        x = midpoint(p["N"])
        lo, hi = groups.get(x, (-float("inf"), float("inf")))
        groups[x] = max(lo, p["E"][0]), min(hi, p["E"][1])
    slack = 0
    running = 0
    for x, (lo, hi) in sorted(groups.items()):
        running = max(running, lo)
        slack = max(slack, (running - hi) / 2)
    return dict(
        strict_comparisons=tested,
        best=best,
        remaining_boundary_weights=allowed if allowed[0] <= allowed[1] else None,
        feasible_midpoint_fit_extra_energy_per_read=slack,
    )


def binding(panel):
    assert panel["kappa"] == 8
    bounds = []
    for sharp in panel["sharp"]:
        d = sharp["moves"]
        mean = d / 2
        # Half the configuration Laplacian has spectrum in [0,12] here.
        radius = max(mean, 12 - mean)
        error = (radius + sqrt(d) / 2) ** 2 / 64**2
        bounds.append(error)
    assert [w["adjacent"] for w in panel["sharp"]] == [False, False, False, True]
    lo = (51 / 1024) * (1 - bounds[1] - bounds[2] - bounds[3])
    hi = (51 / 1024) * (1 + bounds[0])
    return dict(
        wrong_contact_probability_by_word=bounds, all_time_facing_excess=[lo, hi]
    )


def panel_result(panel, source):
    n = source["shots"]

    def limits(k):
        return probability(k, n, source["comparison_budget"], source["family_error"])

    histories = {}
    stock = binding(panel) if panel["kappa"] == 8 else None

    def decode(samples):
        all_rows = {}
        for stamp, arms in samples.items():
            for name, raw in arms.items():
                rows = profiles(panel, raw, n, limits, float(stamp))
                all_rows.setdefault(name, []).extend(rows)
            if stock:
                whole = {name: hist[-1] for name, hist in all_rows.items()}
                for w, delta in zip(
                    ("00", "01", "10", "11"),
                    stock["wrong_contact_probability_by_word"],
                    strict=True,
                ):
                    B = whole[w]["B"]
                    assert B[1] >= 1 - delta if w == "11" else B[0] <= delta
                for mount in ("facing", "reversed"):
                    diff = sub(
                        whole[mount + "/sparse"]["B"], whole[mount + "/dense"]["B"]
                    )
                    sign = 1 if mount == "facing" else -1
                    assert overlap(times(sign, diff), stock["all_time_facing_excess"])
        return all_rows

    histories = decode(panel["samples"])
    result = {}
    for name, history in histories.items():
        result[name] = {
            k: order([p for p in history if p["key"][0] in ts])
            for k, ts in (
                ("original", source["old_times"]),
                ("held", source["new_times"]),
                ("combined", source["old_times"] + source["new_times"]),
            )
        }
    parked = (
        {k: order(v) for k, v in decode(panel["frozen"]).items()}
        if panel["frozen"]
        else {}
    )
    assert all(v["best"]["symmetric"] is None for v in parked.values())
    comps = {}
    outside = {}
    for mount in ("facing", "reversed"):
        data = [
            [v for v in histories[mount + "/" + arm] if v["key"][0] == 12]
            for arm in ("sparse", "dense")
        ]
        a, b = [v[-1] for v in data]
        comps[mount] = {k: sub(a[k], b[k]) for k in ("N", "B", "K", "E")}
        outside[mount] = {
            k: sub(sub(a[k], data[0][0][k]), sub(b[k], data[1][0][k]))
            for k in ("N", "B", "K", "E", "surface")
        }
    return dict(
        binding=stock,
        comoving_order=result,
        frozen=parked,
        whole_board_at_12=comps,
        outside_at_12=outside,
    )


def run(source):
    return {k: panel_result(v, source) for k, v in source["panels"].items()}


def matching(source, matched):
    panel = source["panels"]["80/8"]
    n = matched["shots"]

    def limits(k):
        return probability(k, n, source["comparison_budget"], source["family_error"])

    by_target = {}
    for row in matched["measurements"].values():
        q = Q(row["target"])
        offset = Q(row["offset"])
        tick, counts = row["calibration"][-1]
        assert tick == row["tick"]
        weights = (Q(205, 1024), Q(307, 1024), Q(307, 1024), Q(205, 1024))
        forecast = 2 * sum(w * c for w, c in zip(weights, counts, strict=True)) / n
        assert abs(forecast - q - offset) < 6e-6
        for arm, bank in row["arms"].items():
            vals = profiles(panel, bank, n, limits, tick / matched["time_denominator"])
            selected = vals[row["cut"]]
            if arm == "reversed/sparse":
                assert selected["N"][1] < q if offset < 0 else selected["N"][0] > q
            by_target.setdefault(row["target"], {}).setdefault(arm, []).append(selected)
    result = {}
    for q, arms in by_target.items():
        primary = arms["reversed/sparse"]
        low = next(v for v in primary if v["key"][1] == 1 and v["N"][1] < Q(q))
        high = next(v for v in primary if v["key"][1] == 0 and Q(q) < v["N"][0])
        assert low["key"][0] > high["key"][0]
        delta = {k: sub(low[k], high[k]) for k in ("N", "B", "K", "surface", "E")}
        delta["occupied_energy"] = sub(delta["E"], delta["surface"])
        result[q] = dict(
            all_arms={a: order(v) for a, v in arms.items()},
            components=delta,
            early=high["key"],
            late=low["key"],
            lower_optical_mass_change=2 * delta["E"][0] / 780,
            lower_optical_mass_change_all_boundary_weights=2
            * min(delta["E"][0], delta["occupied_energy"][0])
            / 780,
        )
    return result


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--write", action="store_true")
    args = arg.parse_args()
    source = HERE / "records.json"
    matched = HERE / "matched.json"
    data = json.loads(source.read_bytes())
    output = dict(
        input_sha256={
            p.name: sha256(p.read_bytes()).hexdigest() for p in (source, matched)
        },
        panels=run(data),
        matched=matching(data, json.loads(matched.read_bytes())),
    )
    path = HERE / "analysis.json"
    if args.write:
        path.write_text(json.dumps(output, indent=1) + "\n")
    else:
        assert json.loads(json.dumps(output)) == json.loads(path.read_bytes())
    for name, panel in output["panels"].items():
        q = panel["comoving_order"]["reversed/sparse"]["held"]
        print(
            name,
            [
                (k, (v["fewer"], v["more"], v["energy_lower"]) if v else None)
                for k, v in q["best"].items()
            ],
        )
