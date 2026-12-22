"""Reduce free currents, stopped energies and remote counts with all source starts retained."""

import argparse
import hashlib
import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
if __package__:
    from . import calibration as cal
else:
    sys.path.insert(0, str(HERE))
    import calibration as cal


def result(value, error):
    return [value - error, value + error]


def difference(a, b):
    return a[0] - b[0], a[1] + b[1]


def contains(estimate, truth):
    x, dx = estimate
    assert abs(x - truth) <= dx, (x, dx, truth)
    return result(x, dx)


def binomial_angle(count, n):
    # Invert the two KL–Chernoff bounds in probability, then convert to angle.
    value = count / n
    limit = math.log(2 * cal.COMPARISONS / cal.ALPHA) / n
    ends = []
    for boundary in (0.0, 1.0):
        outer, inner = boundary, value
        for _ in range(56):
            p = (outer + inner) / 2
            if p == value:
                break
            k = (value * math.log(value / p) if value and p else 0.0) + (
                (1 - value) * (math.log1p(-value) - math.log1p(-p))
                if value < 1 and p < 1
                else 0.0
            )
            if k > limit:
                outer = p
            else:
                inner = p
        p = max(0.0, min(1.0, outer + (-1 if boundary == 0 else 1) * 2 * cal.GRID))
        ends.append(math.asin(math.sqrt(p)))
    return ends


def stopped(read, n, terms, clock, support):
    hist = {int(e): c for e, c in read.items()}
    assert cal.count_total(list(hist.values())) == n and set(hist) <= set(support)
    mean = terms * sum(e * c for e, c in hist.items()) / n
    span = max(support) - min(support)
    return mean, terms * span * (cal.radius(n) + 34 * clock + 64 * cal.GRID)


def receiver_counts(run, arm, tag, n):
    rows = run["right_and_terminal"]
    assert sum(map(cal.count_total, rows)) == n and all(len(r) == 3 for r in rows)
    if arm in ("sparse", "dense"):
        pubs = run["publication_counts"]
        assert cal.count_total(pubs) == n and pubs[4] == 0
        assert [sum(r) for r in rows] == [pubs[0] + pubs[2], pubs[1] + pubs[3]]
    else:
        expected = 1 if arm == "mobile" else int(arm) % 2
        assert sum(rows[1 - expected]) == 0 and not run["publication_counts"]
    return list(map(sum, zip(*rows, strict=True))) if tag is None else rows[tag]


def current(raw, phase, arm, tag, clock):
    n = raw["starts"]
    width = 140 if arm == "mobile" else 38
    values, bare_end = {}, []
    for time, runs in zip(raw["times"], phase[arm], strict=True):
        arms = []
        for i in (0, 2):
            x, dx = cal.signed(receiver_counts(runs[i], arm, tag, n))
            arms.append((x, dx))
            positions = receiver_counts(runs[i + 1], arm, tag, n)
            if time == raw["end"]:
                bare_end.append([v / sum(positions) for v in positions])
        # On a real launch the phase-odd signal vanishes at the zero appointment.
        # Keep a measured imaginary current on each launch and every outside event.
        trunc = (
            4 * math.exp(6 * time) * (6 * time) ** 8 / math.factorial(8)
            if arm == "mobile"
            else 0
        )
        v, dv = difference(*arms)
        values[time] = (v / 2, dv / 2 + width * clock + trunc + 2e-10)
    contains(values[0], 0)
    h, end = raw["short"], raw["end"]
    u, du = values[h]
    v, dv = values[2 * h]
    derivative = ((8 * u - v) / (6 * h), (8 * du + dv) / (6 * h) + width**5 * h**4 / 18)
    mid = [values[t] for t in raw["midpoints"]]
    scale = end / (2 * len(mid))
    integral = (
        scale * sum(v[0] for v in mid),
        scale * sum(v[1] for v in mid) + width**2 * end**3 / (48 * len(mid) ** 2),
    )
    return derivative, integral, bare_end


def remote(data, key, q, forecast, meter, odds, clock):
    reader = data["boards"][key]["readers"][q]
    n = data["starts"]
    verified = 0
    snapshots = {}
    for arm, series in reader["distant"].items():
        for j, (t, tagged) in enumerate(zip(data["free"], series, strict=True)):
            assert sum(map(cal.count_total, tagged)) == n
            for tag, row in enumerate(tagged):
                m = sum(row)
                if not m:
                    assert arm not in ("sparse", "dense") and int(arm) % 2 != tag
                    continue
                assert len(row) == 2
                if arm in ("dense", "sparse"):
                    w, dw = odds[arm][tag]
                    p0, p1 = (forecast[str(i + tag)][j] for i in (0, 2))
                else:
                    w, dw = 0, 0
                    p0 = p1 = forecast[arm][j]
                pred = w * p1 + (1 - w) * p0
                # For a pure mask ||ΔH|| ≤ 6Δg+Δλ. A fixed source mixture
                # has a common purification, so the same probability-angle bound holds.
                angle_error = (
                    t * (6 * meter["exchange_radius"] + meter["rest_per_link_radius"])
                    + 38 * clock
                )
                additive = dw * abs(p1 - p0) + 1e-10
                lo = math.asin(math.sqrt(max(0, pred - additive))) - angle_error
                hi = math.asin(math.sqrt(min(1, pred + additive))) + angle_error
                measured = binomial_angle(row[1], m)
                assert measured[0] <= hi and measured[1] >= lo, (key, q, arm, tag, t)
                if t == 4 and arm in ("dense", "sparse"):
                    snapshots[f"{arm}/{tag}"] = dict(
                        predicted=pred,
                        observed=row[1] / m,
                        observed_interval=[math.sin(x) ** 2 for x in measured],
                    )
                verified += 1
    return dict(held_comparisons=verified, at_four=snapshots)


def run():
    raw, clocks, predictions = [
        json.loads((HERE / f).read_bytes())
        for f in ("records.json", "clocks.json", "forecast.json")
    ]
    for f, digest in predictions["inputs_sha256"].items():
        assert hashlib.sha256((HERE / f).read_bytes()).hexdigest() == digest
    cali = cal.calibrate(raw, clocks)
    n = raw["starts"]
    assert raw["native_marked_columns"] == 32 and predictions["times"] == raw["free"]
    time_err = cal.clock_error(raw["clocks"], raw["times"], raw["clock_starts"])
    far_err = cal.clock_error(raw["distant_clocks"], raw["free"], raw["clock_starts"])
    spec_err = cal.clock_error(
        raw["standard_clocks"], [math.pi / 2, math.pi], raw["clock_starts"]
    )
    excess = 51 / 512
    charge = excess * math.log(307 / 205)
    odds = cali["odds"]
    odds1 = difference(odds["sparse"][1], odds["dense"][1])
    contains(odds1, excess)
    odds0 = difference(odds["sparse"][0], odds["dense"][0])
    contains(odds0, -excess)
    sparse, dense = [
        [v / n for v in map(sum, zip(*raw["publications"][arm], strict=True))]
        for arm in ("sparse", "dense")
    ]
    measured_charge = sum(
        (s - d) * math.log(s) for s, d in zip(sparse, dense, strict=True)
    )
    # All four frequencies are in [0.19,0.31]; bound each partial derivative
    # of (s-d)log s on the simultaneous source intervals.
    assert all(0.19 + cal.radius(n) < x < 0.31 - cal.radius(n) for x in sparse + dense)
    charge_interval = contains((measured_charge, 20 * cal.radius(n)), charge)
    panels = {}
    for key, board in raw["boards"].items():
        _, k = map(int, key.split("_"))
        assert board["degrees"][0] == board["degrees"][1]
        measurements, tagged, fractions = {}, [], []
        for name, bank in board["readers"].items():
            q = int(name)
            c = cali["boards"][key][name]
            standard = bank["standards"]
            a, b = k * q * q + 0.5, 4 * k * q + (1 + int(q == 2)) / 2
            rest = stopped(
                standard["rest"], n, standard["rest_terms"], spec_err, (0, k * q * q)
            )
            rest_ci = contains(rest, 6 * k * q * q)
            park = stopped(
                standard["parked_write_energy"], n, 1, spec_err, (4 * k, 4 * k + 1)
            )
            mobile_energy = stopped(
                standard["mobile_source_energy"],
                n,
                standard["source_terms"],
                spec_err,
                (4 * k, 4 * k + 1),
            )
            static = {}
            for label, (x, y) in standard["phase"].items():
                h = [
                    stopped(z, n, standard["phase_terms"], spec_err, range(34))
                    for z in (y, x)
                ]
                static[label] = difference(*h)
            samples = {}
            for arm in bank["phase"]:
                for tag in (
                    (0, 1, None)
                    if arm in ("sparse", "dense")
                    else (1 if arm == "mobile" else int(arm) % 2,)
                ):
                    samples[arm, tag] = current(raw, bank["phase"], arm, tag, time_err)

            def contrast(arm1, arm0, tag, index=0):
                return difference(samples[arm1, tag][index], samples[arm0, tag][index])

            dmark = contrast("3", "1", 1)
            dmass = contrast("mobile", "1", 1)
            dd = contrast("sparse", "dense", 1)
            ci = contains(dd, excess * a)
            bci = contains(dmass, b)
            assert ci[0] > 0 and bci[0] > 0
            fractions.append([ci[0] / bci[1], ci[1] / bci[0]])
            tagged.append(dd)
            integral = {
                str(tag): result(*contrast("sparse", "dense", tag, 1))
                for tag in (0, 1, None)
            }
            assert integral["1"][0] > 0 and integral["0"][1] < 0
            measurements[name] = dict(
                rest_energy=rest_ci,
                parked_energy=contains(park, 4 * k + 0.5),
                mobile_energy=contains(mobile_energy, 24 * k + board["degrees"][2] / 2),
                removed_clock_over_rest=[
                    (c["rest_per_link"] - c["rest_per_link_radius"]) / rest_ci[1],
                    (c["rest_per_link"] + c["rest_per_link_radius"]) / rest_ci[0],
                ],
                calibrated_write_slope=contains(dmark, a),
                calibrated_mobile_slope=bci,
                independent_stopped_write=contains(
                    difference(static["3"], static["1"]), a
                ),
                independent_stopped_mobile=contains(
                    difference(static["mobile"], static["1"]), b
                ),
                tagged_slope=ci,
                other_tag=contains(contrast("sparse", "dense", 0), -excess * a),
                unconditional_slope=contains(contrast("sparse", "dense", None), 0),
                per_original_tag_one_slope=excess * a / 2,
                integrated_inward_current=integral,
                ordinary_equivalent=fractions[-1],
                source_predicted_slope_from_modular_charge=a
                * charge
                / math.log(307 / 205),
                bare_arm_endpoints={
                    arm: samples[arm, 1][2]
                    for arm in ("1", "3", "mobile", "sparse", "dense")
                },
                distant=remote(
                    raw,
                    key,
                    name,
                    predictions["pure_mask_arrival_probabilities"][key][name],
                    c,
                    odds,
                    far_err,
                ),
            )
        assert fractions[0][1] < fractions[1][0]
        witness = difference(tagged[1], (2 * tagged[0][0], 2 * tagged[0][1]))
        ci = contains(witness, excess * (2 * k - 0.5))
        assert ci[0] > 0
        panels[key] = dict(readers=measurements, ordinary_double_witness=ci)
    return dict(
        original_starts_per_setting=n,
        simultaneous_coverage=1 - cal.ALPHA,
        source_odds=cali["odds"],
        modular_derivative_nats=charge_interval,
        exact_tag_excess=excess,
        exact_modular_derivative_nats=charge,
        supported_clocks=cali["supported_clocks"],
        kinetic_and_rest_clocks=cali["boards"],
        boards=panels,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    analysis = run()
    out = HERE / "analysis.json"
    if args.write:
        out.write_text(json.dumps(analysis, indent=2, allow_nan=False) + "\n")
    else:
        saved = json.loads(out.read_bytes())

        # Published intervals carry far less than a last binary digit of precision.
        def compare(a, b):
            if isinstance(a, dict):
                assert a.keys() == b.keys()
                for k in a:
                    compare(a[k], b[k])
            elif isinstance(a, (tuple, list)):
                for u, v in zip(a, b, strict=True):
                    compare(u, v)
            elif isinstance(a, float):
                assert math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-14)
            else:
                assert a == b

        compare(analysis, saved)
    for key, panel in analysis["boards"].items():
        print(
            key,
            "tagged ordinary-equivalent mass intervals",
            [r["ordinary_equivalent"] for r in panel["readers"].values()],
            "two-reader witness",
            panel["ordinary_double_witness"],
        )
