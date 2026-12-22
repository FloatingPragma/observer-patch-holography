"""Portable raw-count reduction of the registered relay experiment (standard library)."""

import argparse
from fractions import Fraction as Q
import json
from math import isclose, log, sqrt
from pathlib import Path


def release(bounds):
    lo, hi = zip(*bounds, strict=True)
    return [
        (sum(x * x for x in lo[1:]) - 12) / hi[0] ** 2 - 12,
        (sum(x * x for x in hi[1:]) - 12) / lo[0] ** 2 - 12,
    ]


def routes(bank, arms_legs, contact_bounds=None):
    n = bank["completed_per_route"]
    assert n == 2**32
    by_pair = {}
    for row in bank["routes"]:
        key = (row["start"], row["end"])
        options = by_pair.setdefault(key, [])
        lo = hi = row["blank"]
        paid = row["paid_legs"]
        if paid:
            assert [i for i, _ in paid] == [1, 3, 6, 7]
        for i, failures in paid:
            tries = n + failures
            assert 0 <= failures <= 31 * n
            if contact_bounds is None:
                rate = n / tries
                e = sqrt(log(2 * arms_legs * 32 * n / 0.01) / (2 * tries))
                left, right = rate - e, rate + e
            else:
                left, right = contact_bounds[i]
            lo += 1 / right
            hi += 1 / left
        options.append((lo, hi))
    assert len(by_pair) == 13 and next(iter(by_pair)) == (913, 337)
    assert all(len(pair) == 2 for pair in by_pair.values())
    return release(
        [
            (min(x[0] for x in pair), min(x[1] for x in pair))
            for pair in by_pair.values()
        ]
    )


def same(left, right):
    assert len(left) == len(right)
    assert all(
        isclose(a, b, abs_tol=2e-11, rel_tol=0)
        for a, b in zip(left, right, strict=True)
    )


def overlap(left, right):
    return max(left[0], right[0]) <= min(left[1], right[1])


def verify(receipt):
    arms = receipt["arms"]
    assert set(arms) == {
        "unloaded",
        "repaired",
        "ordinary_match",
        "same_appointment",
        "separate_appointments",
    }
    n = receipt["local_shots"]
    trials = receipt["local_comparisons"]
    assert (n, trials, receipt["ordinary_challenge"]) == (2**36, 402, [240, 720])
    ranges = receipt["measured_additions"]
    assert ranges == [0, 32, 480]
    legs = sum(
        len(row["paid_legs"])
        for a in arms.values()
        for v in a["held"].values()
        for row in v["held_receiver"]["routes"]
    )
    assert legs == receipt["exterior_route_legs"] == 780
    eps = sqrt(log(2 * trials / 0.01) / (2 * n)) + 1e-12
    k0, k1 = (k / n for k in receipt["partial_head_calibration"])
    assert abs(k0 - 5 / 14) <= eps and abs(k1 - 379 / 1078) <= eps
    assert k0 - k1 > 2 * eps
    t, u = [[Q(s) for s in tab] for tab in receipt["two_head_reference"]]
    assert t == [Q(x, 28) for x in (3, 11, 7, 7)] and u == [
        Q(x, 28) for x in (5, 9, 5, 9)
    ]
    logs = [-log(float(v)) for v in t]
    middle = (max(logs) + min(logs)) / 2
    gain = sum(float(y - x) * score for x, y, score in zip(t, u, logs, strict=True))
    readings = {}
    for name, arm in arms.items():
        low, high = arm["inputs"]["pass_counts"]
        direct_rates = []
        for i, (x, y) in enumerate(zip(low, high, strict=True)):
            f = Q(arm["exact_repaired_fractions"][i])
            b = 8 * (y - x) / n
            choices = [
                (o - s) / (o - r)
                for o in (k0 - eps, k0 + eps)
                for r in (k1 - eps, k1 + eps)
                for s in (b - 16 * eps, b + 16 * eps)
            ]
            assert min(choices) <= f <= max(choices)
            same(arm["dose_fractions"][i], [min(choices), max(choices)])
            cells = arm["inputs"]["four_head_counts"][i]
            assert len(cells) == 4 and sum(cells) == n and min(cells) >= 0
            k = sum(
                (c / n - float(z)) * (score - middle)
                for c, z, score in zip(cells, t, logs, strict=True)
            )
            ek = eps * sum(abs(score - middle) for score in logs) + 1e-13
            same(arm["modular_nats"][i], [k - ek, k + ek])
            assert abs(k - float(f) * gain) <= ek
            h = arm["inputs"]["target_partial"][i] / n
            p0 = 3 / 14 + (5 / 14) / 4
            delta = 101 / 462 + (379 / 1078) / 4 - p0
            center = p0 + delta * k / gain + h / 4
            spread = abs(delta) * ek / gain + eps / 4
            direct_rates.append([center - spread, center + spread])
        readings[name] = {}
        for d in ranges:
            row = arm["held"][str(d)]
            a = (d - 240) / 480
            ps = [((1 - a) * x + a * y) / n for x, y in zip(low, high, strict=True)]
            error = (abs(1 - a) + abs(a)) * eps
            bounds = [[v - error, v + error] for v in ps]
            assert all(
                abs(h / n - p) <= error + eps
                for h, p in zip(row["pass_counts"], ps, strict=True)
            )
            receiver = row["held_receiver"]
            forecast = routes(receiver, legs, bounds)
            observed = routes(receiver, legs)
            same(row["input_forecast"], forecast)
            same(receiver["release_interval"], observed)
            assert overlap(forecast, observed)
            if d == 0:
                local = routes(receiver, legs, direct_rates)
                same(arm["two_local_readers_zero_forecast"], local)
                assert overlap(local, observed)
            readings[name][d] = observed
    resolved = {
        str(d): not overlap(readings["repaired"][d], readings["ordinary_match"][d])
        for d in ranges
    }
    assert resolved == receipt["repaired_vs_matched_exterior_resolved"]
    assert resolved == {"0": False, "32": False, "480": True}
    rr = receipt["unrestricted"]
    assert rr["ranges"] == [26, 25, 27, 27, 27, 27, 27, 27, 27, 27, 27, 27, 25]
    assert (
        release([(Q(x), Q(x)) for x in rr["ranges"]])[0] == Q(rr["release"]) == Q(8, 13)
    )
    print(
        json.dumps(
            dict(
                modular_nats_per_repaired=gain,
                resolving_additions=[480],
                repaired_480=readings["repaired"][480],
                ordinary_480=readings["ordinary_match"][480],
                settings=len(arms) * len(ranges),
                unrestricted_release=rr["release"],
            ),
            sort_keys=True,
        )
    )


if __name__ == "__main__":
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    default = (
        here / "records.json"
        if (here / "records.json").is_file()
        else here / "data/relay_population.json"
    )
    parser.add_argument("receipt", type=Path, nargs="?", default=default)
    verify(json.loads(parser.parse_args().receipt.read_bytes()))
