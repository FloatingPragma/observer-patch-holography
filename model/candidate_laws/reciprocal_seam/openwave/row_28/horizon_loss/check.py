"""Infer the empty horizon entropy from losses and test the exterior law."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import factorial, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
RS = HERE.parents[2]
SOURCE = RS / "openwave/row_26/vacuum_release/resonant"
FILES = {
    "readings.json": "dd3a7cb9f6be9f0aa9049c6fd936d72f61caadb5167bb8401d469ca83177064c",
    "modular/readings.json": "9f8195b69d3f5e971de57b570549fbff4b800e3972698c953316a3903d78ccc5",
}


def inputs():
    items = []
    for name, digest in FILES.items():
        data = (SOURCE / name).read_bytes()
        assert sha256(data).hexdigest() == digest
        items.append(json.loads(data))
    source, bank = items
    run = source["run"]
    assert run == bank["run"] and run["level"] == 4 and run["seed"] == 2026120113
    assert run["release"] == "20261203-electric-seams-v1"
    for name, key in [
        ("manifest.json", "manifest_sha256"),
        ("level4-seed2026120113.npz", "archive_sha256"),
    ]:
        assert sha256((RS / "runs" / name).read_bytes()).hexdigest() == run[key]
    # The ten words come in two orientations. Count terms of each swap.
    for e in range(5):
        edge = {256 * e, 256 * ((e + 1) % 5)}
        moves = [m for m in source["shell"]["moves"] if set(m["edge"]) == edge]
        assert sorted(m["start"] for m in moves) == list(range(10))
        kinds = []
        for m in moves:
            i, j = m["start"], m["end"]
            flank = {(e - 1) % 5, (e + 2) % 5}
            a, b = divmod(i, 2)
            n = len(flank - {a, (a + 2 + b) % 5})
            assert n == (0 if i == j else 1 if j is None else 2)
            if n == 2:
                assert (i - j) % 2 == 1
            kinds.append(abs(m["write"]) if n == 2 else 0)
        assert sorted(kinds) == [0] * 6 + [1, 1, 4, 4]
    ring = set(range(0, 1280, 256))
    terms = {
        (m["start"], m["end"]): (abs(m["write"]), set(m["edge"]))
        for m in source["shell"]["moves"]
        if set(m["edge"]) <= ring and m["end"] is not None and m["start"] != m["end"]
    }
    assert len(terms) == 20
    for k, edge in [(0, {512, 768}), (1, {0, 256})]:

        def flip(i):
            return 2 * ((k - i // 2) % 5) + 1 - i % 2

        assert all(flip(flip(i)) == i for i in range(10))
        assert all(terms[flip(i), flip(j)][0] == q for (i, j), (q, _) in terms.items())
        hits = [terms[i, flip(i)] for i in range(10) if (i, flip(i)) in terms]
        assert sorted(q for q, _ in hits) == [1, 1, 4, 4]
        assert all(e == edge for _, e in hits)
    return run, source["calibration"], bank["rows"]


def energy(c):
    """Unit contact and Gaussian displacement factors on the symmetric rim."""
    n = c["shots"]
    assert n == 2**38
    p = Q(c["unit_meter"]["count"], n)
    eps = Q(4, 10**6)
    # One two-sided interval, including 1e-13 for meter rounding.
    assert 2 * n * (eps - Q(1, 10**13)) ** 2 > 8
    assert sum(Q(8**j, factorial(j)) for j in range(10)) > 200
    lo, hi = 1 - 2 * (p + eps), 1 - 2 * (p - eps)
    assert 0 < lo < hi < 1
    raw = ((lo + lo**16) / 2, (hi + hi**16) / 2)
    assert Q(9797, 10000) < raw[0] < raw[1] < Q(9800, 10000)
    return Q(9797, 10000), Q(98, 100)


def minus_log(x):
    """Enclose -log x for 0 < x <= 1, using a positive series."""
    assert 0 < x <= 1
    z = (1 - x) / (1 + x)
    n = 120
    lo = 2 * sum(z ** (2 * j + 1) / (2 * j + 1) for j in range(n))
    hi = lo + 2 * z ** (2 * n + 1) / ((2 * n + 1) * (1 - z * z))
    return lo, hi


def entropy(p):
    assert sum(p) == 1
    terms = [minus_log(x) for x in p]
    return tuple(sum(x * t[j] for x, t in zip(p, terms)) for j in (0, 1))


def condition(e):
    u = Q(1, 5)
    h = entropy([u, u, u * (1 - e), u, u * (1 + e)])
    parity = entropy([u * (3 - e), u * (2 + e)])
    return 5 * (h[0] - parity[1]), 5 * (h[1] - parity[0])


def loss(step, j):
    """Use monotonicity in energy. Return exact micro-nat multiples."""
    if j == 0:
        return Q(0), Q(0)
    ref = condition(Q(0))
    lo = ref[0] - condition(step[0] * j)[1]
    hi = ref[1] - condition(step[1] * j)[0]
    k = 10**6
    return Q(lo * k // 1, k), Q(-((-hi * k) // 1), k)


def subtract(a, b):
    return a[0] - b[1], a[1] - b[0]


def divide(a, b):
    assert 0 < b[0] <= b[1]
    pairs = [x / y for x in a for y in b]
    return min(pairs), max(pairs)


def bends(d):
    """Second divided differences of the step index against entropy lost."""
    slopes = [divide((Q(1), Q(1)), subtract(b, a)) for a, b in zip(d, d[1:])]
    return [
        divide(subtract(slopes[i + 1], slopes[i]), subtract(d[i + 2], d[i]))
        for i in range(2)
    ]


def tolerance(d):
    """The third divided difference is linear in all four mass readings."""
    coefficients = [
        1 / prod(subtract(d[max(i, j)], d[min(i, j)])[0] for j in range(4) if i != j)
        for i in range(4)
    ]
    first, second = bends(d)
    return (second[0] - first[1]) / subtract(d[-1], d[0])[1] / sum(coefficients)


def infer(a, b):
    assert 0 < 2 * a[0] <= 2 * a[1] < b[0]

    def diff(k):
        return subtract(tuple(t**k for t in b), tuple(4 * t**k for t in a))

    return divide(diff(3), diff(2))


def solve(pairs):
    """Candidate S^2 from losses and mass increments up to one gain.

    Verify the exterior branch and physical assumptions separately.
    """
    assert len(pairs) == 4
    a = [[d, d * d, -t, -t * t, d**3] for d, t in pairs]
    for i in range(4):
        pivot = next((k for k in range(i, 4) if a[k][i]), None)
        if pivot is None:
            raise ValueError("singular response")
        a[i], a[pivot] = a[pivot], a[i]
        a[i] = [v / a[i][i] for v in a[i]]
        for k in range(4):
            if k != i:
                a[k] = [value - a[k][i] * delta for value, delta in zip(a[k], a[i])]
    u, v = a[0][-1], a[1][-1]
    return v * v + 3 * u


def reflection(e):
    # Two contacts change in opposite directions. Settings have weight one.
    zero, plus, minus = condition(Q(0)), condition(e / 2), condition(-e / 2)
    return tuple((2 * zero[i] - plus[1 - i] - minus[1 - i]) / 5 for i in (0, 1))


def control():
    # Rational first two drops for S=1271, equal positive mass steps.
    s, a, b = Q(1271), Q(171), Q(380)
    assert a * a * (s - a) * 4 == b * b * (s - b)
    assert infer((a, a), (b, b)) == (s, s)
    lo, hi = Q(731), Q(790)
    # Bracket the third loss before the maximum at 2S/3.
    c = 9 * a * a * (s - a)
    assert b < lo < hi < 2 * s / 3 and lo * lo * (s - lo) < c < hi * hi * (s - hi)
    for _ in range(15):
        x = (lo + hi) / 2
        if x * x * (s - x) < c:
            lo = x
        else:
            hi = x
    first, second = bends([(Q(0), Q(0)), (a, a), (b, b), (lo, hi)])
    assert second[1] < first[0]
    return lo, hi


def display(i):
    k = 10**6
    return [int(i[0] * k // 1) / k, -int((-i[1] * k) // 1) / k]


def result():
    run, calibration, rows = inputs()
    lo, hi = energy(calibration)
    assert rows["ordinary"]["joint"] == [[0.2] * 5] * 5
    for p in rows["odd"]["joint"]:
        assert p[0] == p[1] == p[3] == 0.2
        assert lo < 1 - 5 * p[2] < hi and lo < 5 * p[4] - 1 < hi
    assert lo < rows["odd"]["energy"] - 52 < hi
    assert abs(rows["odd"]["from_release"] - rows["odd"]["energy"]) < 0.00129
    d = [loss((lo / 4, hi / 4), j) for j in range(4)]
    first, second = bends(d)
    assert first[1] < second[0] < 0
    margin = tolerance(d)
    assert margin > Q(1, 20)
    s = infer(d[1], d[2])
    assert 3 * d[2][1] < 2 * s[0]
    assert d[3][0] > s[1]
    same = reflection(lo)[0], reflection(hi)[1]
    assert same[0] > Q(59, 1000)
    r = Q(99)
    points = [
        (r * r - i * i, i * (10000 - i * i) - r * (10000 - r * r))
        for i in range(98, 94, -1)
    ]
    assert solve(points) == 10000**2
    return {
        "unknown_background_control": {
            "loss_and_relative_mass": [[int(d), int(t)] for d, t in points],
            "empty_nats": 10000,
        },
        "stationary_same_energy_loss_nats": display(same),
        "run": run,
        "unit_meter_count": calibration["unit_meter"]["count"],
        "alternating_minus_uniform": display((lo, hi)),
        "loss_nats": [display(x) for x in d],
        "first_pair_inferred_empty_nats": display(s),
        "bends_steps_per_nat_squared": [display(first), display(second)],
        "excluded_mass_error_per_sample_in_steps": display((margin, margin))[0],
        "control_empty_nats": 1271,
        "control_losses": [171, 380, display(control())],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    data = json.dumps(result(), indent=2) + "\n"
    if args.verify:
        assert data == (HERE / "readings.json").read_text()
    else:
        print(data, end="")
