"""Offline OW-30 check on five supplied cells. Python 3.10+, standard library."""

import argparse
import cmath
from collections import Counter
from hashlib import sha256
from itertools import pairwise
import json
from math import asin, ceil, cos, floor, hypot, pi, sin, sqrt
from pathlib import Path

FILE = Path(__file__).parent / "data" / "waves.json"
SOURCE = "7277dbac12c66f77879d9e3586c2d3b2ce6b7afc12453208aa0f1d89ac91ad76"
PATH = [1207, 1204, 1192, 1236, 1239, 1238, 1244, 1247, 1245, 1237]
RANK = [14, 18, 17, 23, 22, 24, 16, 17, 3]
PITCH = [0, 0.025, -0.025, 0.05, -0.05, 0.1, -0.1, 0.4, -0.4]
RAYS = [(1, 0), (1 / sqrt(2), 1 / sqrt(2)), (1 / sqrt(2), 1j / sqrt(2))]
EPS = 1e-9  # Sensitivity per raw probability, separate from numerical replay tolerance.


def require(ok, message):
    if not ok:
        raise ValueError(message)


def same(a, b):
    if isinstance(b, list):
        for x, y in zip(a, b, strict=True):
            same(x, y)
    else:
        require(0 <= a <= 1 and abs(a - b) < 2e-12, "raw probability")


def reduce_source(raw):
    """Drop all inferred columns, retaining each supplied input and raw probability."""
    require(sha256(raw).hexdigest() == SOURCE, "full receipt digest")
    x = json.loads(raw)
    for g in [x["neutral"], *x["charged"]]:
        for z in g["records"]:
            for key in set(z) - {"pitch", "returns", "fringes"}:
                del z[key]
    return dict(source_sha256=SOURCE, **x)


def prices(g):
    """Reconstruct all release link readings for each labelled position."""
    f = g["f"]
    edges = list(pairwise(PATH))
    net = Counter()
    for a, b, v in g["external"]:
        require((a, b) not in edges and (b, a) not in edges, "interior counted twice")
        net[a] += v
        net[b] -= v
    require(
        {a: v for a, v in net.items() if a not in PATH and v}
        == ({} if f is None else {1: 1, 2: 1, 3: 1}),
        "fixed compensators",
    )
    # At site j, F[j] - F[j-1] = charge - exterior. An idle link still costs energy.
    values = []
    for x in range(10):
        charge = 0 if f is None else -3
        field = 0
        cost = 0
        for j, holder in enumerate(PATH):
            field += charge * (j == x) - net[holder]
            target = (
                0
                if f is None or j == 9
                else (f if j % 2 == 0 else -3 - f) + 3 * (j < x)
            )
            require(field == target, "field or charge position")
            cost += field**2
        values.append(cost / 108)
    return values


def advance(v, e, layer):
    """Apply one native count by disjoint two-site exponentials. Include idle sites."""
    out = [z * cmath.exp(-1j * h) for z, h in zip(v, e, strict=True)]
    for j in layer:
        g = pi / 4
        d = (e[j + 1] - e[j]) / 2
        w = hypot(g, d)
        c, s = cos(w), 1j * sin(w) / w
        phase = cmath.exp(-1j * (g + e[j] + d))
        a, b = v[j : j + 2]
        out[j] = phase * ((c + d * s) * a + g * s * b)
        out[j + 1] = phase * ((c - d * s) * b + g * s * a)
    require(abs(sum(abs(z) ** 2 for z in out) - 1) < 2e-12, "normalization")
    return out


def trial(e, layers, k, mode="live"):
    """A marked cell produces an equal mixture over five launches, never postselection."""
    choices = range(5) if mode == "marked" else [None]
    turns = [[0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
    fringes = [0.0, 0.0]
    for marked in choices:
        for ray, (r, s) in enumerate(RAYS):
            v = [
                cmath.exp(1j * (pi + k) * (j - 2))
                * a
                * (1 / sqrt(5) if marked is None else int(j == marked))
                for j in range(5)
                for a in (r, s)
            ]
            for sweep in range(2):
                for layer in layers:
                    v = advance(v, e, [] if mode == "parked" else layer)
                turns[sweep][ray] += abs(
                    r.conjugate() * v[4] + s.conjugate() * v[5]
                ) ** 2 / len(choices)
                if sweep == ray == 0:
                    for i, t in enumerate((-1, 1j)):
                        fringes[i] += sum(
                            abs(v[j] + t * v[j + 2]) ** 2 for j in (4, 5)
                        ) / (2 * len(choices))
    return dict(returns=turns, fringes=fringes)


def read(z):
    """Use only the two adjacent-cell ports and the two triples of central returns."""
    x, y = [5 * v - 1 for v in z["fringes"]]
    require(x > 0.9 and abs(hypot(x, y) - 1) <= 8 * EPS, "unresolved spatial fringe")
    k = [asin(y + sign * 5 * EPS) for sign in (-1, 1)]
    # 1 - cos²(nω) on the short branch, per two local counts.
    stops = []
    for n, rates in enumerate(z["returns"], 1):
        u = 1.5 - 2.5 * sum(rates)
        require(-7.5 * EPS <= u <= 1 + 7.5 * EPS, "return contrast")
        stops.append(
            [asin(sqrt(min(1, max(0, u + sign * 7.5 * EPS)))) / n for sign in (-1, 1)]
        )
    one, two = stops
    require(
        one[1] < pi / 4 and max(one[0], two[0]) <= min(one[1], two[1]),
        "inconsistent stops",
    )
    return k, two


def error(k, w, rest, speed, transfer):
    """Intervals for the ordered prediction and relative squared KG discrepancy."""
    low, high = sorted(map(abs, k))
    require(low > 0 and k[0] * k[1] > 0, "nonzero mode")
    pred, kg = [], []
    for q, d, sign in zip((low, high), rest, (-1, 1), strict=True):
        pred.append(
            2 * asin(sqrt(sin(d / 2) ** 2 + (transfer + sign * EPS) * sin(q / 2) ** 2))
        )
        kg.append(d * d + (speed + sign * EPS) * q * q)
    require(max(w[0], pred[0]) <= min(w[1], pred[1]), "ordered prediction")
    return w[0] ** 2 / kg[1] - 1, w[1] ** 2 / kg[0] - 1


def band(rest, speed, p):
    """Bound squared errors throughout |k| ≤ .1 using concavity in y = k²."""
    lo, hi = rest
    # H(y) = ω². For k, ω ≤ .11 and q ≤ sinc ≤ 1, H' ≤ (p+ε)/q.
    # In H''=H'(a(ω)H'-a(k)), q/6 ≤ a(x)=(sin x-x cos x)/(2x² sin x) ≤ 1/(6q).
    q = 1 - 0.11**2 / 6
    upper = sin(hi / 2) ** 2 + (p + EPS) * sin(0.05) ** 2
    require(upper < sin(0.055) ** 2 and (p + EPS) / q**2 < q, "concavity range")
    # The chord bounds H below, the tangent at zero bounds H above.
    end = (2 * asin(sqrt(sin(lo / 2) ** 2 + (p - EPS) * sin(0.05) ** 2))) ** 2
    low = min(0, end / (hi**2 + (speed + EPS) * 0.01) - 1)
    high = max(0, (p + EPS) * hi / sin(hi) / (speed - EPS) - 1)
    require(-0.00035 < low <= high < 0.00035, "band bound")
    return [floor(low * 1e9) / 1e9, ceil(high * 1e9) / 1e9]


def replay(x):
    require(x["source_sha256"] == SOURCE, "full receipt digest")
    require(
        x["release"] == "20261203-electric-seams-v1"
        and x["level"] == 4
        and x["seed"] == 2026120113,
        "release",
    )
    require(x["holders"] == PATH and x["ranks"] == RANK, "path or priorities")
    require(
        x["counts_per_sweep"] == 2
        and x["probability_sensitivity"] == EPS
        and x["absolute_rest_energy"] is None,
        "units and scope",
    )
    # Derive the two layers from the supplied native priority order at each endpoint.
    depth = [0] * 10
    layers = [[], []]
    for j in sorted(range(9), key=x["ranks"].__getitem__):
        n = max(depth[j : j + 2])
        layers[n].append(j)
        depth[j] = depth[j + 1] = n + 1
    speed = x["neutral"]["transfer"]
    results = []
    for g, f in zip([x["neutral"], *x["charged"]], (None, -1, 0), strict=True):
        require(g["f"] == f, "field relabelling")
        e = prices(g)
        p = g["transfer"]
        same(p, abs(advance([int(j == 4) for j in range(10)], e, layers[0])[5]) ** 2)
        rows = g["records"]
        require(
            [r["pitch"] for r in rows] == ([0.1] if f is None else PITCH),
            "missing or relabelled pitch",
        )
        small, large = [], []
        for r in rows:
            q = r["pitch"]
            expected = trial(e, layers, q)
            for key in expected:
                same(r[key], expected[key])
            k, w = read(r)
            require(k[0] <= q <= k[1], "spatial sign")
            if f is None:
                continue
            if q == 0:
                rest = w
                continue
            bounds = error(k, w, rest, speed, p)
            if abs(q) <= 0.1:
                small.extend(bounds)
            else:
                large.extend(bounds)
        for mode in ("marked", "parked"):
            a, b = g["controls"][mode]
            for r, q in [(a, 0), (b, 0.1)]:
                for key, v in trial(e, layers, q, mode).items():
                    same(r[key], v)
            same(a["returns"], b["returns"])
            if mode == "marked":
                same(a["fringes"], b["fringes"])
            else:
                require(
                    abs(a["fringes"][1] - b["fringes"][1]) > 0.019,
                    "parked spatial control",
                )
        # Silence only 1207's exchange, keeping the same amplitudes and idle price.
        # This edge first reaches the centre on the second sweep.
        missing = trial(e, [[j for j in group if j != 0] for group in layers], 0.1)
        live = next(r for r in rows if r["pitch"] == 0.1)
        same(missing["returns"][0], live["returns"][0])
        same(missing["fringes"], live["fringes"])
        drop = live["returns"][1][0] - missing["returns"][1][0]
        require(drop > 0.083, "missing site")
        if f is not None:
            require(
                abs(live["returns"][1][0] - rows[0]["returns"][1][0]) > 1e-4,
                "pitch response",
            )
            require(
                max(map(abs, small)) < 0.00035 and max(large) < -0.005,
                "dispersion gate",
            )
            results.append(
                dict(
                    f=f,
                    half_gap=[floor(rest[0] * 1e9) / 1e9, ceil(rest[1] * 1e9) / 1e9],
                    small_max_abs=ceil(max(map(abs, small)) * 1e9) / 1e9,
                    large_max=ceil(max(large) * 1e9) / 1e9,
                    missing_drop=round(drop, 9),
                    band=band(rest, speed, p),
                )
            )
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--source", type=Path, help="also compare the original full waves.json"
    )
    parser.add_argument(
        "--input", type=Path, default=FILE, help="verify a copy of the reduced data"
    )
    args = parser.parse_args()
    raw = args.input.read_bytes()
    data = json.loads(raw)
    if args.source:
        require(
            data == reduce_source(args.source.read_bytes()), "raw source comparison"
        )
    result = replay(data)
    require(
        sha256(raw).hexdigest()
        == "2556819f0daeaa5e15928934956857cf12db62c231b5995807fcbdda1d50d87f",
        "reduced receipt digest",
    )
    print(json.dumps(result, indent=2))
