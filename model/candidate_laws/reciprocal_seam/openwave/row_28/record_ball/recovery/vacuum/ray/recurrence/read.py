"""Decode a field age with no clock input and compare an independent phase."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from ..transfer import read as transfer

ray = transfer.ray
HERE = Path(__file__).resolve().parent
# |E|, admissible error denominator, target age for grading only.
TARGETS = {
    70: ((Q(13, 9), 5000, 2), (Q(137, 81), 2000, 3)),
    51: ((Q(1, 27), 2000000, 2),),
    1: ((Q(1, 243), 4000000, 3),),
}
SCALE = 10**14


def digest(data):
    return sha256(data).hexdigest()


def phase(beta):
    # Evaluate both cosines in P(k) to absolute error < 1e-18.
    def cosine(a, b):
        factor = 10**32
        assert 0 <= a <= b * 512
        v = a * a
        w = (b * 512) ** 2
        # Terms through x^24/24!, |x|<=1. Tails < 1/25!.
        s = term = factor
        for j in range(2, 25, 2):
            term = -(term * v) // (w * j * (j - 1))
            s += term
        for _ in range(9):
            s = 2 * s * s // factor - factor
        return s

    a, b = beta.numerator, beta.denominator
    return (4 * 10**32 - 3 * cosine(32 * a, b) - cosine(18 * a, b)) // 10**19


def clocks(k):
    assert 0 <= k <= 3000
    return phase(Q(k, 216))


def bounds(value):
    # Monotonic in beta on [0,1/16]. No application count used.
    def bisect(target):
        lo, hi = Q(), Q(1, 16)
        assert phase(lo) < target < phase(hi)
        for _ in range(30):
            mid = (lo + hi) / 2
            if phase(mid) < target:
                lo = mid
            else:
                hi = mid
        return lo, hi

    err = SCALE // 100000 + 4
    return bisect(value - err)[0], bisect(value + err)[1]


def exposures(f, err, weak, hand):
    # F and the weak terminal probability calibrate ONE charged exposure.
    # Assume only the first increasing branch on both instruments.
    tol = Q(1, 10**10)
    lo, hi = Q(45, 10000), Q(475, 100000)
    x = 8 * lo * (f + err)
    y = 8 * hi * (f - err)
    assert 0 < x < y < 1
    assert x * x / 3 < weak - tol < weak + tol < (y - y**3 / 6) ** 2 / 3
    b, c = bounds(hand)
    return b / hi, c / lo


def aperture(m):
    edges = [
        (int(x), int(y)) for x, y, _ in m["chart_edges_and_initial_outward_thirds"]
    ]
    C = [[] for _ in edges]
    for f, loop in enumerate(m["declared_faces_by_offset"]):
        assert len(loop) == 6
        for a, b in zip(loop, loop[1:] + loop[:1], strict=True):
            x, y = int(a), int(b)
            C[edges.index(tuple(sorted((x, y))))].append((f, 1 if x < y else -1))
    assert not C[54] and not C[0]
    # Columns of 18I - C^t C in a symmetric nearest-face stencil.
    rows = [{} for _ in range(27)]
    for edge in C:
        for j, a in edge:
            for k, b in edge:
                rows[j][k] = rows[j].get(k, 0) - a * b
    for j, r in enumerate(rows):
        assert r.pop(j) == -6 and all(n == 1 for n in r.values())
    return C, [tuple(r) for r in rows]


def columns(m, strict):
    C, adj = aperture(m)
    # Basis pulses normalized to +1. All observed combinations follow by superposition.
    e = {i: [int(i == j) for j in strict] for i in TARGETS}
    prior = [[0] * 27 for _ in strict]
    q = [a.copy() for a in prior]
    for a, i in zip(q, strict, strict=True):
        for f, s in C[i]:
            a[f] = -s
    yield e
    for _ in range(m["ticks"]):
        e = {
            i: [
                9 * y + sum(s * a[j] for j, s in C[i])
                for y, a in zip(col, q, strict=True)
            ]
            for i, col in e.items()
        }
        yield e
        for a, b in zip(q, prior, strict=True):
            for j, nn in enumerate(adj):
                b[j] = 12 * a[j] + sum(a[idx] for idx in nn) - 81 * b[j]
        prior, q = q, prior


def data(root, m, prior):
    if root:
        root = root / prior["run"]
        meta = (root / "manifest.json").read_bytes()
        assert digest(meta) == prior["manifest"]
        files = json.loads(meta)["files"]

        def checked(name):
            raw = (root / "face-field" / name).read_bytes()
            assert digest(raw) == files[prior["run"] + "/face-field/" + name]["sha256"]
            return raw

        assert json.loads(checked("manifest.json")) == m
        raw = checked("ticks.ndjson")
        assert len(raw.splitlines()) == 3001
    else:
        raw = (ray.marker.FIELD / "ticks.ndjson").read_bytes()
        assert (
            digest(raw)
            == "721f575707eeabaa77b584d0f07f20268af2e70bf63dafa6067157d87f544466"
        )
    return raw.splitlines()


def read(root=None):
    prior = json.loads((transfer.HERE / "record.json").read_bytes())
    chart = ray.marker.FIELD / "manifest.json"
    m = json.loads(chart.read_bytes())
    modes = json.loads(ray.MODES.read_bytes())
    assert modes["manifest_sha256"] == prior["manifest"] and modes[
        "chart_sha256"
    ] == ray.marker.digest(chart)
    assert (
        m["ticks"] == 3000 and m["initial_face_field"] == 0 and m["field_step"] == "1/3"
    )
    traces = data(root, m, prior)
    sources = modes["sharp"]["strict_seams"]
    menu = ray.preparations.witness(m["seed"], sources)
    strict = [s["edge"] for s in sources]
    assert strict == [7, 31, 71, 114, 130, 163] and len(menu) == 64
    words = {idx: tuple(w) for w, idx in menu.items()}
    assert words[0] == tuple(
        m["chart_edges_and_initial_outward_thirds"][i][2] for i in strict
    )
    # Every aperture word, including all simultaneous background transfers.
    unique = [max((w[i] for w in menu), key=abs) for i in range(6)]
    ids = {tuple(i for i, u in enumerate(w) if u): idx for idx, w in words.items()}
    assert len(ids) == 64 and all(
        all(x in (0, y) for x, y in zip(w, unique, strict=True)) for w in menu
    )
    order = [ids[tuple(j for j in range(6) if (k >> j) & 1)] for k in range(64)]
    out = {}
    for i, tags in TARGETS.items():
        for t, _, _ in tags:
            out[i, t] = [[], None]
    unit = 1
    max_mag = 0
    for age, cols in enumerate(columns(m, strict)):
        for i, col in cols.items():
            v = [0]
            for s, x in zip(unique, col, strict=True):
                u = x * s
                v += [u + a for a in v]
            pos = order.index(0)
            if age < len(traces) and i == 51:
                r = json.loads(traces[age])
                pair = [
                    v[pos],
                    sum(w * y for w, y in zip(words[0], cols[1], strict=True)),
                ]
                assert pair == [int(x, 16) for x in r["outward_numerators_hex"]]
                assert pair == [-int(x, 16) for x in r["peer_numerators_hex"]]
                assert r["tick"] == age
            vals = list(map(abs, v))
            assert max(vals) < 4 * unit
            max_mag = max(max_mag, max(vals) * 1000 // unit)
            for target, _, _ in TARGETS[i]:
                num = target.numerator * unit
                den = target.denominator
                r = out[i, target]
                diffs = [abs(a * den - num) for a in vals]
                for j, y in enumerate(diffs):
                    if not y:
                        r[0].append((age, order[j]))
                gap = min((x for x in diffs if x), default=None)
                if gap is None:
                    continue
                gap = gap * SCALE // (den * unit)
                candidate = (gap, age, order[diffs.index(min(x for x in diffs if x))])
                if r[1] is None or candidate < r[1]:
                    r[1] = candidate
        unit *= 9
    readings = []
    for i, tags in TARGETS.items():
        for t, precision, age in tags:
            hits, closest = out[i, t]
            assert {k for k, _ in hits} == {age} and (age, 0) in hits
            assert all(words[idx][2] == -3 for _, idx in hits)
            if i == 1:
                assert all(words[idx][5] == 0 for _, idx in hits)
            assert closest[0] * precision > 2 * SCALE
            if i != 70:
                # d[sin²(F/27)/3]/dF >= F/2187 on 0 <= F < 4.
                err = Q(1, precision)
                weak_margin = Q(8 if i == 51 else 4, 10 ** (12 if i == 51 else 13))
                assert 2 * err * (t - 2 * err) / 2187 > 2 * weak_margin
            else:
                weak_margin = None
            readings.append(
                dict(
                    edge=i,
                    pair=list(
                        map(int, m["chart_edges_and_initial_outward_thirds"][i][:2])
                    ),
                    magnitude=str(t),
                    weak_rate_tolerance=str(weak_margin) if weak_margin else None,
                    age=age,
                    multiplicity=len(hits),
                    error=str(Q(1, precision)),
                    other=dict(gap_floor=closest[0], age=closest[1], shot=closest[2]),
                )
            )
    hands = []
    rates = [clocks(k) for k in range(3001)]
    for station in prior["stations"]:
        n = station["count"]
        value = rates[n]
        assert abs(value / SCALE - station["clock"]["rates"][n]) < 1e-9
        gap, j = min((abs(value - y), j) for j, y in enumerate(rates) if j != n)
        assert gap > 2 * SCALE // 100000 + 4
        assert [
            j for j, r in enumerate(rates) if abs(r - value) <= SCALE // 100000
        ] == [n]
        field = next(t for t in readings if t["edge"] == station["edge"])
        lo, hi = exposures(
            Q(field["magnitude"]),
            Q(field["error"]),
            Q(str(station["signal"]["per_trial"])),
            value,
        )
        assert n - 1 < lo < n < hi < n + 1
        hands.append(
            dict(
                owner=station["clock"]["owner"],
                rate_scaled=value,
                exposures_without_action_unit=[str(lo), str(hi)],
                count=n,
                closest=j,
                gap_floor=gap - 4,
            )
        )
    a, b = bounds(hands[0]["rate_scaled"])
    u, v = bounds(hands[1]["rate_scaled"])
    assert a < Q(2, 216) < b and u < Q(3, 216) < v
    assert Q(1499, 1000) < u / b < Q(3, 2) < v / a < Q(1501, 1000)
    return dict(
        phase_ratio_at_1e5_precision=[str(u / b), str(v / a)],
        release=prior["release"],
        run=prior["run"],
        manifest_sha256=prior["manifest"],
        transfer_sha256=ray.marker.digest(transfer.HERE / "record.json"),
        chart_sha256=ray.marker.digest(chart),
        trace_sha256=m["files"]["ticks.ndjson"]["sha256"],
        horizon=m["ticks"],
        openings=len(words),
        scale=SCALE,
        max_magnitude_milli_floor=max_mag,
        contacts=readings,
        hands=hands,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    print(json.dumps(read(ap.parse_args().mounted), indent=2))
