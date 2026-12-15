"""Exact one-mark propagation to two taps before either end is reachable."""

import argparse
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path

from ...dynamics import _layers

OUT = Path(__file__).with_suffix(".json")
PAIR = OUT.with_name("paired_ranges.json")
BEGIN = 570
END = 587
FIRST = 7
AGES = (2, 3, 4, 5)


def calendar(ranks):
    order = sorted(range(len(ranks)), key=ranks.__getitem__)
    return [[order[j] for j in g] for g in _layers([(i, i + 1) for i in order])]


def step(z, links):
    # Gaussian integer numerators with a factor two per visit.
    out = [(2 * a, 2 * b) for a, b in z]
    for i in links:
        a, b = z[i]
        c, d = z[i + 1]
        out[i] = (a + b + c - d, b - a + c + d)
        out[i + 1] = (a - b + c + d, b + a - c + d)
    return out


def intensity(x, y):
    a, b = x
    c, d = y
    return a * a + b * b, c * c + d * d, a * d - b * c


def flight(ranks, centre):
    layers = calendar(ranks)
    x = [(int(i == centre), 0) for i in range(len(ranks) + 1)]
    y = [(int(i == centre + 1), 0) for i in range(len(x))]
    lo, hi = centre, centre + 1
    rows = []
    for age in range(1, 6):
        for links in layers:
            x = step(x, links)
            y = step(y, links)
            lo -= int(lo - 1 in links)
            hi += int(hi in links)
        if age not in AGES:
            continue
        assert 0 < lo <= hi < len(ranks)
        scale = 4 ** (age * len(layers))
        entries = [intensity(a, b) for a, b in zip(x, y, strict=True)]
        assert tuple(map(sum, zip(*entries, strict=True))) == (scale, scale, 0)
        X, Y, H = map(sum, zip(entries[centre - 1], entries[centre + 1], strict=True))
        assert X + Y > 0
        # B and C refer to two marks and the two alternating words.
        term = X + Y + sqrt(2) * H
        b = term / (16 * scale)
        c = Y / (256 * scale)
        mass = [(u + v + sqrt(2) * h) / (2 * scale) for u, v, h in entries]
        mean = sum((i - centre) * p for i, p in enumerate(mass))
        a, d = centre - 1, centre + 1
        det = abs(
            complex(*x[a]) * complex(*y[d]) - complex(*x[d]) * complex(*y[a])
        ) ** 2 / (32 * scale**2)
        rows.append(
            dict(
                stop=age * len(layers),
                span=[lo, hi],
                X=X,
                Y=Y,
                H=H,
                denominator=scale,
                two_marks=round(b, 12),
                alternating=round(c, 12),
                contrast=round(1 - 16 * c / b, 10),
                opposite=round(1 - Y / (X + Y - sqrt(2) * H), 10),
                left_tail=round(sum(mass[: centre - 1]), 10),
                right_tail=round(sum(mass[centre + 2 :]), 10),
                centroid_offset=round(mean, 10),
                determinant=round(det, 12),
            )
        )
    return rows


def record(holders, ranks):
    meta = json.loads(PAIR.read_bytes())
    return dict(
        manifest_sha256=meta["manifest_sha256"],
        source_sha256=meta["source_sha256"]["collision_paths"],
        holders=holders,
        priority=ranks,
        visits=calendar(ranks),
        rows=flight(ranks, FIRST),
    )


def extract(path):
    raw = path.read_bytes()
    origin = json.loads(raw)
    assert len(origin["line"]) == 931
    ranks = [s[-1] for s in origin["seams"]]
    local = record(origin["line"][BEGIN:END], ranks[BEGIN : END - 1])
    assert sha256(raw).hexdigest() == local["source_sha256"]
    assert local["manifest_sha256"] == origin["manifest_sha256"]
    full = flight(ranks, BEGIN + FIRST)
    for a, b in zip(local["rows"], full, strict=True):
        for k in ("X", "Y", "H"):
            assert a[k] * b["denominator"] == b[k] * a["denominator"]
        assert a["centroid_offset"] == b["centroid_offset"]
        assert [BEGIN + i for i in a["span"]] == b["span"]
    return local


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", type=Path)
    args = parser.parse_args()
    if args.verify:
        data = extract(args.verify)
    else:
        saved = json.loads(OUT.read_bytes())
        data = record(saved["holders"], saved["priority"])
    print(json.dumps(data, indent=2))
