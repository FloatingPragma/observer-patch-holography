"""Exact clock and maximum-distance checks on seven v5 first-delivery records."""

import argparse
import json
import struct
import subprocess
import tempfile
from fractions import Fraction
from hashlib import file_digest
from itertools import combinations, pairwise, permutations, product
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3] / "cloud" / "receipts"
RUN = "level202-r13952"
CAMPAIGN = "444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b"
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
JOIN = "3a599b0734dccb36c7b883f4596f3f28225eeebbaa343ae7e8cdcb4375cf5387"
COUNT = 152773440
PANEL = (
    1597151118,
    1597151106,
    1597151119,
    1597151113,
    1565594273,
    1565594284,
    1565594275,
)
D = 3728
TRAIN = list(combinations((0, 1, 5, 6), 2)) + [
    (0, 2),
    (1, 2),
    (0, 3),
    (1, 3),
    (1, 4),
    (4, 5),
]
CHECK = sorted(set(combinations(range(7), 2)) - set(TRAIN))


def verify(path, expected):
    with path.open("rb") as fh:
        if file_digest(fh, "sha256").hexdigest() != expected:
            raise ValueError(path)


def panel():
    verify(ROOT / "campaign.json", CAMPAIGN)
    campaign = json.loads((ROOT / "campaign.json").read_bytes())
    card = campaign["runs"][RUN]
    assert card["sha256"] == PIN
    file = ROOT / card["manifest"]
    verify(file, PIN)
    document = json.loads(file.read_bytes())
    assert (
        document["job"],
        document["seed"],
        document["shot"],
        document["release"],
    ) == ("20261216-v5-r13952-02", 2026120202, 0, "20261216-recorded-seam-v5")
    key = RUN + "/journals/exchanges.json"
    verify(ROOT / key, document["files"][key]["sha256"])
    table = json.loads((ROOT / key).read_bytes())
    assert table["columns"][:3] == ["receiver", "origin", "local_record"]
    arrivals = {(r, o): t for r, o, t, *_ in table["rows"]}
    return [[arrivals[r, o] for o in PANEL] for r in PANEL]


def calibrate(d):
    # Orient i to j. Eliminate reciprocal flight duration and set C=(0,1).
    m = []
    for i, j in TRAIN:
        row = [Fraction(0)] * 14
        row[2 * i], row[2 * j] = Fraction(-2), Fraction(2)
        row[2 * i + 1], row[2 * j + 1] = -Fraction(d[i][j]), Fraction(d[j][i])
        m.append(row[2:] + [-row[1]])
    for col in range(12):
        p = next(n for n in range(col, 12) if m[n][col])
        m[p], m[col] = m[col], m[p]
        m[col] = [x / m[col][col] for x in m[col]]
        for n in range(12):
            if n != col:
                m[n] = [a - m[n][col] * b for a, b in zip(m[n], m[col], strict=True)]
    x = [Fraction(0), Fraction(1), *(r[-1] for r in m)]
    start, rate = x[::2], x[1::2]
    assert min(rate) > 0
    predicted = {}
    for i, j in CHECK:
        expected = (2 * (start[i] - start[j]) + rate[i] * d[i][j]) / rate[j]
        predicted[f"{i} to {j}"] = [str(expected), str(d[j][i])]
    return {
        "starts": list(map(str, start)),
        "rates": list(map(str, rate)),
        "held": predicted,
    }


def clock_test(d):
    assert (0, 4) in CHECK
    main = calibrate(d)
    assert main["starts"] == ["0"] * 7 and main["rates"] == ["1"] * 7
    assert all(a == b for a, b in main["held"].values())
    off = [r[:] for r in d]
    off[4][0] += 1
    errors = calibrate(off)
    assert errors["held"]["0 to 4"] == ["3728", "3729"]
    # Synthetic calibration, on the same panel distances, with unequal starts and rates.
    varied = [
        [840 * (10 * d[j][i] + i - j) // (j + 2) for i in range(7)] for j in range(7)
    ]
    ctrl = calibrate(varied)
    assert ctrl["starts"] == [str(420 * i) for i in range(7)]
    assert ctrl["rates"] == [str(Fraction(2 + i, 2)) for i in range(7)]
    assert all(a == b for a, b in ctrl["held"].values())
    return {
        "train": TRAIN,
        "calibrated": main,
        "one_mark_change": errors["held"]["0 to 4"],
        "unequal_control": ctrl,
    }


def anchors(a, straight=False):
    signed = a in ("g4", "g5")
    last = int(a[1]) if signed else 4
    a = 3 if signed else a
    return [
        (0,) * 4,
        (1, -1, 1, 1),
        (1, 1, -1, 1),
        (1, 1, 1, -1),
        *[
            (
                D + h,
                D - a + h,
                D - 4 + (h if straight else -abs(h)),
                D - last + (-h if signed else h),
            )
            for h in (0, -1, 1)
        ],
    ]


def dist(x, y):
    return max(abs(i - j) for i, j in zip(x, y, strict=True))


def brute(points, d, signed=False):
    # Midpoints and endpoints suffice on an intersection of axis-aligned boxes.
    choices = []
    for coords in zip(*points, strict=True):
        l = max(x - r for x, r in zip(coords, d, strict=True))
        h = min(x + r for x, r in zip(coords, d, strict=True))
        if l > h:
            return -1
        choices.append(
            [(l, 0)] if l == h else [(l, 0), (h, 0), (Fraction(l + h, 2), 1)]
        )
    top = -1
    for face in product(*choices):
        y, dim = zip(*face, strict=True)
        if [dist(x, y) for x in points] != d:
            continue
        if signed and any(
            max((1 if j < 4 else -1) * (a - b) for a, b in zip(y, x, strict=True))
            != d[j]
            for j, x in enumerate(points)
        ):
            continue
        top = max(top, sum(dim))
    return top


def row(file, target):
    lo, hi = 0, COUNT
    with file.open("rb") as f:
        while lo < hi:
            n = (lo + hi) // 2
            f.seek(11 * n)
            k, c, b, s, _ = struct.unpack("<IHHBH", f.read(11))
            if k == target:
                z = [1 - s // (3**j) % 3 for j in range(5)]
                return [c, *[c + u for u in z[:3]], b, b + z[3], b + z[4]]
            if k < target:
                lo = n + 1
            else:
                hi = n
    raise ValueError(target)


def cycles():
    # Starting at the smallest label and keeping one orientation suffices.
    for n in range(3, 8):
        for order in combinations(range(7), n):
            for perm in permutations(order[1:]):
                if perm[0] < perm[-1]:
                    yield (order[0], *perm, order[0])


def reciprocal_bound(pts, d, signs):
    # All signed tetrahedral null phases have a common unit.
    t = [Fraction(sum(u * v for u, v in zip(y, signs, strict=True)), 4) for y in pts]
    edges = {(i, j): Fraction(1, d[i][j]) for i in range(7) for j in range(7) if i != j}

    def score(cycle):
        pairs = list(pairwise(cycle))
        potential = sum(2 * (t[j] - t[i]) * edges[i, j] for i, j in pairs)
        return abs(potential) / sum(edges[e] for e in pairs)

    eps, cycle = max((score(c), c) for c in cycles())
    # Solve all directed difference constraints with exact lengths.
    s = [Fraction(0)] * 7
    for _ in range(6):
        for (i, j), w in edges.items():
            s[j] = min(s[j], s[i] + (eps - 2 * (t[j] - t[i])) * w)
    shift = max(
        1 - min(s), 1 + max((t[i] - t[j]) * w - s[j] for (i, j), w in edges.items())
    )
    s = [v + shift for v in s]
    assert min(s) > 0
    assert all(t[j] - t[i] + s[j] * d[j][i] > 0 for i, j in edges)
    assert (
        max(abs(2 * (t[j] - t[i]) + d[i][j] * (s[j] - s[i])) for i, j in edges) == eps
    )
    return {
        "signs": signs,
        "sharp_error": str(eps),
        "cycle": cycle,
        "attained_rates": list(map(str, s)),
    }


def signed_test(pts, d):
    data = [reciprocal_bound(pts, d, (1, *u)) for u in product((-1, 1), repeat=3)]
    return sorted(data, key=lambda z: Fraction(z["sharp_error"]))


def audit(file):
    if not __debug__:
        raise RuntimeError("Run Python without -O")
    verify(file, JOIN)
    assert file.stat().st_size == 11 * COUNT
    d = panel()
    for key, t in zip(PANEL, d, strict=True):
        assert row(file, key) == t
    out = {
        "manifest_sha256": PIN,
        "joined_sha256": JOIN,
        "receivers": PANEL,
        "clocks": clock_test(d),
    }
    x, y = row(file, 1426063360), row(file, 1378093056)
    assert x[:5] == [9131, 9130, 9132, 9132, 7395]
    assert y[:5] == [11901, 11902, 11900, 11900, 10237]
    out["lower_margin"] = x[0] - x[4] - (D - (y[0] - y[4])) // 2
    control = row(file, 1565594281)
    assert control == [3728, 3727, 3727, 3727, 4, 3, 3]
    straight = anchors(3, True)
    assert [[dist(a, b) for b in straight] for a in straight] == d
    assert brute(straight, control) == -1 and brute(anchors(3), control) >= 0
    out["straight_axis_control"] = control
    with tempfile.TemporaryDirectory(dir=HERE) as folder:
        exe = Path(folder) / "faces"
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-Wall",
                "-Wextra",
                str(HERE / "faces.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        for a in (2, 3, "g4", "g5"):
            signed = isinstance(a, str)
            pts = anchors(a)
            assert [[dist(u, v) for u in pts] for v in pts] == d
            z = json.loads(subprocess.check_output([str(exe), str(file), str(a)]))
            assert z["rows"] == sum(z["max_dimension"]) == COUNT and not z["no_face"]
            for n, key in enumerate(z["examples"]):
                if key:
                    assert brute(pts, row(file, key), signed) == n
            for k, r in z["isolated"].items():
                assert row(file, int(k)) == r and brute(pts, r, signed) == 0
            if a in (3, "g5"):
                assert set(z["isolated"]) == set(map(str, PANEL))
            z["tetrahedral"] = signed_test(pts, d)
            out[str(a)] = z
    assert set(out["g4"]["isolated"]) == set(map(str, PANEL)) | {"1597151115"}
    assert out["2"]["unavoidable_collisions"] == 2
    assert out["3"]["unavoidable_collisions"] == 0
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("joined", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    payload = json.dumps(audit(args.joined), indent=2) + "\n"
    if args.write:
        (HERE / "results.json").write_text(payload)
    elif (HERE / "results.json").read_text() != payload:
        raise ValueError("different result")
    print("Seven receivers, 152,773,440 shared origins. All checks passed.")
