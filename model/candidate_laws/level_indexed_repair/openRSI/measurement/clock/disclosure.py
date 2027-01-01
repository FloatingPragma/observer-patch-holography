"""A joint disclosure in the direct Z experiment, on all three archived placements."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from math import prod
from pathlib import Path
from runpy import run_path

SOURCE = (
    Path(__file__).resolve().parent
    / "../../../experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/choice/trine/quarter"
)
SOURCE_DIGEST = "d2197a34c0aa4febed07d3bba8cfa08a787542accbbf327fa361e84d13c14b32"
AFTER_DIGEST = "55c4265d651b541147bd9fcb6a361194fdc488483a3322a3c33a5d748073f5d9"
DEVICE_DIGEST = "e796716a9ccbcb218214331b47dd57bf11f58b34bf0705d27a575ca0fdffb704"
AXES = (0, 1, 2, 4, 7, "T")
SIGNS = (-1, 1)
TRIPLES = tuple(product(SIGNS, repeat=3))


def archive(folder, digest):
    raw = decompress((folder / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def signs(word):
    masks = [op // 8 for op in bytes.fromhex(word) if 3 <= op % 8 <= 5]
    assert set(masks) <= {3, 5, 7}
    return tuple(-1 if m == 7 else 1 for m in masks)


def read(base, late):
    """Retain actual junction and V records. Score M on the other release."""
    assert late["mount"] == base["mount"]
    roles = late["roles"]
    assert roles == dict(j=base["root"], **{k: base["cells"][2][k] for k in "uvxy"})
    expected = (
        (1028, 1074, 77) if base["mount"][0] == 4 else (32674306, 32676968, 32676905)
    )
    assert tuple(roles[k] for k in "juv") == expected
    assert len(late["trials"]) == 128 and len(base["records"]) == 1024
    by_pair, rows = {}, {}
    for name, trial in late["trials"].items():
        answers = tuple(
            signs(base["records"][name + str(i)][str(roles["j"])]) for i in range(8)
        )
        assert all(len(y) == 3 for y in answers)
        for axis, setting in (("Z", 0), ("M", 4)):
            old = base["records"][name + str(setting)]
            assert trial["direct" + axis] == {k: old[str(w)] for k, w in roles.items()}
        word = trial["directZ"]["v"]
        assert all(word == trial[k]["v"] for k in ("exchange", "mark", "blank"))
        assert word.startswith(trial["direct"]["v"])
        v, u = signs(word)
        assert signs(trial["direct"]["v"]) == (v,)
        assert signs(trial["direct"]["u"]) == (u,)
        a, b = signs(trial["direct"]["j"])
        assert trial["exchange"]["j"] == trial["direct"]["j"]
        assert answers[0] == (a, b, u) and answers[4] == (a, b, v)
        assert by_pair.setdefault((u, v), word) == word
        for stage in ("markM", "blankM"):
            assert signs(trial[stage]["y"]) == (-1,)
        rows[name] = (answers, word)
    assert len(by_pair) == 4
    return rows


def tv(p, q):
    return sum((abs(p[k] - q[k]) for k in p.keys() | q.keys()), F()) / 2


def law(tickets, report):
    table = Counter()
    for answers, word in tickets:
        y = answers[0]
        response = report(y, word)
        assert sum(response.values()) == 1
        for label, weight in response.items():
            assert weight >= 0
            table[y, label] += F(weight, len(tickets))
    assert sum(table.values()) == 1
    return table


def compare(poles, report):
    """Fit the Z refinement on Z poles. Independently read it on M poles."""
    pools = {axis: poles[axis, 1] + poles[axis, -1] for axis in (0, 4, 7)}
    z, m, n = (law(pools[i], report) for i in (0, 4, 7))
    assert z == m
    distance = tv(z, n)
    # Best guess per observed cell, scored against the matched direct M product.
    groups = {s: [] for s in SIGNS}
    for answers, word in pools[7]:
        groups[prod(answers[4])].append((answers, word))
    assert len(groups[1]) == len(groups[-1]) == 32
    left, right = (law(groups[s], report) for s in SIGNS)
    best = sum(max(left[k], right[k]) for k in left.keys() | right.keys()) / 2
    assert best == F(1, 2) + 2 * distance
    for s in SIGNS:
        prediction = Counter(
            {(y, r): p * (1 - F(s * prod(y), 2)) for (y, r), p in z.items()}
        )
        observed = law(poles[4, s], report)
        assert tv(prediction, observed) == F(3, 2) * distance
    return distance, best


def panel(rows, enroll, turn):
    raw = {
        (axis, s): [rows[f"{v}{x}{turn}"] for v, x in enroll(axis, s == -1)]
        for axis, s in product(AXES, SIGNS)
    }
    counts = []
    for axis in AXES:
        pool = raw[axis, 1] + raw[axis, -1]
        assert len(pool) == (128 if axis == "T" else 64)
        for setting in range(8):
            assert Counter(a[setting] for a, _ in pool) == Counter(
                {y: len(pool) // 8 for y in TRIPLES}
            )
        bins = Counter((a[0], a[0][2] != signs(w)[0]) for a, w in pool)
        assert len(bins) == 16
        for split in (False, True):
            assert len({bins[y, split] for y in TRIPLES}) == 1
        counts.append(sum(bins[y, True] for y in TRIPLES))
        for source in (0, 4):
            assert Counter((a[0][:2], a[source][2]) for a, _ in pool) == Counter(
                {(y[:2], y[2]): len(pool) // 8 for y in TRIPLES}
            )
    expect = (48, 48, 32, 40, 40, 80) if turn else (48, 40, 40, 48, 32, 72)
    assert tuple(counts) == expect

    # The original L and R inputs become the M and N poles on the turned gate.
    poles = {
        (target, s): raw[old, s]
        for target, old in zip((0, 4, 7), (0, 1, 2) if turn else (0, 4, 7), strict=True)
        for s in SIGNS
    }
    for (axis, s), tickets in poles.items():
        raw_z = Counter(a[0] for a, _ in tickets)
        for z in SIGNS:
            assert len({raw_z[y] for y in TRIPLES if prod(y) == z}) == 1
        for setting in (0, 4, 7):
            mean = F(sum(prod(a[setting]) for a, _ in tickets), len(tickets))
            assert mean == (s if axis == setting else F(-s, 2))

    def first_v(y, word):
        return {signs(word)[0]: 1}

    def first_u(y, word):
        return {signs(word)[1]: 1}

    assert compare(poles, first_v) == (F(1, 4), 1)
    assert compare(poles, first_u) == (0, F(1, 2))
    words = sorted({w for a, w in rows.values()})
    assert len(words) == 4
    # All deterministic binary reports of V's complete local word.
    tests = Counter()
    for labels in product((0, 1), repeat=4):
        labels_by_word = dict(zip(words, labels, strict=True))
        tests[compare(poles, lambda y, w: {labels_by_word[w]: 1})] += 1
    assert tests == {(0, F(1, 2)): 4, (F(1, 8), F(3, 4)): 8, (F(1, 4), 1): 4}
    for k in range(9):
        rate = F(k, 8)

        def erasure(y, w):
            return {None: 1 - rate, signs(w)[0]: rate}

        assert compare(poles, erasure) == (rate / 4, (1 + rate) / 2)

    # An asymmetric ternary instrument depending also on the junction record.
    def conditional(y, w):
        a, b, u = y
        v = signs(w)[0]
        return {0: F(2 + a * v, 8), 1: F(2 + b * u, 8), 2: F(4 - a * v - b * u, 8)}

    assert compare(poles, conditional) == (F(1, 16), F(5, 8))
    return counts


def main():
    device = SOURCE / "device.py"
    assert sha256(device.read_bytes()).hexdigest() == DEVICE_DIGEST
    enroll = run_path(str(device))["enroll"]
    direct = archive(SOURCE, SOURCE_DIGEST)
    late = archive(SOURCE / "after", AFTER_DIGEST)
    assert [b["mount"] for b in direct] == [[4, 1], [5, 1], [6, -1]]
    for base, lab in zip(direct, late, strict=True):
        rows = read(base, lab)
        print(
            base["mount"],
            "Z L R M N T, straight and turned split counts",
            panel(rows, enroll, 0),
            panel(rows, enroll, 1),
        )
    print(
        "384 matched instructions, 3072 direct settings. All disclosure checks passed."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
