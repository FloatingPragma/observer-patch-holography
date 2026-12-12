"""Compare four boundary sources for every real split on one balanced opening."""

import argparse
from itertools import product
import json
from pathlib import Path
import subprocess

import sympy as sp

from ...row_02.coherent_reference import measure as native
from ...row_02.ring_reference.walls import measure as w

# Dependency ranks in the order of w.EDGES. They order services, not clocks.
RANKS = (
    4,
    10,
    12,
    29,
    25,
    26,
    20,
    18,
    22,
    40,
    41,
    44,
    43,
    38,
    37,
    6,
    5,
    28,
    3,
    1,
    24,
    23,
    4,
    17,
    18,
    39,
)
T = sp.Symbol("t", real=True)
Q = (0, 1, 1, 1, -3 * T, -3 * (1 - T), -3)
PEAK = sp.Rational(27, 704)
BEFORE = sp.Rational(1559, 1980)


def archive(collider):
    assert w.authenticate(collider) == json.loads(w.OUT.read_bytes())["archive"]
    get = w.l.native(w.l.ARCHIVE, collider.resolve() / "docs/LSS")

    def rank(a, b):
        _, peers, _, _, row, _ = get(w.l.A + a - 664)
        i = 8 + 2 * peers.index(w.l.A + b - 664)
        return row[i] + 256 * row[i + 1]

    for (a, b), r in zip(w.EDGES, RANKS, strict=True):
        assert rank(a, b) == rank(b, a) == r
    wasm = subprocess.check_output(["node", native.HERE / "columns.mjs", collider])
    assert sorted(json.loads(wasm)) == sorted(native.columns())


def prepare(reverse=True):
    labels = dict(zip(w.OWNERS, [6, 0, 1, 2, 3] * 4 + [0] * 4, strict=True))
    if reverse:
        labels[970], labels[973] = 0, 6
    return labels


def schedule(labels):
    """Both orders have the same final loads. Keep all signed terms per opening."""
    slots = labels.copy()
    strict = {}
    for _, (a, b) in sorted(zip(RANKS, w.EDGES, strict=True)):
        terms = w.repair_terms(slots[a], slots[b])
        if len(terms) == 1:
            (term,) = terms
            assert (term.left, term.right, term.flux) == (slots[a], slots[b], 0)
        else:
            assert len(terms) == 4
            assert {t.collar[0] for t in terms} == {0, 1}
            assert {(t.left, t.right, 2 * t.amplitude) for t in terms} == {
                (4, 5, 1),
                (5, 4, -1),
            }
            strict[a, b] = terms
            slots[a], slots[b] = 4, 5
    return strict


def check():
    data = json.loads(w.OUT.read_bytes())
    assert data["manifest_sha256"] == w.l.MANIFEST
    initial = prepare()
    strict = schedule(initial)
    assert set(strict) == set(w.OPEN)
    assert (970, 1017) in schedule(prepare(False))
    # Retain both coin outcomes. A bit indicates label 5 at the second site.
    for terms in strict.values():
        for bit in (0, 1):
            assert (
                sum(t.amplitude**2 for t in terms if (t.right == 5) == bit) == sp.S.Half
            )

    d = sp.Matrix([[int(x == a) - int(x == b) for a, b in w.EDGES] for x in w.OWNERS])
    lift = d.T * (d * d.T + sp.ones(24)).inv()
    opening = sp.Matrix([Q[initial[x]] for x in w.OWNERS])
    start = lift * opening
    assert d * start == opening
    assert start.dot(start) / 36 == BEFORE
    costs = {}
    for bits in product((0, 1), repeat=4):
        name = "".join(map(str, bits))
        original = data["trials"][name]
        labels = initial.copy()
        raw = start.copy()
        for i, ((a, b), bit) in enumerate(zip(w.OPEN, bits, strict=True)):
            left, right = (4, 5) if bit else (5, 4)
            delta = Q[left] - Q[initial[a]]
            assert sp.expand(delta + Q[right] - Q[initial[b]]) == 0
            for term in strict[a, b]:
                if term.left == left:
                    assert term.flux == delta.subs(T, 0)
            labels[a], labels[b] = left, right
            raw[5 * i] += delta
        charges = sp.Matrix([Q[labels[x]] for x in w.OWNERS])
        assert (d * raw - charges).expand().is_zero_matrix
        for i in range(20):
            window = (w.RIM + w.RIM)[i : i + 5]
            cut = sp.Matrix([int(x in window) for x in w.OWNERS]).T * d
            sign = bits[(i // 5 + 1) % 4] - bits[i // 5] if i % 5 == 1 else 0
            assert original["hits"].get(str(window[0]), 0) == 3 * sign
            assert sp.expand((cut * raw)[0] - 3 * (1 - 2 * T) * sign) == 0
        e = lift * charges
        cost = sp.expand(e.dot(e) / 36)
        assert sp.expand((raw - start).dot(e + start) / 36 - cost + BEFORE) == 0
        excess = sp.Rational(original["excess"])
        assert 0 <= excess <= PEAK
        assert (excess == PEAK) == (bits[1] != bits[2])
        assert (
            sp.expand(
                cost
                - BEFORE
                - 51 * T * (T - 1) / 55
                + (PEAK - excess) * (1 - 2 * T) ** 2
            )
            == 0
        )
        costs[name] = cost
    return costs


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--collider", type=Path, help="Also verify the mounted release and Collider"
    )
    args = parser.parse_args()
    if args.collider:
        archive(args.collider)
    for word, cost in check().items():
        print(word, "stationary change", sp.factor(cost - BEFORE))
