"""A paired charge comparison inside two commissioned Level 202 hexagons."""

import argparse
import cmath
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, product
import json
from math import acos, exp, sqrt
from pathlib import Path
import subprocess

import sympy as sp

from ....electric import ElectricField
from ..coherent_reference import measure as native
from ..light_balance.support import measure as support
from ..light_balance.support.fringe import measure as fringe

OUT = Path(__file__).with_name("readings.json")
FACES = [
    [1553752000 + v for v in f]
    for f in ([688, 664, 667, 666, 689, 691], [644, 968, 971, 969, 646, 647])
]
LEFT, RIGHT = FACES
BRIDGE = (LEFT[0], RIGHT[0])
EDGES = [e for f in FACES for e in support.walk(f)] + [BRIDGE]
SITES = LEFT + RIGHT
CUTS = sp.Matrix([[int(x == a) - int(x == b) for a, b in EDGES] for x in SITES])
LOOPS = sp.Matrix([[int(e in list(support.walk(f))) for f in FACES] for e in EDGES])
assert LOOPS.T * LOOPS == 6 * sp.eye(2) and not any(CUTS * LOOPS)
LIFT = CUTS.T * (CUTS * CUTS.T + sp.ones(12)).inv()
START = {x: s for f in FACES for x, s in zip(f, [0, 6, 1, 2, 3, 4], strict=True)}
COLUMNS = list(native.columns())
STRICT = [row[3:] for row in COLUMNS if row[:3] == ["repair", 6, 0]]
SWAPS = {(x, y): row[:3] for op, x, y, *row in COLUMNS if op == "exchange"}


def check_source(data, collider):
    source = data["source"]
    faces = source["faces"] + [
        r["face"] for r in source["neighbours"] if not r["abstentions"]
    ]
    for face in FACES:
        assert any(
            set(support.walk(face)) == set(support.walk(candidate))
            for f in faces
            for candidate in (f, f[::-1])
        )
    assert BRIDGE in list(support.walk(source["faces"][0])) or BRIDGE[::-1] in list(
        support.walk(source["faces"][0])
    )
    assert data["manifest_sha256"] == support.l.MANIFEST
    if collider is not None:
        assert support.archive(collider) == source
        wasm = subprocess.check_output(["node", native.HERE / "columns.mjs", collider])
        assert sorted(json.loads(wasm)) == sorted(COLUMNS)
    return {str(x): source["load_and_thirds"][str(x)] for x in SITES}


def active(labels):
    quiet = {
        (x, y)
        for op, x, y, a, b, d, _, _, amp in COLUMNS
        if op == "repair" and (a, b, d, amp) == (x, y, 0, 2)
    }
    return [(x, y) for x, y in EDGES if (labels[x], labels[y]) not in quiet]


def gradient(labels):
    q = sp.Matrix([native.Q[labels[x]] for x in SITES])
    e = LIFT * q
    assert CUTS * e == q and not any(LOOPS.T * e)
    return e


def work(e):
    return e.dot(e) / 36


def swap(labels, field, x, y):
    a, b, kick = SWAPS[labels[x], labels[y]]
    labels[x], labels[y] = a, b
    if (x, y) in EDGES:
        field[EDGES.index((x, y))] += kick
    else:
        field[EDGES.index((y, x))] -= kick


def bill(labels, field):
    assert not active(labels)
    e = gradient(labels)
    r = field - e
    assert LOOPS * (LOOPS.T * r) / 6 == r
    interior = [work(e[i : i + 6, :]) for i in (0, 6)]
    bridge = e[-1] ** 2 / 36
    assert sum(interior) + bridge == work(e)
    assert work(e) + work(r) == work(field)
    replay = ElectricField(
        EDGES, dict(zip(EDGES, map(Fraction, field), strict=True)), faces=FACES
    )
    traces = [[], []]
    for _ in range(3):
        assert replay.read(*BRIDGE) == e[-1]
        for f, trace in zip(FACES, traces, strict=True):
            trace.append(replay.read(f[0], f[1]))
        replay.step()
    for i, (p, q, t) in zip((0, 6), traces, strict=True):
        assert (3 * p - 4 * q + 3 * t) / 2 == e[i]
    assert e[-1] == sum(native.Q[labels[x]] for x in LEFT)
    return dict(
        lower_slots=[[i for i, x in enumerate(f) if labels[x] == 5] for f in FACES],
        stationary_thirds=list(map(str, e)),
        charges=[int(e[-1]), int(-e[-1])],
        spoke_thirds=[list(map(str, trace)) for trace in traces],
        interior=list(map(str, interior)),
        bridge=str(bridge),
        stationary=str(work(e)),
        turns=list(map(int, LOOPS.T * field)),
        radiation=str(work(r)),
        vacuum_probability=round(exp(-float(work(r)) / sqrt(5)), 14),
    )


def launch(terms, cross=True, relax=False):
    labels = START.copy()
    field = gradient(labels)
    for f, (a, b, d, coin, contrast, twice) in zip(FACES, terms, strict=True):
        assert (coin, contrast) in ((0, 2), (1, 2))
        assert (a, b, d, twice) in ((4, 5, 3, 1), (5, 4, 0, -1))
        labels[f[1]], labels[f[0]] = a, b
        field[EDGES.index((f[0], f[1]))] -= d
    if cross:
        swap(labels, field, *BRIDGE)
    for f in FACES:
        swap(labels, field, f[0], f[5])
    assert all(labels[f[0]] == 4 for f in FACES)
    if relax:
        # Test a new booking on a stationary charged preparation.
        field = gradient(labels)
        (f,) = [f for f in FACES if labels[f[1]] == labels[f[5]] == 5]
        swap(labels, field, f[5], f[0])
    return bill(labels, field)


def spectrum(free_roots):
    sites = [f[i] for f in FACES for i in ((0, 1, 5) if free_roots else (1, 5))]
    for lowers in combinations(sites, 2):
        labels = {
            x: (5 if x in lowers else 4) if i in (0, 1, 5) else START[x]
            for f in FACES
            for i, x in enumerate(f)
        }
        b = bill(labels, gradient(labels))
        yield [b[k] for k in ("lower_slots", "charges", "stationary")]


def detector(blank, paired):
    # Select an unmoved opening at the receiver. Undo the bookings after
    # the dwell. Reverse the donor's column and count both blank quadratures.
    gap = sp.Rational(paired["stationary"]) - sp.Rational(blank["stationary"])
    occupation = float(sp.Rational(paired["radiation"])) / sqrt(5)
    angle = acos(2 / 3)
    rates = []
    for n in (1, 2, 3):
        z = cmath.exp(
            -1j * n * float(gap) / 3 + occupation * (cmath.exp(-1j * n * angle) - 1)
        )
        rates.append(fringe.rates_for(z))
    return dict(rates=rates, marked=[0.5, 0.5], **fringe.decode(rates))


def run(collider=None):
    raw = support.OUT.read_bytes()
    source = json.loads(raw)
    homes = check_source(source, collider)
    assert active(START) == [(f[0], f[1]) for f in FACES]
    pairs, relaxed, weights = {}, {}, {}
    for terms in product(STRICT, repeat=2):
        bits = "".join(str(t[2] // 3) for t in terms)
        weights[bits] = weights.get(bits, 0) + sp.Rational(
            (terms[0][-1] * terms[1][-1]) ** 2, 16
        )
        b = launch(terms)
        assert pairs.setdefault(bits, b) == b
        assert launch(terms, cross=False)["charges"] == [0, 0]
        if b["charges"][0]:
            c = launch(terms, relax=True)
            assert relaxed.setdefault(bits, c) == c
    assert sum(weights.values()) == 1
    assert detector(pairs["00"], pairs["01"]) == detector(pairs["00"], pairs["10"])
    return dict(
        release=source["release"],
        run=source["run"],
        lead=source["lead"],
        manifest_sha256=source["manifest_sha256"],
        receipts_sha256=sha256(raw).hexdigest(),
        scope="Commissioned openings, parked exterior, static gradients and c5 fluctuations. Calculated probabilities.",
        faces=FACES,
        bridge=list(BRIDGE),
        archived_load_and_thirds=homes,
        initial={str(x): s for x, s in START.items()},
        signed_terms=STRICT,
        weights={k: str(v) for k, v in sorted(weights.items())},
        by_moved_bits=dict(sorted(pairs.items())),
        without_bridge_exchange=[0, 0],
        reversal=detector(pairs["00"], pairs["01"]),
        relaxed_root=relaxed,
        fixed_root_placements=list(spectrum(False)),
        all_placements=list(spectrum(True)),
        rest_energy=None,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    body = json.dumps(run(args.collider), indent=2) + "\n"
    if args.verify:
        assert OUT.read_text() == body
    else:
        OUT.write_text(body)
