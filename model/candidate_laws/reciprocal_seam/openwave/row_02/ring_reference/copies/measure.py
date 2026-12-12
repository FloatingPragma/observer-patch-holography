"""Price two ordinary displacements from the local readings, then open return paths."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import sympy as sp

from .....electric import ElectricField
from .. import measure as rings

OUT = Path(__file__).with_name("readings.json")
BASE = 1553752000
LEFT, RIGHT = [
    [BASE + x for x in face]
    for face in ([664, 688, 691, 689, 666, 667], [996, 1016, 1019, 1018, 997, 999])
]
CONTACTS = [(LEFT[0], LEFT[1]), (RIGHT[0], RIGHT[5])]
BRIDGE = (LEFT[0], RIGHT[0])
WEIGHTS = (10816, -23439, 20277, -9477, 2187)


def stationary(trace):
    return sum(a * x for a, x in zip(WEIGHTS, trace, strict=True)) / 364


def apparatus(faces):
    edges = sorted(
        {tuple(sorted(e)) for face in faces for e in rings.support.walk(face)}
        | {BRIDGE}
    )
    owners = sorted(set(sum(faces, [])))
    d = sp.Matrix([[int(i == x) - int(i == y) for x, y in edges] for i in owners])
    lift = d.T * (d * d.T + sp.ones(len(owners))).inv()
    stock = dict.fromkeys(owners, 4)
    for face, (x, y) in zip((LEFT, RIGHT), CONTACTS, strict=True):
        stock.update(zip(face[2:5], (1, 2, 3), strict=True))
        stock[x], stock[y] = 6, 0

    def gradient(labels):
        q = sp.Matrix([rings.native.Q[labels[i]] for i in owners])
        e = lift * q
        assert d * e == q
        return dict(zip(edges, map(F, e), strict=True))

    def work(values):
        return sum(x * x for x in values) / 36

    start = gradient(stock)
    for x, y in CONTACTS:
        assert start[x, y] == F(-3, 2)
    quiet = {
        (x, y)
        for op, x, y, a, b, k, _, _, amp in rings.COLUMNS
        if op == "repair" and (x, y, 0, 2) == (a, b, k, amp)
    }

    def active(labels):
        return {(x, y) for x, y in edges if (labels[x], labels[y]) not in quiet}

    assert active(stock) == set(CONTACTS)
    results = {}
    for bits in product((0, 1), repeat=2):
        key = "".join(map(str, bits))
        labels = stock.copy()
        raw = start.copy()
        for (x, y), move in zip(CONTACTS, bits, strict=True):
            labels[x], labels[y] = (4, 5) if move else (5, 4)
            raw[x, y] += 3 * move
            if move:
                assert rings.SWAPS[6, 0] == [0, 6, 3]
        assert not active(labels)
        e = gradient(labels)
        assert work(start.values()) == work(raw.values())
        radiation = work(raw[k] - e[k] for k in edges)
        assert work(e.values()) + radiation == work(raw.values())
        field = ElectricField(edges, raw, faces=faces)
        traces = [[], []]
        for _ in range(5):
            for trace, edge in zip(traces, CONTACTS, strict=True):
                trace.append(field.read(*edge) - start[edge])
            assert all(field.enclosed(f) == 0 for f in (LEFT, RIGHT))
            field.step()
        steady = list(map(stationary, traces))
        assert steady == [e[k] - start[k] for k in CONTACTS]
        inferred = (
            sum((t[0] - s) * t[0] for s, t in zip(steady, traces, strict=True)) / 36
        )
        assert inferred == radiation
        results[key] = dict(
            change=[list(map(str, t)) for t in traces],
            steady=list(map(str, steady)),
            stationary=str(work(e.values())),
            radiation=str(inferred),
        )
    # Use only the left move to predict the later joint reading, including the mutual term.
    single = F(results["10"]["radiation"])
    remote = F(results["10"]["steady"][1])
    prediction = 2 * single - remote / 6
    assert (
        str(single) == results["01"]["radiation"]
        and str(prediction) == results["11"]["radiation"]
    )
    placements = []
    free = [x for x in owners if stock[x] in (0, 4, 6)]
    for pair in combinations(free, 2):
        labels = stock | {x: 5 if x in pair else 4 for x in free}
        placements.append(
            dict(lowers=list(pair), stationary=str(work(gradient(labels).values())))
        )
    placements.sort(key=lambda row: F(row["stationary"]))
    return dict(
        faces=faces,
        initial={str(x): stock[x] for x in owners},
        trials=results,
        independent=str(2 * single),
        interaction=str(-remote / 6),
        joint_prediction=str(prediction),
        placements=placements,
    )


def run(collider=None):
    raw = rings.support.OUT.read_bytes()
    data = json.loads(raw)
    rings.check_source(data, collider)
    full = data["charts"][3]["faces"]
    available = data["source"]["faces"] + [
        r["face"] for r in data["source"]["neighbours"] if not r["abstentions"]
    ]
    assert len(full) == 4 and all(f in available for f in full)
    assert full[2] == LEFT
    assert any(
        set(rings.support.walk(RIGHT)) == set(rings.support.walk(f))
        for f in (full[3], full[3][::-1])
    )
    outcomes = Counter()
    for a, b in product(rings.STRICT, repeat=2):
        for x, y, k, coin, contrast, twice in (a, b):
            assert (
                (x, y, k, twice) in ((4, 5, 3, 1), (5, 4, 0, -1))
                and contrast == 2
                and coin in (0, 1)
            )
        outcomes[f"{a[2] // 3}{b[2] // 3}"] += F((a[-1] * b[-1]) ** 2, 16)
    assert len(outcomes) == 4 and set(outcomes.values()) == {F(1, 4)}
    return dict(
        release=data["release"],
        run=data["run"],
        lead=data["lead"],
        manifest_sha256=data["manifest_sha256"],
        receipts_sha256=sha256(raw).hexdigest(),
        scope="Prepared replicas. Conditional mean field differences in thirds.",
        contacts=CONTACTS,
        bridge=BRIDGE,
        probability={k: str(v) for k, v in sorted(outcomes.items())},
        separated=apparatus(full[2:]),
        connected=apparatus(full),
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
