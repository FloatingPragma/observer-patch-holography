"""Post-repair price at the six-exchange source, before and after calibration."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import sympy as s

from ...release import read as r
from .series import Atlas

HERE = Path(__file__).resolve().parent
EXTRA = HERE / "extension.json"
HALO = r.static.leak.halo
FACES = (22, 24, 55)
MASKS = ((0, 1, 2, 6), (3, 4, 5, 6), (0, 1, 2, 7), (3, 4, 5, 7))
BOUND = s.Rational(4, 10**12)


def geometry(collider=None):
    blocks = [json.loads(p.read_bytes()) for p in (HALO.PARENT, HALO.HALO)]
    data = json.loads(r.OUT.read_bytes())
    assert sha256(r.ballots.FILE.read_bytes()).hexdigest() == data["ballots_sha256"]
    stored = json.loads(r.static.OUT.read_bytes())
    for key, f in zip(("geometry", "halo"), (HALO.PARENT, HALO.HALO), strict=True):
        assert sha256(f.read_bytes()).hexdigest() == stored[key]
    if collider:
        assert json.loads(json.dumps(r.run(collider))) == data
        r.static.chart(collider)
    extra = json.loads(EXTRA.read_bytes())
    for block in extra:
        if collider:
            current = {
                key: [x for b in blocks for x in b[key]] for key in ("faces", "missing")
            }
            assert HALO.archive(current, collider) == block
        blocks.append(block)
    return Atlas(blocks), data


def inputs(chart):
    links, D, C, _ = chart
    low = [r.setup(links, D, False, rev)[1] for rev in (False, True)]
    P = (low[0] + low[1]) / 2
    delta = r.setup(links, D, True, False)[1] - low[0]
    assert not any(C.T * delta)
    edges = []
    units = []
    for path in (r.X, r.Y):
        for sign in (-1, 1):
            for k in range(1, len(path), 2):
                pair = path[k], path[k + sign]
                e = s.zeros(len(links), 1)
                r.put(e, links, *pair, 1)
                edges.append(pair)
                units.append(e)
    U = s.Matrix.hstack(*units)
    assert U.T * U == s.eye(8) and U.T * P == -3 * s.ones(8, 1) / 2
    assert not any(U.T * delta) and not any(P.T * delta)
    drives = [C[:, i] for i in FACES]
    for v in drives:
        assert not any(D * v) and not any(U.T * v)
        assert not any(x * y for x, y in zip(v, delta, strict=True))
    return [*units, P, *drives], edges, delta


def checks(chart, edges, delta):
    links, D, C, _ = chart
    b = {int(k): v for k, v in json.loads(r.ballots.FILE.read_bytes()).items()}
    reference = None
    rows = []
    for high, block in [
        (False, ()),
        (False, (1042,)),
        (False, (936,)),
        (False, (1042, 936)),
        (True, ()),
    ]:
        index = int(high or 1042 in block) + 2 * int(high or 936 in block)
        for rev in (False, True):
            stock, e = r.setup(links, D, high, rev, block)
            assert e == r.setup(links, D, False, rev)[1] + int(high) * delta
            # Prelaunch controls use the same strokes in every arm.
            if reference is None:
                reference = []
                for f in FACES:
                    choices = [
                        k
                        for k, (i, j) in enumerate(links)
                        if C[k, f] and abs(r.Q[stock[i]] - r.Q[stock[j]]) == 1
                    ]
                    word, w = r.static.source.turn(stock, links, C[:, f], choices)
                    if w != C[:, f]:
                        word = word[::-1]
                    reference.append(word)
            for which in ("both", "X", "Y"):
                sample = stock.copy()
                for j, i in enumerate(r.DOUBLES):
                    if (which == "X" and j == 3) or (which == "Y" and j < 3):
                        sample[i] = 5
                for f, word in zip(FACES, reference, strict=True):
                    for sign in (-1, 1):
                        u, q, tags = r.static.source.stroke(sample, links, word[::sign])
                        assert (
                            q == sample
                            and u == sign * C[:, f]
                            and all(v == k for k, v in tags.items())
                        )
                assert D * e == s.Matrix([r.Q[sample[i]] for i in sorted(sample)])
                target = [
                    edges[k]
                    for k in MASKS[index]
                    if which == "both" or (k < 6) == (which == "X")
                ]
                assert sorted(r.service(b, sample)) == sorted(target)
        rows.append({"high": high, "block": list(block), "mask": index})
    return rows, [list(w) for w in reference]


def expected(G, counts, split):
    """Mean increment over the same incoming field. Counts enter linearly."""
    incoming = s.Matrix([0] * 8 + [1] + list(counts))

    def bill(selected):
        u = sum((s.eye(12)[:, j] for j in selected), s.zeros(12, 1))
        cross = 3 * incoming.dot(G * u)
        second = s.Rational(9, 4) * (u.dot(G * u) + sum(G[j, j] for j in selected))
        return (cross + second) / 36

    return s.Matrix(
        [
            (bill(mask[:3]) + bill(mask[3:])) / 2 if split else bill(mask)
            for mask in MASKS
        ]
    )


def design(G, split):
    def targets(v):
        return s.Matrix([v[0], v[3], v[1] - v[2]])

    base = targets(expected(G, [0] * 3, split))
    map_ = s.Matrix.hstack(
        *(targets(expected(G, col, split)) - base for col in s.eye(3).columnspace())
    )
    solution = map_.inv() * (-base)
    # Rational probabilities, held fixed across exterior completions.
    return [s.Rational(round(x * 10**12), 10**12) for x in solution]


def run(collider=None):
    atlas, data = geometry(collider)
    chart = r.chart()
    inputs_, edges, delta = inputs(chart)
    rows, words = checks(chart, edges, delta)
    assert not atlas.step({e: w for e, w in zip(chart[0], delta, strict=True) if w})
    eye, G, err = atlas.gram(chart[0], inputs_)
    assert err < s.Rational(2, 10**13)
    cases = []
    for name in ("original", "together", "separate"):
        separate = name == "separate"
        counts = design(G, separate) if name != "original" else [s.Rational(0)] * 3
        p = s.Matrix([0] * 8 + [1] + counts)
        assert p.dot(eye * p) < 30**2
        assert (2 * 30 * 6 + 36) * err / 36 + s.Rational(1, 10**14) < BOUND
        assert not any(expected(eye, counts, separate))
        bills = expected(G, counts, separate)
        interaction = bills[0] + bills[3] - bills[1] - bills[2]
        if separate:
            assert interaction == 0 and max(map(abs, bills)) < s.Rational(1, 10**14)
        else:
            assert s.Rational(19175, 10**8) < interaction < s.Rational(19177, 10**8)
            if name == "together":
                assert max(
                    abs(bills[0]), abs(bills[3]), abs(bills[1] - bills[2])
                ) < s.Rational(1, 10**14)
        cases.append(
            dict(
                name=name,
                mean_turns=list(map(str, counts)),
                increments=[round(float(y), 14) for y in bills],
                mixed=round(float(interaction), 14),
                net=round(float(s.Rational(1, 6) + bills[3] - bills[0]), 14),
            )
        )
    keys = ("release", "run", "manifest_sha256", "lead", "blocks")
    return dict(
        **{k: data[k] for k in keys},
        extension_sha256=sha256(EXTRA.read_bytes()).hexdigest(),
        face_count=len(atlas.sizes),
        faces=FACES,
        words=words,
        arms=rows,
        increment_error="4e-12",
        cases=cases,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    p.add_argument("--collider", type=Path)
    args = p.parse_args()
    out = json.dumps(run(args.collider), indent=2)
    if args.verify:
        assert json.loads(out) == json.loads((HERE / "readings.json").read_bytes())
        print("Verified both releases and the common additive and quadratic balances.")
    else:
        print(out)
