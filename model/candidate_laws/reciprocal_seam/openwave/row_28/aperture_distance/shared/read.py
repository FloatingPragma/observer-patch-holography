"""What two disjoint receivers can recover in common from electric reports."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

import sympy as sp

from .. import flashes as f

HERE = Path(__file__).resolve().parent
PAIR = (5, 7)
CAL = (95, 96, 114, 115)
ERROR = F(1, 10**10)


def common(panel, neighbours, pair=PAIR):
    """r = -C_i E on a six-sided unit face. Previous reports are quiet."""
    last = [0] * 6
    total = F(0)
    out = []
    for row in panel:
        for k in pair:
            options = {
                a - b + total
                for a, b, j in zip(row, last, neighbours, strict=True)
                if k == j
            }
            assert len(options) == 1
            out.append(options.pop())
        total += sum(row) / F(9)
        last = row
    return tuple(out)


def normalize(v):
    first = v[0] + v[1]
    assert first > 0
    return [x / first for x in v[:4]]


def record(root=None):
    s, cols, n, d, *_ = f.pilot.geometry(root)
    sides = f.pilot.signs(cols)
    rims = {k: f.sky.rim(cols[k], n[k]) for k in f.LISTEN}

    def owners(j):
        return {u for e in cols[j] for u in e}

    assert f.pilot.HOME in owners(2) and owners(2).isdisjoint(owners(18))
    neighbours = {
        k: [next(j for j in sides[e] if j != k) for e in rims[k]] for k in f.LISTEN
    }
    assert set(neighbours[2]) & set(neighbours[18]) == set(PAIR)

    def observe(x):
        rows = {k: [] for k in f.LISTEN}
        for nxt in f.pilot.direct(cols, n, x, 6):
            assert all(len(sides[e]) == 2 for e, v in x.items() if v)
            for k in f.LISTEN:
                rows[k].append(tuple(-cols[k][e] * nxt.get(e, F(0)) for e in rims[k]))
            x = nxt
        if not all(not any(map(any, w[:3])) and any(w[3]) for w in rows.values()):
            return None
        panels = {k: w[3:] for k, w in rows.items()}
        a, b = [common(panels[k], neighbours[k]) for k in f.LISTEN]
        assert a == b
        return panels, a

    data = {}
    for j, col in enumerate(cols):
        if (
            d[j] != 5
            or not f.sky.rim(col, n[j])
            or any(owners(j) & owners(k) for k in rims)
        ):
            continue
        item = observe(col)
        if item is not None:
            data[j] = item
    assert len(data) == 12
    held = set(data) - set(CAL)
    assert set(f.SEND) <= held

    def operator(ids, k, length):
        return sp.Matrix(
            [
                list(sum(data[j][0][k][:length], ()))
                if k
                else list(data[j][1][: 2 * length])
                for j in ids
            ]
        ).T

    ranks = []
    for m in range(1, 4):
        u, v, h = [operator(data, k, m) for k in (*f.LISTEN, None)]
        union = u.col_join(v)
        a, b, c = u.rank(), v.rank(), union.rank()
        assert u.col_join(h).rank() == a and v.col_join(h).rank() == b
        ranks.append([a, b, c, a + b - c, h.rank()])
    assert ranks == [[3, 5, 6, 2, 2], [7, 9, 12, 4, 4], [11, 12, 12, 11, 6]]

    def compare(k, ids, pair=PAIR):
        return sp.Matrix(
            [common(data[j][0][k][:2], neighbours[k], pair) for j in ids]
        ).T

    transfer = compare(18, CAL) * compare(2, CAL).inv()
    assert transfer == sp.eye(4)
    assert compare(18, sorted(held)) == transfer * compare(2, sorted(held))
    bad = compare(18, sorted(held), (19, 7)) - transfer * compare(2, sorted(held))
    wrong = [j for j, col in zip(sorted(held), bad.T.tolist(), strict=True) if any(col)]
    assert wrong
    a = operator(f.SEND, None, 3)
    assert [a[:k, :].rank() for k in (2, 4, 6)] == [2, 3, 4]
    blind = sp.Matrix([0, -8843, -231, 1277])
    assert a[:4, :] * blind == sp.zeros(4, 1) and a * blind != sp.zeros(6, 1)
    selected = list(a.T.rref()[1])
    inverse = a[selected, :].inv()
    gain = max(sum(map(abs, row)) for row in inverse.tolist())
    bound = gain * F(10, 3) * ERROR
    assert bound < F(1, 25)
    trials = []
    for word in ((1, -1, 1, -1), (2, 1, -3, 2)):
        x = {
            e: z * w
            for j, z in zip(f.SEND, word, strict=True)
            for e, w in cols[j].items()
        }
        panels, observed = observe(x)
        assert a * sp.Matrix(word) == sp.Matrix(observed)
        assert inverse * sp.Matrix(observed)[selected, :] == sp.Matrix(word)
        trials.append(dict(word=word, panels=panels, reconstructed=observed))
    forms = {j: normalize(data[j][1]) for j in data}
    for v in forms.values():
        assert (v[:2] == [1, 0] and v[3] == F(1, 18)) or (
            v[:2] == [0, 1] and v[2] == F(1, 45)
        )
    assert forms[116][0] == 1 and all(forms[j][1] == 1 for j in f.SEND[1:])
    assert len({forms[j][3] for j in f.SEND[1:]}) == 3
    return dict(
        release=s["release"],
        manifests=s["manifests_sha256"],
        ports_sha256=s["ports_sha256"],
        home=f.pilot.HOME,
        neighbours=neighbours,
        rims=rims,
        channels=PAIR,
        panels_and_common=data,
        calibration=CAL,
        check=sorted(held),
        wrong_19=wrong,
        ranks=ranks,
        normalized=forms,
        four=f.SEND,
        blind=blind.T.tolist()[0],
        after_six=(a * blind).T.tolist()[0],
        select=selected,
        inverse=inverse.tolist(),
        amplification=gain,
        per_side_error=ERROR,
        maximum_coefficient_error=bound,
        trials=trials,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    print(json.dumps(record(ap.parse_args().mounted), default=str, indent=2))
