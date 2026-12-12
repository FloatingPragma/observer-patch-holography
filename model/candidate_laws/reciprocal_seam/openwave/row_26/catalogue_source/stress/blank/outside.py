"""Disjoint observer reconstruction one free record after the same opening."""

from fractions import Fraction as F
from pathlib import Path
import json
from sympy import Matrix, zeros
from ...opening import price
from . import response as b

HERE = Path(__file__).resolve().parent


def disjoint():
    rows = json.loads((price.HERE / "sample.json").read_bytes())[1]
    ids, lower, upper, lap = price.chart(rows, 5)
    u, v = 1360241572, 1360241575
    starts = []
    for colours in price.COLOURS[1]:
        q = Matrix([int(i in colours) - 3 * int(i == u) for i in ids])
        potentials = lower * q
        assert potentials == upper * q
        outer = zeros(lap.rows - len(ids), 1)
        assert lap * potentials.col_join(outer) == q.col_join(outer)
        starts.append(dict(zip(ids, map(F, potentials), strict=True)))
    patch = next(
        x for x in price.send.m.source_data()[1] if x["ids"][:2] == [77348, 77458]
    )
    edge = next(i for i, t in enumerate(patch["taps"]) if [t[0], t[3]] == [u, v])
    pulse = [3 * int(i == edge) for i in range(len(patch["taps"]))]
    move = price.send.step(patch, pulse)
    out = []
    for j, t in enumerate(patch["taps"]):
        if not move[j] or {t[0], t[3]} & {u, v}:
            continue
        assert move[j] == F(-1, 3)
        left, right = patch["left"][j], patch["right"][j]
        assert min(left, right) >= 0 and left != right
        assert min(patch["corners"][left], patch["corners"][right]) == 6
        shifts = []
        for V in starts:
            z = V[t[0]] - V[t[3]]
            shifts.extend((z, z + move[j]))
        out.append(([t[0], t[3]], shifts))
    assert len(out) == 6
    for k in (1, 2):

        def delta(t):
            return starts[k][t[0]] - starts[k][t[3]] - starts[0][t[0]] + starts[0][t[3]]

        de = delta(patch["taps"][edge])
        for partner in (u, v):
            near = [
                j
                for j, t in enumerate(patch["taps"])
                if partner in (t[0], t[3]) and j != edge
            ]
            assert len(near) == 2
            assert all(move[j] == F(-1, 3) for j in near)
            assert sum(delta(patch["taps"][j]) for j in near) == de
        assert sum(shifts[2 * k] - shifts[0] for _, shifts in out) == -4 * de
    return out


def run():
    _, rates, pin = b.inputs()
    taps = disjoint()
    results = {}
    for name, x in b.DIRECTIONS.items():
        p = [F(1, 4), F(1, 12)] * 3
        u = [sgn * F(d, 2) for d in x for sgn in (-1, 1)]
        exact = bound = F(0)
        for _, shifts in taps:
            exact += b.moment(shifts, u, 2) / 36
            gram = b.gram_bound(shifts, p, 3) * b.gram_bound(shifts, u, 3)
            bound += 32 * b.ceil_sqrt(gram) * b.EPS / (18 * (1 - b.EPS))
        W = sum(d * a for d, a in zip(x, rates, strict=True))
        assert F(9, 4) * exact == W
        err = F(9, 4) * bound
        assert err < F(1, 1000)
        results[name] = dict(work=str(W), error=str(err))
    return dict(
        manifest_sha256=b.PIN,
        phases_sha256=pin,
        contacts=[dict(pair=t, shifts=list(map(str, m))) for t, m in taps],
        slopes=results,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep checks enabled")
    print(json.dumps(run(), indent=2))
