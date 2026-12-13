"""One disjoint reading of work and a finite decoder on the same preparations."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from sympy import Matrix
from ..blank import outside as o
from . import read as b


def route():
    rows = json.loads((o.price.HERE / "sample.json").read_bytes())[1]
    keys = {i: k for i, k, *_ in rows}
    adj = {
        k: {keys.get(j) for j, m in zip(peers, mask, strict=True) if m != 3}
        for _, k, peers, _, mask, _ in rows
    }
    v, a, c, d, f, u, g = [
        1360240000 + t for t in (1575, 1573, 1594, 1595, 1592, 1572, 1544)
    ]
    assert (
        adj[a] == {v, c}
        and adj[c] == {a, d}
        and adj[d] == {c, f}
        and adj[f] == {d, u, g}
    )
    ids, lo, hi, _ = o.price.chart(rows, 5)
    for colours in o.price.COLOURS[1]:
        charge = {k: int(k in colours) - 3 * int(k == u) for k in ids}
        assert [charge[k] for k in (a, c, d, f)] == [1, 0, 0, 0]
        vector = Matrix([charge[k] for k in ids])
        assert lo * vector == hi * vector
        w = dict(zip(ids, lo * vector, strict=True))
        assert w[f] == w[g]
        x = w[c] - w[d]
        assert w[v] - w[a] == x - 1 and w[f] - w[u] == w[a] - w[c] == w[d] - w[f] == x
        assert 5 * x == 1 - (w[u] - w[v])
    return [c, d]


def control():
    """Move one positive charge onto the outside contact."""
    rows = json.loads((o.price.HERE / "sample.json").read_bytes())[1]
    ids, lo, hi, lap = o.price.chart(rows, 5)
    cols = [1360241573, 1360241574, 1360241594]
    charge = Matrix([int(i in cols) - 3 * int(i == 1360241572) for i in ids])
    assert lo * charge == hi * charge
    w = dict(zip(ids, lo * charge, strict=True))
    v = Q(w[1360241572] - w[1360241575])
    z = Q(w[1360241594] - w[1360241595])
    assert w[1360241592] == w[1360241544]
    assert 5 * z == 3 - v
    price = ((v + 3) ** 2 - v**2) / 72
    naive = Q(5, 8) * ((z - Q(1, 3)) ** 2 - z**2) + Q(5, 36)
    assert price == naive + Q(1, 6) == -Q(1, 204)
    return dict(
        colours=cols,
        v=str(v),
        z=str(z),
        uncorrected=str(naive),
        actual=str(price),
        correction="1/6",
    )


def run():
    target = route()
    ref = (o.HERE / "disjoint.json").read_bytes()
    assert json.loads(ref) == o.run()
    shifts = dict((tuple(pair), mu) for pair, mu in o.disjoint())[tuple(target)]
    assert max(map(abs, shifts)) < 1
    mu, rates, _ = b.r.inputs()
    assert all(
        5 * y == 1 - x and z == y - Q(1, 3)
        for x, y, z in zip(mu[::2], shifts[::2], shifts[1::2], strict=True)
    )
    results = {}
    for name, x in b.r.DIRECTIONS.items():
        u = [sign * Q(i, 2) for i in x for sign in (-1, 1)]
        p = [Q(1, 4), Q(1, 12)] * 3
        w = sum(t * s for t, s in zip(x, rates, strict=True))
        sq = b.r.moment(shifts, u, 2)
        assert Q(5, 4) * sq == w
        # The gain is fixed by the five-edge return and calibrated blank variance.
        dilution = (
            b.r.ceil_sqrt(b.r.gram_bound(shifts, p, 3) * b.r.gram_bound(shifts, u, 3))
            / 1023
        )
        bins = sum(map(abs, u)) * Q(1, 8 * (3 * b.UNITS) ** 2) + Q(1, 10**80)
        err = Q(55, 2) * (dilution + bins)
        upper = Q(int(err * 10**9) + 1, 10**9)
        assert err < upper < Q(1, 10000)
        results[name] = dict(
            work=str(w),
            squared=str(sq),
            error=str(upper),
            examples=[b.evaluate(s, x, shifts) for s in (6, 8, 10)],
        )
    return dict(
        manifest_sha256=b.r.PIN,
        outside_sha256=sha256(ref).hexdigest(),
        contact=target,
        control=control(),
        shifts=list(map(str, shifts)),
        variance_interval=[3, 11],
        directions=results,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep all replay assertions enabled")
    print(json.dumps(run(), indent=2))
