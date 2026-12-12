"""Two nested electric codes with a restored sender and a blind two-mode balance."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from flint import arb, ctx
from sympy import Matrix, ones, zeros

from .. import read as source

HERE = Path(__file__).resolve().parent
N = 197
ANCHORS = {996: 1, 968: 4, 664: 5, 998: 1}
# Exact sparse solution of the 15 electric-square constraints in the note.
SWITCHES = (
    ((644, 665, 666, 691), F(237, 1360)),
    ((644, 688, 689, 999), F(-267, 1360)),
    ((644, 688, 999, 1016), F(9, 40)),
    ((644, 691, 667, 999), F(-9, 1360)),
    ((665, 666, 688, 1016), F(-9, 1360)),
    ((665, 667, 689, 1016), F(-267, 1360)),
    ((665, 667, 999, 1016), F(-9, 40)),
    ((666, 667, 688, 691), F(9, 40)),
    ((666, 999, 688, 1016), F(27, 1360)),
    ((667, 688, 999, 1016), F(231, 544)),
    ((667, 999, 691, 1016), F(27, 1360)),
)


def path(vertices):
    edges = list(zip(vertices, vertices[1:]))
    return edges + edges[-2::-1]


def turn(tail):
    return (path([996, 1016, 968]) + path([968, 644, 688, 664, *tail, 996]))[::-1]


ONE = turn([])
TWO = turn([667, 665, 998, 999])
HOLD = path([996, 1016, 968, 644, 688, 664]) + path([968, 644, 688, 664])


def apply(start, links, word):
    stocks = start.copy()
    tags = {i: i for i in stocks}
    impulse = zeros(15, 1)
    for a, b in word:
        term = source.lead.m.t.swap_term(stocks[a], stocks[b])
        stocks[a], stocks[b] = term.left, term.right
        tags[a], tags[b] = tags[b], tags[a]
        impulse[links.index(tuple(sorted((a, b))))] += term.flux * (1 if a < b else -1)
    return stocks, tags, impulse


def send(stocks, links, C):
    assert ANCHORS.items() <= stocks.items()
    for word, v in ((ONE, C[:, 0]), (TWO, C[:, 0] + C[:, 1])):
        for orientation in (1, -1):
            done, tags, jump = apply(stocks, links, word[::orientation])
            assert done == stocks and all(i == tags[i] for i in tags)
            assert jump == orientation * v
    # Wait exactly one free count before the inverse. Subtract the
    # otherwise identical trial which just waits one count.
    after, tags, jump = apply(stocks, links, HOLD)
    done, reverse, undo = apply(after, links, HOLD[::-1])
    assert done == stocks and all(i == tags[reverse[i]] for i in tags)
    assert jump + undo == zeros(15, 1) and C.T * jump == Matrix([-17, 0, 3])
    assert all((C[:, 0] + C[:, 1])[links.index(tuple(sorted(e)))] for e in HOLD)
    x, y, _ = -C.T * C * C.T * jump / 9
    assert 3 * x == 35 and 9 * (x - y) == 119


def tickets(start, links):
    for (i, j, k, last), w in SWITCHES:
        assert all(
            tuple(sorted((u, v))) not in links for u in (i, j) for v in (k, last)
        )
        rest = sorted(set(start) - set(ANCHORS) - {i, j, k, last})
        for r, s in product((0, 1), repeat=2):
            stocks = dict(zip(rest, [1, 1, 4, 0, 0], strict=True))
            stocks.update(ANCHORS)
            stocks.update({i: 1, j: 1, k: 1, last: 1})
            stocks[(i, j)[r]] = 5
            stocks[(k, last)[s]] = 0
            assert sorted(stocks.values()) == sorted(start.values())
            yield w * (-1) ** (r + s) / 4, stocks


def balance(start, links, D, C, waves):
    lift = D.T * (D * D.T + ones(13)).inv()
    cost = Counter()
    local = Counter()
    diff = zeros(15)
    send(start, links, C)
    for w, stocks in tickets(start, links):
        send(stocks, links, C)
        q = Matrix([source.lead.m.t.Q[stocks[i]] for i in sorted(stocks)])
        g = lift * q
        assert D * g == q and C.T * g == zeros(3, 1)
        cost[w > 0] += abs(w)
        for i, j in links:
            local[i, j, stocks[i], stocks[j]] += w
        diff += w * g * g.T
    assert not any(local.values())
    assert cost[True] == cost[False] == F(4677, 5440)
    assert all(cost[True] + p / 4 < 1 for p in source.LIVE.values())
    assert list(diff.diagonal()) == [
        F(9, 140) if 664 in e else F(-9, 560) for e in links
    ]
    full = Matrix.diag(diff, zeros(3)) + (waves[4][0] - waves[7][0]) / 4
    assert not any(full.diagonal()) and full[15, 16] != 0
    assert -(C.T * full[:15, 15:]).trace() / 108 == F(1, 480)
    return cost[True], full[15, 16]


def real(q):
    return arb(int(q.numerator)) / int(q.denominator)


def shifts(C, wave):
    # One common free count on the noise before the detector.
    for weight, z in wave[2]:
        e = z[:15, :]
        b = z[15:, :] - C.T * e / 3
        x, y, _ = C.T * (e + C * b / 3)
        yield real(weight) / 4, real(x), real(x - y)


def phase_bound(k, a, b):
    # For each orientation the signed voltage is an amplitude times u,
    # with |u| <= 1 and E u^2 = 1/2. Taylor through degree five.
    vectors = source.seed(k)[0]
    f = arb(6 * k) / arb(36 - k).sqrt()
    total = arb(0)
    for v in vectors:
        x = f * (int(v[0]) * a + int(v[0] - v[1]) * b)
        t = x * x
        total += -t / 4 + t * t * arb(0.375, 0.125) / 24 + arb(0, abs(t * t * t) / 1440)
    return 1 + real(source.LIVE[k]) * total / (4 * len(vectors))


def across_phases(C, waves):
    p = receiver(C, waves, uniform=True)

    def scaled_slope(a, b):
        return sum((y - x) * (len(b) * y).log() for x, y in zip(a, b, strict=True))

    r = scaled_slope(inner(p[4]), inner(p[7]))
    s = scaled_slope(p[4], p[7])
    for x in [r, s]:
        assert arb("-0.00150") < x < arb("-0.00090")
    return ["-0.00150", "-0.00090"]


def receiver(C, waves, uniform=False):
    f4, f7 = ((arb(36 * k) / (36 - k)).sqrt() for k in (4, 7))
    v = 3 * (4 * f4 + 14 * f7)
    w = 63 * f7
    assert v > 40 and (v - 40) * (2 * w - 40) > w * w
    shifts_by_mode = {k: list(shifts(C, waves[k])) for k in waves}
    # Even j != 0 vanish on the bit. Group by j parity before the transform.
    table = {k: [] for k in (0, 4, 7)}
    for i in range(21):
        a = arb.pi() * (6 * i) / N
        cell = {k: [arb(0), arb(0)] for k in table}
        for j in [0, *range(-13, 14, 2)]:
            b = arb.pi() * (9 * j) / 119
            base = (
                (arb(i) / N).sinc_pi()
                * (arb(j) / 2).sinc_pi()
                * (-(v * a * a + 2 * w * a * b + 2 * w * b * b) / 2).exp()
                * (1 if i == 0 else 2)
                / (2 * N)
            )
            cell[0][j % 2] += base
            for k, tickets_k in shifts_by_mode.items():
                cell[k][j % 2] += base * (
                    phase_bound(k, a, b)
                    if uniform
                    else 1
                    + sum(p * ((a * x + b * d).cos() - 1) for p, x, d in tickets_k)
                )
        for k in table:
            table[k].append(cell[k])
    out = {k: [] for k in table}
    for y in range(N):
        cos = [(arb(2 * i * y) / N).cos_pi() for i in range(21)]
        for k, t in table.items():
            h, g = (
                sum(c * row[z] for c, row in zip(cos, t, strict=True)) for z in (0, 1)
            )
            out[k].extend([p + arb(0, "1e-30") for p in (h + g, h - g)])
    for ps in out.values():
        assert sum(ps).contains(1) and min(ps) > arb("0.00028")
    return out


def fmt(x):
    assert x.rad() < 1e-16
    return round(float(x), 15)


def entropy(p):
    return -sum(x * x.log() for x in p)


def inner(row):
    return [x + y for x, y in zip(row[::2], row[1::2], strict=True)]


def slope(a, b):
    return sum((y - x) * y.log() for x, y in zip(a, b, strict=True))


def weights(out, chars, prices):
    # Solve in changes of occupancy relative to the blank response.
    def project(p, i, j):
        return sum(
            x * ((-1) ** (j * (y % 2))) * (arb(2 * i * (y // 2)) / N).cos_pi()
            for y, x in enumerate(p)
        )

    def record(p):
        return [project(p, i, j) for i, j in chars]

    blank = record(out[0])

    def change(p):
        return [x - y for x, y in zip(record(p), blank, strict=True)]

    a, c = change(out[4])
    b, d = change(out[7])
    det = a * d - b * c
    assert abs(det) > arb("1e-7")
    # Signed prices for a unit of the two calibrated components.
    h, g = prices
    u, v = (h * d - g * c) / det, (g * a - h * b) / det
    return dict(
        characters=chars,
        columns=[[fmt(a), fmt(c)], [fmt(b), fmt(d)]],
        determinant=fmt(det),
        energy_reader=[fmt(u), fmt(v)],
        gain=fmt(abs(u) + abs(v)),
    ), (u, v)


def check(collider=None):
    data, start, links, faces, D, C = source.fixture(collider)
    source.turns(start, links, faces, C)
    waves = {k: source.pulse(C, k) for k in source.LIVE}
    static, cross = balance(start, links, D, C, waves)
    modes = receiver(C, waves)

    def price(k):
        theta = (1 - arb(k) / 18).acos()
        return real(waves[k][1]) / 4 * theta / theta.sin()

    prices = [price(k) for k in (4, 7)]
    net = prices[0] - prices[1]
    assert net > arb(1) / 1440
    a, b = modes[4], modes[7]
    s1, s2 = slope(inner(a), inner(b)), slope(a, b)
    unit = arb.pi() * net / 6
    assert s1 < s2 < 0 and 0 < s2 - s1 < unit / 300
    bit = [sum(b[::2]), sum(b[1::2])]
    gap = arb(2).log() - entropy(bit)
    assert gap > arb("5e-10")
    first, r1 = weights(modes, [[1, 0], [2, 0]], prices)
    both, r2 = weights(modes, [[1, 0], [4, 1]], prices)
    for result, r in [(first, r1), (both, r2)]:
        bound = net / (abs(r[0]) + abs(r[1]))
        result["strict_per_contrast_error"] = fmt(bound)
    return dict(
        release=data["release"],
        run=data["run"],
        manifest_sha256=data["manifest_sha256"],
        lead=data["lead"],
        source_sha256=sha256((HERE.parent / "readings.json").read_bytes()).hexdigest(),
        faces=faces,
        switches=[[*quad, str(w)] for quad, w in SWITCHES],
        rearranged=str(static),
        idle=[str(1 - static - p / 4) for p in source.LIVE.values()],
        cross_magnetic=str(cross),
        inner_turn=list(map(list, ONE)),
        outer_turn=list(map(list, TWO)),
        pre_wait=list(map(list, HOLD)),
        uniform_slope_interval=across_phases(C, waves),
        energy=fmt(net),
        clock_coefficient=fmt(unit),
        first=first,
        both=both,
        entropy_slopes=[fmt(s1), fmt(s2)],
        difference=fmt(s2 - s1),
        capacities_at_B=[
            fmt(arb(N).log() - entropy(inner(b))),
            fmt(arb(2 * N).log() - entropy(b)),
        ],
        closed_only_penalty=fmt(gap),
        readings={str(k): list(map(fmt, p)) for k, p in modes.items()},
    )


def run(collider=None):
    old = ctx.prec
    try:
        ctx.prec = 159
        return check(collider)
    finally:
        ctx.prec = old


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--collider", type=Path)
    args = parser.parse_args()
    result = run(args.collider)
    if args.verify:
        assert result == json.loads((HERE / "readings.json").read_bytes())
        print(
            "Verified source, two restored senders and three electric outcome tables."
        )
    else:
        print(json.dumps(result, indent=2))
