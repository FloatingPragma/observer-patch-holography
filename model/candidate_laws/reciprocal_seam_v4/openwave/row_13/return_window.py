"""Two bank readings distinguish touching from every open layout at 5581."""

from collections import Counter
from functools import cache
from itertools import product
import json
from pathlib import Path

from flint import acb, arb, ctx

from . import translated_three as launch

OUT = Path(__file__).with_suffix(".json")
LOW, HIGH = 4, 449
E = 5581
CONTROL = (70, 71, 142)
TOUCH = (launch.START, (229, 230, 228))
DELTAS = (3, 5, 9, 11, 15, 21, 24, 27, 32)


def level():
    """Electric-price words. The two positive places are in increasing order."""
    words = set()
    for x in range(LOW, HIGH):
        for z in range(x + 2, HIGH + 1):
            for rank, (a, b, c) in enumerate(((-27, 11, 9), (5, -21, 9), (5, 3, -15))):
                j, r = divmod(E - 5601 - a * (x - 221) - c * (z - 221), b)
                y = j + 221
                if not r and x < y < z:
                    words.add(((y, z, x), (x, z, y), (x, y, z))[rank])
    return words


def routes(x, times):
    """A single place's destinations, with attempted and crossed edge masks."""
    path = {x: (0, 0)}
    for t in range(7):
        new = {}
        for y, (attempt, cross) in path.items():
            edge = next(
                (j for j in (y - 1, y) if LOW <= j < HIGH and times[j] == t), None
            )
            if edge is not None:
                bit = 1 << edge
                attempt |= bit
                other = 2 * edge + 1 - y
                assert other not in new
                new[other] = (attempt, cross | bit)
            assert y not in new
            new[y] = (attempt, cross)
        path = new
    return path


def paths(words, times):
    """At a common turn the two ranks either both cross or neither does."""
    reach = {x: routes(x, times) for x in range(LOW, HIGH + 1)}
    for start in words:
        for (i, (a, f)), (j, (b, g)), (k, (c, h)) in product(
            *(reach[x].items() for x in start)
        ):
            if i >= j or (i, j, k) not in words:
                continue
            if a & b & (f ^ g) or a & c & (f ^ h) or b & c & (g ^ h):
                continue
            # A positive-positive turn acts unitarily on the colour pair.
            assert not a & b & (f | g)
            yield start, (i, j, k), ((a ^ b) | c).bit_count()


def norm_squared(edges):
    """A positive test vector for the entrywise majorant's Gram matrix."""
    n = max(k for _, _, k in edges)
    d = 125**n
    m = [(i, j, 89**k * 125 ** (n - k)) for i, j, k in edges]
    v = {i: 1 for i, _, _ in m}
    for _ in range(3):
        temp = Counter()
        for i, j, w in m:
            temp[j] += w * v[i]
        out = Counter()
        for i, j, w in m:
            out[i] += w * temp[j]
        old, v = v, out
    assert all(old[i] > 0 for i in v)
    return max(-(-(10**9) * v[i] // (old[i] * d * d)) for i in v)


def certificate(times):
    words = level()
    assert {w for w in words if max(w) - min(w) == 2} == set(TOUCH)
    edges = list(paths(words, times))
    assert sorted(e for e in edges if e[0] in TOUCH or e[1] in TOUCH) == [
        (w, w, 3) for w in TOUCH
    ]
    assert [e for e in edges if e[0] == CONTROL] == [(CONTROL, CONTROL, 4)]
    opened = [e for e in edges if e[0] not in TOUCH]
    upper = norm_squared(opened)
    assert upper < 93_000_000
    return dict(
        open_layouts=len(words) - 2,
        open_paths=len(opened),
        norm_squared_upper_billionths=upper,
    )


def elements():
    g = arb.pi() / 4
    for d in DELTAS:
        w = (g * g + (arb(d) / 216) ** 2).sqrt()
        p = (g * w.sin() / w) ** 2
        cap = (arb(89) / 125) ** 2
        assert p < cap and 1 - p < cap
        for sign in (-1, 1):
            x = arb(d) / 2 + 108 * g + sign * ((108 * g) ** 2 + arb(d) ** 2 / 4).sqrt()
            assert abs(x - (x + arb(1) / 2).floor()) > arb(".14")
    assert abs(216 * g - 170) > arb(".14") and 169.5 < 216 * g < 170


def visit(state, times):
    """Seven unmonitored writes on a small causal cone from explicit words."""

    @cache
    def gate(d):
        assert abs(d) in (0, *DELTAS)
        g = arb.pi() / 4
        h = arb(d) / 216
        w = (g * g + h * h).sqrt()
        phase = acb(0, -g - h).exp()
        s = w.sin() / w
        return phase * acb(w.cos(), h * s), phase * acb(0, g * s)

    @cache
    def idle(e):
        return acb(0, -arb(e) / 108).exp()

    for t in range(7):
        edges = {
            k
            for v in state
            for x in v
            for k in (x - 1, x)
            if LOW <= k < HIGH and times[k] == t
        }
        state = {v: a * idle(launch.price(v)) for v, a in state.items()}
        for k in sorted(edges):
            new = {}
            for v, a in state.items():
                if k not in v and k + 1 not in v:
                    new[v] = a
                    continue
                u = tuple(2 * k + 1 - x if k <= x <= k + 1 else x for x in v)
                stay, hop = gate(launch.price(u) - launch.price(v))
                new[v] = new.get(v, 0) + stay * a
                new[u] = new.get(u, 0) + hop * a
            state = new
    return state


def hits(z):
    assert all(min(w) > 46 for w in z)
    return {w: a for w, a in z.items() if launch.price(w) == E}


def mass(z):
    return sum(abs(a) ** 2 for a in z.values())


def readings(times):
    def one(w):
        return visit({w: acb(1)}, times)

    alpha, beta, control = (mass(hits(one(w))) for w in (*TOUCH, CONTROL))
    assert arb(".125769") < alpha < beta < arb(".126712")
    free = visit(one(launch.START), times)
    assert abs(mass(free) - 1) < arb("1e-40")
    yes = hits(free)
    p = mass(yes)
    joint = mass(hits(visit(yes, times)))
    touch = mass({w: a for w, a in yes.items() if max(w) - min(w) == 2})
    answer = dict(
        CCL=alpha,
        LCC=beta,
        separated=control,
        hit14=p,
        both14_21=joint,
        touching_hit14=touch,
        unread14_hit21=mass(hits(visit(free, times))),
    )
    return {name: launch.rounded(x) for name, x in answer.items()}


def receipt():
    holders, times, manifest = launch.work_order.chart()
    assert [k for k in range(LOW, HIGH) if times[k] == 6] == [45]
    with ctx.workdps(60):
        elements()
        return dict(
            manifest=manifest,
            control_holders=[holders[i] for i in CONTROL],
            level=E,
            certificate=certificate(times),
            scale=launch.SCALE,
            probabilities=readings(times),
        )


if __name__ == "__main__":
    print(json.dumps(receipt(), indent=2))
