"""Active prices required for two simultaneous gaps on the seven-visit path."""

from cmath import exp
from itertools import product
import json
from math import hypot, pi
from pathlib import Path

import numpy as np

from . import peak_credit as pc

OUT = Path(__file__).with_suffix(".json")
g = pc.g
G = 27 * pi
STAR = 16.5 + 2 * G - hypot(G, 0.5) - hypot(G, 4)


def schedule():
    homes, slots = g.first.d.launch.n.chart()
    links = tuple(
        tuple(j for j in range(g.LEFT, 455) if slots[j] == n) for n in range(1, 8)
    )
    # Even the first place of the retained window stays vacant.
    assert all(all(b > a + 1 for a, b in zip(row, row[1:])) for row in links)
    assert sorted(sum(links, ())) == list(range(g.LEFT, 455))
    return homes[g.LEFT :], links


def seeds(side, price):
    for hole in range(446, 456):
        places = tuple(j for j in range(446, 456) if j != hole)
        for w in pc.arms(side, places, [1 if side == "N" else 2]):
            if g.price(w) == price:
                yield w


def gaps(w):
    loc = [j for j, x in enumerate(w) if x]
    return loc[3] - loc[2] - 1, loc[6] - loc[5] - 1


def low(w, links, side="N", closed=False):
    """The orbit floor is below STAR, or at most STAR (30 on P) if closed."""
    assert not w[0]
    r = g.price(w)
    d = [r - g.price(pc.swap(w, k)) for k in links]
    mid = 2 * r - sum(d)
    if mid <= (32 if side == "N" else 60):
        return True
    if side == "N" and mid == 33 and sorted(abs(i) for i in d if i) == [1, 8]:
        return closed
    # All further rejected orbits are above 16.41 or 30.01 respectively.
    assert 100 * (336 * mid - sum(i * i for i in d)) > 672 * (
        1641 if side == "N" else 3001
    )
    return False


def sweep(words, schedule, closed=False):
    for links in schedule:
        words = {w for w in words if low(w, links, closed=closed)}
        for k in links:
            words |= {pc.swap(w, k) for w in words}
        yield words


def barrier(schedule):
    words = set(seeds("N", 12)) | set(seeds("N", 16))
    counts = []
    all_words = set(words)
    for _ in range(4):
        layers = list(sweep(words, schedule))
        counts.append([len(t) for t in layers])
        all_words.update(*layers)
        if layers[-1] == words:
            break
        words = layers[-1]
    else:
        raise AssertionError("no closed cycle")
    return dict(
        visits=counts,
        words=len(all_words),
        leftmost=min(g.LEFT + next(i for i, c in enumerate(w) if c) for w in all_words),
        gaps=sorted(set(map(gaps, all_words))),
    )


def launch(side):
    guide, _ = pc.idle.packed.t.f.panel(side)
    lines = pc.idle.lines
    src = lines.N_PHASE if side == "N" else lines.P_PHASE
    data, x = lines.lines(side, json.loads(src.read_bytes()))
    assert np.array_equal(data[0], guide.data[0])
    even = np.linalg.multi_dot([(np.eye(5) + guide.signs[j]) / 2 for j in (0, 2, 4)])
    i = np.argmax(even.diagonal())
    ray = even[:, i] / np.sqrt(even[i, i])
    np.testing.assert_allclose(even, np.outer(ray, ray.conj()), rtol=0, atol=1e-13)
    inputs = {
        (0,) * 8 + tuple(row): ray.conj() @ y for row, y in zip(data[0], x, strict=True)
    }
    return guide.signs, ray, inputs


def visit(state, links, signs, side):
    """Low projection then one registered turn. Retain the absolute phase."""
    out = {}
    for w, y in state.items():
        if not low(w, links, side, closed=True):
            continue
        r = g.price(w)
        energy = float(r)
        terms = {w: y}
        for k in links:
            j = k - g.LEFT
            if w[j] == w[j + 1]:
                if w[j] == 1:
                    s = signs[w[:j].count(1)]
                    terms = {a: (x + s @ x) / 2 for a, x in terms.items()}
                continue
            z = (r - g.price(pc.swap(w, k))) / 2
            h = hypot(G, z)
            energy -= z + z * z / (h + G)
            terms = {
                a if not moves else pc.swap(a, k): value * x
                for (a, x), (moves, value) in product(
                    terms.items(), [(False, (1 - z / h) / 2), (True, G / (2 * h))]
                )
            }
        for a, x in terms.items():
            out[a] = out.get(a, 0) + exp(-1j * energy / 108) * x
    return out


def witness(side, price, schedule, source):
    signs, ray, inputs = source
    words = sorted(seeds(side, price))
    state = {
        w: np.outer(ray, e) for w, e in zip(words, np.eye(len(words)), strict=True)
    }
    rates = np.array([inputs[w] for w in words])
    for links in (*schedule, *schedule[:2]):
        state = visit(state, links, signs, side)
    target = (5, 4, 5) if side == "N" else (4, 4, 5)
    transfer = []
    for w, y in state.items():
        if min(gaps(w)) < 1:
            continue
        body = np.array([x for x in w if x]).reshape(3, 3)
        if (
            np.array_equal(np.sort(body, axis=1)[:, 2], target)
            and ((body == 1).sum(1) == 2).all()
        ):
            transfer.append(ray.conj() @ y)
    return dict(
        price=price,
        seeds=len(words),
        orders=len(transfer),
        frobenius=round(float(np.linalg.norm(transfer)), 12),
        hits_at_1e18=np.rint((abs(transfer @ rates) ** 2).sum(0) * 1e18)
        .astype(int)
        .tolist(),
    )


def report():
    homes, links = schedule()
    n = launch("N")
    return dict(
        manifest=json.loads(pc.OUT.read_bytes())["manifest"],
        first=g.LEFT,
        holders=homes,
        links=links,
        N_threshold=round(STAR, 12),
        strict_N=barrier(links),
        B9_N=[witness("N", i, links, n) for i in (12, 16)],
        B9_P=witness("P", 30, links, launch("P")),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
