"""Booked controls. No control is used to evolve or detect the undriven source."""

from itertools import product

import numpy as np

from ....electric import CHARGE_THIRDS as Q, swap_term
from ...row_02.charged_recoil_grating import closed_rims as rings
from ...row_14.released_ranks import release

gate = release.gate
EDGES = gate.EDGES + tuple((10 + i, 11 + i) for i in range(7))
ENDS = tuple(range(12, 18))


def neighbours(archive):
    # Three raw physical neighbours each, including any unenrolled edges.
    rows = [
        [1557806858, 1557806863, 1557806853],
        [1557806861, 1557806855, 1557806898],
        [1557806853, 1557806899, 1557806910],
        [1557806898, 1557806911, 1557806905],
        [1557806910, 1557806907, 1557806858],
        [1557806905, 1557806859, 1557806861],
    ]
    owners = rings.TARGET + rings.REFERENCE
    if archive:
        k = np.memmap(archive / "material/keys.u64", dtype="<u8", mode="r")
        n = np.memmap(
            archive / "material/neighbors.u32", dtype="<u4", mode="r"
        ).reshape(-1, 3)
        for i, row in zip(ENDS, rows, strict=True):
            a = int(k.searchsorted(owners[i]))
            assert k[a] == owners[i] and k[n[a]].tolist() == row
    assert not (set(sum(rows, [])) & set(owners[:11]))
    return dict(receivers=[owners[j] for j in ENDS], neighbours=rows)


def exchange(p, patterns, det):
    # On fresh controls read gap and weak addresses, then transpose the first
    # colour of the first and second triple, leaving every charge unchanged.
    offered = 0
    for h, i in product(range(10), range(3)):
        for w in patterns[i]:
            x = release.insert(w, h, p)
            loc = [j for j, a in enumerate(x) if a in (1, 2, 3)]
            a, c = loc[0], loc[2]
            plan = gate.transpose(list(range(a, c)))
            y = x[:a] + (x[c],) + x[a + 1 : c] + (x[a],) + x[c + 1 :]
            f = gate.fields(x, 0)
            assert gate.run(x, f, plan) == (y, f)
            offered += 1
    scores = [(det.get((w[2], w[1], w[0], *w[3:]), 0), v) for w, v in det.items()]
    assert sum(a * v for a, v in scores) == 0
    accepted = sum(a * a for a, _ in scores)
    assert accepted == 24
    return dict(sharp_settings=offered, acceptances_per_48=[accepted] * 2, overlap=0)


def sites(h):
    return [i for i in range(10) if i != h][:3]


def ends(h, marked):
    d = h if not marked and h <= 3 else 0
    return [j + d for j in (14, 13, 12)]


def occupancy(h, marked):
    left = sorted(set(range(10)) - {h} - set(sites(h)))
    return tuple(ends(h, marked) + left)


def plan(h, marked):
    steps = []
    for a, b in zip(sites(h), ends(h, marked), strict=True):
        steps += gate.transpose(list(range(a - 1, -1, -1)) + list(range(10, b + 1)))
    return steps


def move(w, h, p, b, marked):
    word = list(release.insert(w, h, p)) + [0] * 7
    flux = gate.fields(word, b) + [0] * 7

    def norm():
        return sum(t * t for t in flux)

    energy = [norm()]
    for e in plan(h, marked):
        j, k = EDGES[e]
        u = swap_term(word[j], word[k], flux[e])
        assert u.amplitude == 1
        word[j], word[k], flux[e] = u.left, u.right, u.flux
        energy.append(norm())
    assert [word[i] for i in ends(h, marked)] == list(w[:3]) and word[10] == 4 + p
    assert [x for x in word[:10] if x] == list(w[3:]) and word[11] == 0
    q = [0] * len(word)
    for f, (j, k) in zip(flux, EDGES):
        q[j] += f
        q[k] -= f
    assert q == [Q[x] for x in word]
    return energy, flux


def overlap(p, patterns):
    # Bound all of the previous slide and rank comparisons on the moved words.
    col = {tuple(Q[x] for x in w): w for row in patterns.values() for w in row}
    assert len(col) == 81
    fields = {
        (q, h): move(w, h, p, 0, False)[1] for q, w in col.items() for h in range(10)
    }

    def cost(a, b):
        return sum((x - y) ** 2 for x, y in zip(fields[a], fields[b], strict=True))

    slide = max(cost((q, 0), (q, 9)) for q in col)
    ranks = max(
        cost((q, h), (r, h))
        for q in col
        if (r := tuple(q[i] for i in release.PERM)) in col
        for h in range(10)
    )
    return dict(slide=slide, ranks=ranks)


def shipment(p, patterns, source, marked):
    if not marked:
        assert len({frozenset(occupancy(h, False)) for h in range(10)}) == 10
    # Count the peak of the whole ensemble after each exchange, idle padding.
    size = max(len(plan(h, marked)) for h in range(10)) + 1
    u = {}
    for a in source["launches"]:
        duty = a["preparation_duty_x2"]
        H, (x, *_), _ = release.folded(p, duty)
        u[duty] = release.line(H, x, 1)[0]
    result = []
    for b in [0, -1, -2] if p else [0]:
        sums = []
        for h, i in product(range(10), range(3)):
            rows = []
            for w in patterns[i]:
                ys, _ = move(w, h, p, b, marked)
                assert max(ys) < 900
                rows.append(
                    ys + [ys[-1]] * (size - len(ys)) + [18 * int(max(ys) > ys[0])]
                )
            sums.append(list(map(sum, zip(*rows))))
        for a in source["launches"]:
            duty = a["preparation_duty_x2"]
            *price, over = [
                sum(v * v * cost for v, cost in zip(u[duty], col, strict=True))
                / (18 * 27)
                for col in zip(*sums)
            ]
            record = next(z for z in a["prices"] if z["return_thirds"] == b)
            lo, hi = record["whole_x1e8"]
            assert lo <= 10**8 * price[0] <= hi
            after = max(price[1:]) - price[0]
            assert (after < -release.PAD) == (b == -2)
            result.append(
                dict(
                    source="NP"[p],
                    marked=marked,
                    duty_x2=duty,
                    return_thirds=b,
                    initial_x1e8=release.reading(price[0]),
                    change_x1e8=release.reading(price[-1] - price[0]),
                    max_after_start_minus_launch_x1e8=release.reading(after),
                    some_branch_over_x1e8=release.reading(over),
                    first_peak=price.index(max(price)),
                    max_exchanges=size - 1,
                )
            )
    return result
