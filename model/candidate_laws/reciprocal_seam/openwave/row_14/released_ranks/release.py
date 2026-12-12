"""Terminal openings of the unmonitored ring and a one-record price reference."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from ....electric import CHARGE_THIRDS as Q, repair_terms
from ..integer_balance import check as gate
from ..invariant_recoil.recoil import line
from ..rank_motion import apparatus as app
from ..rank_motion.certify import scaled
from ..rank_motion.travel import folded
from ..triple_balance.measure import contract

HERE = Path(__file__).resolve().parent
PERM = (1, 2, 4, 6, 5, 0, 7, 8, 3)
PAD = F(1, 10**9)


def quiet():
    for a, b in product(range(6), repeat=2):
        (term,) = repair_terms(a, b, 7)
        assert (term.left, term.right, term.flux, term.collar, term.amplitude) == (
            a,
            b,
            7,
            None,
            1,
        )
    assert Q[:6] == (0, 1, 1, 1, 0, -3)


def column(p):
    words, _, f, active, *_ = contract(p)
    col = {}
    for k in active:
        w = tuple(map(int, words[k]))
        assert w[-1] == 4 + p
        i = w[:9].index(4 + p) // 3
        assert abs(f[k, i]) == 1 and sum(map(abs, f[k])) == 1
        col[w[:-1]] = i
    assert len(col) == 3888
    return col


def canonical(w):
    return tuple(dict.fromkeys(x for x in w if x in (1, 2, 3))) == (1, 2, 3)


def blocked(a, b, left, right):
    """No product supported on the inventory contains both words."""
    if any(x == y for x, y in zip(a, b)):
        return False
    for k in range(1, 1 << (len(a) - 1)):
        x, y = zip(
            *((t, z) if (k >> i) & 1 else (z, t) for i, (z, t) in enumerate(zip(a, b)))
        )
        if x in left and y in right:
            return False
    return True


def routes():
    perm = list(range(9))
    path = []
    for i, target in enumerate(PERM):
        j = perm.index(target)
        while j > i:
            perm[j], perm[j - 1] = perm[j - 1], perm[j]
            path.append(j - 1)
            j -= 1
    assert tuple(perm) == PERM and len(path) == 11
    for h in range(10):
        sites = [j for j in range(10) if j != h]
        yield [
            s for k in path for s in gate.transpose(list(range(sites[k], sites[k + 1])))
        ]


def norm(z):
    return sum(x * x for x in z)


def insert(w, h, p):
    return w[:h] + (0,) + w[h:] + (4 + p,)


def certify(p):
    col = column(p)
    left = {(0,) + x for x in col}
    right = {x + (0,) for x in col}
    masks = [0] * 3
    active = [0] * 3
    d2 = []
    orders = list(routes())
    for w, i in sorted(col.items()):
        if not canonical(w):
            continue
        a = (0,) + w
        b = w + (0,)
        x, y = insert(w, 0, p), insert(w, 9, p)
        for base in [0, -1, -2] if p else [0]:
            fx, fy = gate.fields(x, base), gate.fields(y, base)
            assert gate.run(x, fx, range(9)) == (y, fy)
            assert norm([v - u for u, v in zip(fx, fy)]) == 24 - 9 * p
            assert norm(fy) - norm(fx) == (base + 3 * p) ** 2 - base**2
        if blocked(a, b, left, right):
            masks[i] += 6
        other = tuple(w[j] for j in PERM)
        if other not in col or not blocked(w, other, col, col):
            continue
        assert i == col[other]
        active[i] += 6
        for h, route in enumerate(orders):
            x, y = insert(w, h, p), insert(other, h, p)
            fx, fy = gate.fields(x, 0), gate.fields(y, 0)
            assert gate.run(x, fx, route) == (y, fy)
            d2.append(norm([v - u for u, v in zip(fx, fy)]))
    assert masks == [888, 1008, 888] and active == [48] * 3
    return masks, max(d2)


def attenuation(d2, n):
    # exp(-x) >= (1-x/1000)^1000. Use fixed-point downward steps.
    x = F(5346, 10**6) * (0, 1, 3)[n] * d2
    assert x < 2
    t = 10**12
    for _ in range(1000):
        t = t * (1 - x / 1000) // 1
    return F(t, 10**12)


def compare(u, p, masks, d2):
    z = sum(F(c, 1296) * u[i] * u[27 + i] for i, c in enumerate(masks))
    slides = [(z - PAD) * attenuation(24 - 9 * p, n) for n in range(3)]
    ranks = [attenuation(d2, n) / 27 for n in range(3)]
    assert slides[-1] > F(1, 4) and ranks[-1] > F(1, 100)
    return dict(
        slide_floor_x1e8=[int(s * 10**8) for s in slides],
        ranks_floor_x1e8=[int(s * 10**8) for s in ranks],
    )


def template(mask, h, i, p):
    colours = iter((1, 2, 1, 3, 2, 3))
    w = tuple(
        (4 + p if j // 3 == i else 5 - p) if j % 3 == mask[j // 3] else next(colours)
        for j in range(9)
    )
    return insert(w, h, p)


def link(ref, m, h, i, p, b):
    """Terminal permutation from a common N word. Closing changes by 3p+b."""
    x = list(range(h))
    # The hole moved to h. Restore the chosen minority by weak-site swaps.
    sites = [j for j in range(10) if j != h]
    weak = [sites[3 * k + m[k]] for k in range(3)]
    if i != 1:
        x += gate.transpose(list(range(*sorted([weak[1], weak[i]]))))
    if p:
        # Reverse all four weak labels, pairing the minority with one
        # majority and the other majority with the external upper.
        a, c = [w for k, w in enumerate(weak) if k != i]
        x += gate.transpose(list(range(*sorted([weak[i], a]))))
        x += gate.transpose(list(range(c - 1, -1, -1)) + [gate.LEG])
    target = template(m, h, i, p)
    assert b + 3 * p >= 0
    x += gate.turn(target) * (b + 3 * p)
    f, g = gate.fields(ref, 0), gate.fields(target, b)
    assert gate.run(ref, f, x) == (target, g)
    assert gate.run(target, g, reversed(x)) == (ref, f)
    return norm(g) - norm(f), norm([v - u for u, v in zip(f, g)]), len(x)


def prices(p, b):
    """Sum integer squared readings and reconstruct via relative phases."""
    diff = []
    mean = []
    shells = []
    for h, i in product(range(10), range(3)):
        total = 0
        radial = [0] * 6
        for mask in product(range(3), repeat=3):
            ref = template(mask, 0, 1, 0)
            word = template(mask, h, i, p)
            a, d2, length = link(ref, mask, h, i, p, b)
            diff.append((a, d2, length))
            total += a + norm(gate.fields(ref, 0))
            centre = 4 + (h <= 4)
            for j, v in enumerate(word[:10]):
                radial[abs(j - centre)] += Q[v]
        mean.append(F(total, 18 * 27))
        shells.append([F(s, 3 * 27) for s in radial])
    assert max(abs(a) for a, *_ in diff) < 162
    receipt = dict(
        return_thirds=b,
        phase_x108=[min(a for a, *_ in diff), max(a for a, *_ in diff)],
        delta_square_max=max(y for _, y, _ in diff),
        swaps_max=max(z for *_, z in diff),
        slide_phase_x108=(b + 3 * p) ** 2 - b**2,
    )
    return mean, shells, receipt


def reading(z):
    return scaled([z - PAD, z + PAD], 8)


def run(archive=None):
    quiet()
    survey = app.check(archive)
    output = {
        k: survey[k]
        for k in [
            "release",
            "manifest_sha256",
            "enrollment_sha256",
            "rim",
            "hand",
            "leg",
        ]
    }
    output["design_sha256"] = sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    output["rank_routes"] = list(routes())
    output["readings"] = []
    base = {}
    for p in range(2):
        masks, d2 = certify(p)
        print("counts", p, masks, d2)
        bank = [prices(p, b) for b in ([0, -1, -2] if p else [0])]
        data = dict(
            group="NP"[p],
            slide_counts=masks,
            rank_counts=[48] * 3,
            rank_delta_square_max=d2,
            references=[d for _, _, d in bank],
            launches=[],
        )
        for duty in (2, 1):
            H, (trial, *_), _ = folded(p, duty)
            u, _ = line(H, trial, 1)
            assert min(u) > F(1, 10**9)
            item = dict(preparation_duty_x2=duty, **compare(u, p, masks, d2))

            def value(col):
                return sum(x * x * z for x, z in zip(u, col))

            shells = list(map(value, zip(*bank[0][1])))
            assert abs(sum(shells) - p) < PAD
            if not p:
                assert min(shells[:2]) > PAD and max(shells[2:]) < -PAD
            item["shells_x1e8"] = list(map(reading, shells))
            item["prices"] = []
            for mean, _, record in bank:
                b = record["return_thirds"]
                w = value(mean)
                if not p:
                    base[duty] = w
                delta = w - base[duty]
                item["prices"].append(
                    dict(
                        return_thirds=b,
                        whole_x1e8=reading(w),
                        whole_difference_x1e8=reading(delta),
                        ring_difference_x1e8=reading(delta - F(p, 2)),
                        open_path_difference_x1e8=reading(
                            delta - F(p, 2) - F((b + 3 * p) ** 2, 18)
                        ),
                    )
                )
            print(p, duty, item)
            data["launches"].append(item)
        output["readings"].append(data)
    return output


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    a = argparse.ArgumentParser()
    a.add_argument("--write", action="store_true")
    a.add_argument("--archive", type=Path)
    args = a.parse_args()
    out = run(args.archive)
    receipt = HERE / "receipt.json"
    data = json.dumps(out, indent=2) + "\n"
    if args.write:
        receipt.write_text(data)
    assert receipt.read_text() == data
