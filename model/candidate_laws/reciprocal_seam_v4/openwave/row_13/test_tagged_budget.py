"""Check open flanks against full evolution, conserved removal and the pricing controls."""

from collections import Counter, defaultdict
from itertools import combinations, product
import json

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from . import tagged_budget as b


def test_tables_and_launch_price():
    data = json.loads(b.OUT.read_bytes())
    new = b.receipt()
    for k in ("N", "P"):
        np.testing.assert_allclose(data[k], new[k], rtol=0, atol=2)
        assert max(map(max, data[k])) / b.SCALE < 0.50052
    for key in ("mean", "above_four", "maximum"):
        np.testing.assert_allclose(
            data["origin_N"][key], new["origin_N"][key], rtol=0, atol=5
        )
    assert (
        new["origin_N"]["largest_block"] == 10 and new["origin_N"]["components"] == 3177
    )
    assert data["windows"] == new["windows"] and data["manifest"] == new["manifest"]
    a, c, x, y = np.array(data["origin_N"]["above_four"]) / b.SCALE
    z = (a + c) / 2
    assert z + np.linalg.norm([a - z, x - z, y - z]) < 0.00602
    # Uniform over the input support, using only inventory, not the two lines.
    maximum = 0
    for pos in combinations(range(10), 6):
        for lowers in combinations(sorted(set(range(10)) - set(pos)), 2):
            w = np.zeros(10, int)
            w[list(pos)] = 1
            w[list(lowers)] = -3
            field = np.cumsum(w)
            price = field @ field / 108
            for k in (2, 6):
                d = ((field[k] + w[k + 1] - w[k]) ** 2 - field[k] ** 2) / 216
                price += b.G + d + np.hypot(b.G, d)
            maximum = max(maximum, price)
    assert maximum < 4.735 < (12 + 5 * (102 - 2)) / 108
    assert abs(maximum - data["origin_N"]["maximum"] / b.SCALE) < 1e-11


def test_open_edges_against_full_evolution():
    _, slot = b.n.chart()
    cases = set()
    for side, minority in product("NP", range(3)):
        e = 0 if side == "N" else -3
        for j, start in enumerate(b.SHIFTS):
            low = (j == minority) == (side == "P")
            cases.add((low, e, start))
            e += -1 if low else 2
    for low, incoming, start in cases:
        left = int(start > 0)
        right = int(start < 452)
        lo = start - left
        size = 4 + left + right
        rows = np.pad(b.layout(low), ((0, 0), (left, right)))
        rows = np.choose(rows, [0, 1, 4, 5])
        word = rows[0]
        charge = np.choose(word, [0, 1, 1, 1, 0, -3])
        s = Sector(
            [(i, i + 1) for i in range(size - 1)],
            dict(enumerate(word)),
            (incoming + np.cumsum(charge))[:-1],
        )
        ids = [s.words.index(tuple(w)) for w in rows]
        ignored = left * incoming**2 + right * (incoming + charge.sum()) ** 2
        restricted = b.factors(low, incoming, start, slot)
        full = []
        for turn in range(1, 8):
            links = np.flatnonzero(slot[lo : lo + size - 1] == turn)
            full.append(expm(-1j * s._generator(links)))
        for offset in range(7):
            f = np.linalg.multi_dot((full[offset:] + full[:offset])[::-1])
            r = np.linalg.multi_dot((restricted[offset:] + restricted[:offset])[::-1])
            np.testing.assert_allclose(
                f[np.ix_(ids, ids)], r * np.exp(-7j * ignored / 108), atol=2e-13, rtol=0
            )


def test_all_locations_and_upper_orders():
    # Deleting the required gaps leaves ten slots, one potentially vacant.
    patterns = defaultdict(list)
    for slim in combinations(range(10), 9):
        places = [v + 223 * (k // 3) for k, v in enumerate(slim)]
        assert all(0 <= v - b.SHIFTS[k // 3] < 4 for k, v in enumerate(places))
        for low in range(3):
            for weak in product(range(3), repeat=3):
                x = [1] * 9
                for i, k in enumerate(weak):
                    x[3 * i + k] = -3 if i == low else 0
                key = tuple((v, a) for v, a in zip(places, x, strict=True) if a)
                patterns[key].append(
                    tuple(v for v, a in zip(places, x, strict=True) if not a)
                )
    assert Counter(map(len, patterns.values())) == {1: 216, 2: 216, 3: 54}
    for configurations in patterns.values():
        # Projection of B*B on all placements of the two uppers at this layout.
        u = np.array(
            [[len(set(a) & set(c)) for a in configurations] for c in configurations]
        )
        if len(u) == 3:
            assert sorted(u.sum(axis=0)) == [3, 3, 4]
        assert np.linalg.eigvalsh(u)[-1] <= 2 + np.sqrt(2) + 1e-12


def test_separated_prices_and_neutral_removal():
    _, slot = b.n.chart()
    assert np.flatnonzero(slot == 7).tolist() == [45]
    for side in "NP":
        # Enumerate every upper location. C=1, L=-3, U=zero but occupied.
        if side == "N":
            words = [
                "CLC" + "." * 223 + "C" + pair + "C" + "." * 223 + "CLC"
                for pair in ("U.", ".U")
            ]
        else:
            words = [
                "CC" + "." * u + "U" + "." * (224 - u) + "CUC" + "." * 222 + "CLC."
                for u in range(3)
            ]
        removed = Counter()
        for w in words:
            assert len(w) == 456 and w[45:47] == ".."
            k = np.flatnonzero([a != "." for a in w])
            assert min(k[3] - k[2], k[6] - k[5]) >= 223 - (side == "P")
            triples = np.array(list(w.replace(".", ""))).reshape(3, 3)
            assert np.all((triples == "C").sum(axis=1) == 2)
            field = np.cumsum([{"C": 1, "L": -3, ".": 0, "U": 0}[x] for x in w]) - 3 * (
                side == "P"
            )
            assert field[-1] == 0 and field @ field == 458
            for i, x in enumerate(w):
                if x == "U":
                    removed[w[:i] + "." + w[i + 1 :]] += 1
        assert sum(z * z for z in removed.values()) / len(words) == (
            2 if side == "N" else 4
        )
        if side == "P":
            assert len({w.replace("U", ".") for w in words}) == 1
            assert sum(removed.values()) ** 2 / len(words) == 12
