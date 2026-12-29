"""Read the incident, bypass and pilot panels in exact arithmetic."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
clocks = runpy.run_path(str(HERE / "read_clocks.py"))
kin = runpy.run_path(str(HERE.parents[1] / "bearings.py"))
book, read_books, PARK = (clocks[k] for k in ("book", "read_books", "PARK"))
U, W, A, F, B, P, L, J, R, K = (clocks[k] for k in ("U", "W", "A", "F", "B", "P", "L", "J", "R", "K"))
RING = (U, W, A, J, B, P)
OUTSIDE = (F, 32676880, L, K, R, 32676874)


def concatenate(shot):
    words = {}
    for part in ("source", "prep", "hit", "words"):
        for site, word in shot[part].items():
            words[site] = words.get(site, "") + word
    return words


def shots_check(panel, old, orders):
    roster = panel["roster"]
    cases = product((1, 2), (J, L), (J, R))
    rows = iter(panel["shots"])
    for (held, x, y), original in zip(cases, old["science"]["forward"][:8], strict=True):
        reference = {}
        for donor in (F, P, 0):
            shot = next(rows)
            key = held, x, y, donor
            assert tuple(shot[k] for k in ("held", "left", "right", "donor")) == key
            n = 3 * (held + 1)
            grants = [F] * (n - (donor != F)) + ([P] if donor != F else []) + PARK[:13 - n]
            assert shot["grants"] == grants
            assert shot["work"] == original["work"]
            assert shot["work"][str(U)]["free"] == held - 1
            assert shot["work"][str(U)]["cost"] == 1
            full = concatenate(shot)
            local = clocks["verify"]({"words": full}, roster, {}, [F, W, P, A, B], grants)
            pre = [("in", F, 0)] * (held + 1) + [("out", F, 0)]
            incident = [("in", donor, 0)] if donor else []
            exits = [("out", h, 0) for h in (W, P)[:held - int(not donor)]]
            assert local[U] == pre + incident + exits
            assert local.get(P, []) == (
                ([("out", U, 0)] if donor == P else []) +
                ([("in", U, 0)] if held == 2 and donor else []) +
                ([("out", B, 0)] if held == 2 or not donor else []))
            assert local.get(A, []) == ([("in", W, 0), ("out", x, 0)] if exits else [])
            assert local.get(B, []) == ([("in", P, 0), ("out", y, 0)]
                                       if held == 2 or not donor else [])
            assert local.get(K, []) == ([("in", J, 0)] if held == 2 and x == y == J else [])
            remote = [local.get(h) for h in (W, A, B, J, K, L, R)]
            if donor == F:
                assert all(shot[k] == v for k, v in original.items() if k != "gaps")
                reference = remote
                if held == 2:
                    assert full == orders["runs"][f"{x}/{y}/original/0"]["words"]
            assert (remote == reference) == (held == 2 or bool(donor))
            for h in (J, K, L, R):
                price = shot["capturePrices"][str(h)]
                assert price["free"] == 0 and price["cost"] == 2 - int(h in local)
                _, payments = read_books(price["words"], roster)
                assert [u for u, _, _ in payments.elements()] == [h]
            if held == 2 or donor:
                assert shot["capturePrices"] == original["capturePrices"]
    assert next(rows, None) is None


def acyclic(roster, doors):
    previous = {u: roster[str(u)][0][i - 1] for u, i in zip(RING, doors, strict=True)}
    for h in RING:
        seen = set()
        while h in previous:
            if h in seen:
                return False
            seen.add(h)
            h = previous[h]
    return True


def pilots(panel):
    roster = panel["roster"]
    counts = [[[0] * 6 for _ in RING] for _ in range(2)]
    for doors, series in zip(product(range(3), repeat=6), panel["pilots"], strict=True):
        keep = acyclic(roster, doors)
        for i, words in enumerate(series):
            # Score by the sole receiving book outside the six launch sites.
            terminal, = [j for j, h in enumerate(OUTSIDE) if str(h) in words]
            counts[0][i][terminal] += 1
            if keep:
                counts[1][i][terminal] += 1
            local, _ = read_books(words, roster)
            assert set(local) - set(RING) == {OUTSIDE[terminal]}
            assert len(local[OUTSIDE[terminal]]) == 1
            for u, events in local.items():
                side = doors[RING.index(u)] if u in RING else None
                for direction, peer, tag in events:
                    assert tag == 0
                    if direction == "out":
                        assert roster[str(u)][0][side] == peer
                        side = (side + 1) % 3
            # The launch and successive debits form one walk to the catch.
            trace = {h: list(reversed(e)) for h, e in local.items()}
            h = RING[i]
            while h in RING:
                direction, v, tag = trace[h].pop()
                assert direction == "out" and trace[v].pop() == ("in", h, tag)
                h = v
            assert not any(trace.values()) and h == OUTSIDE[terminal]
        assert len(series) == 6
    for table in counts:
        base = table[0]
        assert table == [base[-i:] + base[:-i] for i in range(6)]
    return [t[0] for t in counts]


def minus(a, b):
    return a[0] - b[0], a[1] - b[1]


def dot(a, b):
    # Second component is the coefficient of sqrt(3).
    return a[0] * b[0] + 3 * a[1] * b[1]


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def fit(v, a, b):
    """Signed weights from the vector equation. No mass enters."""
    m, n = cross(v, b) / cross(a, b), cross(a, v) / cross(a, b)
    assert all(m * x + n * y == z for x, y, z in zip(a, b, v, strict=True))
    t = m * dot(v, a) / dot(v, v)
    return (m, n), (t, m**2 * dot(a, a) / dot(v, v) - t**2)


def chart(row):
    total = sum(row)
    cos2 = (2, 1, -1, -2, -1, 1)
    sin2 = (0, 1, 1, 0, -1, -1)
    eigen = [sum(x * y * cos2[freq * (i - j) % 6]
                 for i, x in enumerate(row) for j, y in enumerate(row)) // 2
             for freq in range(4)]
    assert eigen[0] == total**2 > eigen[1] > eigen[2] > eigen[3] > 0
    points = {h: (Q(x, 2), Q(y, 2)) for h, x, y in zip(OUTSIDE, cos2, sin2, strict=True)}
    for i, h in enumerate(RING):
        points[h] = tuple(sum(row[(j - i) % 6] * points[v][k]
                              for j, v in enumerate(OUTSIDE)) / total for k in (0, 1))
    # P to U increases the first coordinate, but both exits decrease it.
    assert row[0] > max(row[1], row[3], 0)
    assert points[U][0] > max(points[h][0] for h in (P, J, L, R))
    v = minus(points[U], points[F])
    a, b, j = (minus(points[h], points[U]) for h in (L, R, J))
    return eigen, fit(v, a, b), fit(v, j, b), fit(v, a, j)


def main():
    panels = book(HERE / "books.json.gz")
    previous = book(HERE.parent / "books.json.gz")
    orders = book(HERE / "order.json.gz")
    assert len(panels) == 2
    for priority, (panel, old, order) in enumerate(zip(panels, previous, orders, strict=True)):
        assert panel["priority"] == old["priority"] == order["priority"] == priority
        shots_check(panel, old, order)
        full, selected = pilots(panel)
        assert full == [366, 83, 33, 27, 57, 163]
        assert selected == [144, 56, 24, 16, 24, 56]
        eigen, lr, jr, lj = chart(full)
        assert eigen == [531441, 182001, 52977, 33489]
        assert lr[0] == (Q(52, 521), Q(156, 521))
        assert jr[0] == (Q(78, 469), Q(104, 469))
        assert lj[0] == (Q(-104, 365), Q(234, 365))
        # Deliberately fit only the two positive settings, then challenge that selection.
        curve, = kin["recover"]([lr[1], jr[1]])
        energy, mass2 = kin["mass_ratios"](*curve)
        assert 0 < mass2 < energy**2
        assert Q(439729, 10**6) < 1 / energy < Q(439731, 10**6)
        assert Q(866255, 10**6)**2 < mass2 / energy**2 < Q(866256, 10**6)**2
        eig2, lr2, jr2, lj2 = chart(selected)
        assert eig2 == [102400, 25600, 6400, 4096]
        assert lr2 == ((Q(1, 4), Q(1, 4)), (Q(1, 2), Q(3, 16)))
        assert min(jr2[0]) == min(lj2[0]) == 0
    print("Both donor switches, independent launches and 8748 pilots verified.")
    print("Illustrative selected fit only. M/E, mu/E:", float(1 / energy),
          float(mass2 / energy**2)**0.5)
    print("L,J requires a negative L weight. No mass inference survives the panel.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
