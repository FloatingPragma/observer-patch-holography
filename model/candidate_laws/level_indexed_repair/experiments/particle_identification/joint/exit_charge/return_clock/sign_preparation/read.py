"""Retest which sign reaches a common detector, using native payments and task prices."""

from collections import Counter
from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RETURN = run_path(str(HERE.parent / "read.py"))
LAB = RETURN["PRIOR"]
THIRD = Fraction(1, 3)


def measure_ring():
    data = LAB["load"](HERE / "books.json.gz")
    ring, rim, roster = data["ring"], data["rim"], data["roster"]
    sites = ring + rim
    gains = RETURN["effective_meter"](sites)
    weights = dict(zip(sites, gains, strict=True))
    index = {u: i for i, u in enumerate(sites)}
    plus = set(ring[:3] + rim[:3])
    for center in (ring[1], ring[4]):
        assert {weights[v] for v in roster[str(center)][0]} == {weights[center]}

    def read_arm(row, blank, path):
        assert (
            not blank["grants"] and not blank["cuts"] and blank["cold"] == row["cold"]
        )
        assert row["grants"] == path[:1]
        hits = RETURN["contacts"](row, roster)
        assert [(u, v) for u, v, _ in hits] == list(zip(path, path[1:]))
        ticks, ordinals = Counter(), Counter()
        tickets = []
        for u, v, n in hits:
            door = roster[str(u)][0].index(v)
            ordinals[u, v] += 1
            ticks[v] += 1
            tickets.append((u, door, ordinals[u, v], v, ticks[u], n))
            assert n == ticks[v]
        snapshots, words = LAB["track"](row, roster, sites, gains)
        crossed = 0
        observed = []
        for i, (reading, holding) in enumerate(snapshots):
            current = path[i]
            assert holding == {current: 1}
            if i:
                crossed += (current in plus) != (path[i - 1] in plus)
            a = sum(q for u, q in reading.items() if u in plus)
            b = sum(q for u, q in reading.items() if u not in plus)
            launch_positive = int(path[0] in plus)
            assert a == THIRD * (launch_positive + crossed)
            assert b == -THIRD * ((1 - launch_positive) + crossed)
            observed.append((a, b))
        return tickets, snapshots, words, observed

    suffix_results = {}
    for start in (0, 3):
        ids = [(start + i) % 6 for i in range(3)]
        source, middle, tip = (ring[i] for i in ids)
        catcher = rim[ids[1]]
        common = [source, middle, tip, middle, catcher]
        other = (start + 3) % 6
        approach = [ring[(other + i) % 6] for i in range(3)]
        sign = gains[start]
        left = read_arm(
            data["cases"][f"{start}/{start}"], data["cases"][f"{start}/blank"], common
        )
        remote = read_arm(
            data["cases"][f"{start}/{other}"],
            data["cases"][f"{start}/blank"],
            approach + common,
        )
        a, b = left[0], remote[0][-4:]
        assert [t[:4] for t in a] == [t[:4] for t in b]
        assert a[0][4] == 0 and b[0][4] == 1 and a[0][5] == b[0][5] == 1
        assert a[1:] == b[1:]
        for u in (middle, tip, catcher):
            assert left[2][u] == remote[2][u]
        assert [t[5] for t in a if t[3] == middle] == [1, 2]
        assert left[1][-1] == ({catcher: sign}, {catcher: 1})
        for j in range(3, len(approach + common)):
            difference, _ = remote[1][j]
            assert difference == {approach[-1]: -2 * sign, (approach + common)[j]: sign}
        assert remote[1][-1] == ({catcher: sign, approach[-1]: -2 * sign}, {catcher: 1})
        suffix_results[start] = (left[2][middle], left[2][catcher], a, b)

    # Same funded source, same exit, same first and last observer books.
    control = LAB["load"](HERE / "crossings.json.gz")
    assert control["roster"] == roster
    controls = []
    for key, route in (("capture", (0, 1, 2, 8)), ("cross", (0, 1, 2, 3, 2, 8))):
        row = control["cases"][key + "/0"]
        result = read_arm(
            row, control["cases"][key + "/blank"], [sites[i] for i in route]
        )
        saved = LAB["terminal_savings"](row["cold"], row["cuts"][-1]["panel"], rim)
        assert LAB["differential"](saved) == 1
        controls.append(result)
    short, long = controls
    for u in (ring[0], rim[2]):
        assert short[2][u] == long[2][u]
    assert [a[3][-1] for a in controls] == [(THIRD, 0), (1, -2 * THIRD)]

    # Audit *all* ordinary single-source flights in the earlier exhaustive archive.
    archive = LAB["load"](LAB["CHARGE"] / "buried_target/books.json.gz")
    doors, slots = zip(
        *[
            [[index.get(v) for v in row] for row in archive["charts"][str(u)]]
            for u in sites
        ]
    )
    openings = LAB["RING_READER"]["OPENINGS"]
    arrivals, full, final_crossings = Counter(), Counter(), Counter()
    for j in range(6):
        books = archive["cases"][f"-1/{j}"]
        for opening, raw in zip(openings, books, strict=True):
            walk = LAB["RING_READER"]["decode"](raw, -1, j, opening, doors, slots)
            ledger = [Fraction(0)] * 12
            ledger[j] = gains[j]
            count = 0
            for u, v in zip(walk, walk[1:]):
                ledger[u] -= gains[v]
                ledger[v] += gains[v]
                count += (sites[u] in plus) != (sites[v] in plus)
                positive = sum(ledger[k] for k in (0, 1, 2, 6, 7, 8))
                assert positive == THIRD * (int(j < 3) + count)
                arrivals[j // 3, v] += 1
                if ledger[v] == gains[j] and sum(x != 0 for x in ledger) == 1:
                    full[j // 3, v] += 1
                    assert count == 0
            final_crossings[count] += 1
    assert arrivals.total() == 12000
    assert final_crossings == {0: 2700, 1: 950, 2: 620, 3: 64, 4: 40}
    for idx in (1, 4):
        own = idx // 3
        assert (arrivals[own, idx], arrivals[1 - own, idx]) == (941, 330)
        assert (full[own, idx], full[1 - own, idx]) == (729, 0)
    return suffix_results, final_crossings


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    suffix, crossings = measure_ring()
    for start, (midbook, catchbook, local, remote) in suffix.items():
        print(start, midbook, catchbook, local, remote)
    print("Crossing counts:", sorted(crossings.items()))
