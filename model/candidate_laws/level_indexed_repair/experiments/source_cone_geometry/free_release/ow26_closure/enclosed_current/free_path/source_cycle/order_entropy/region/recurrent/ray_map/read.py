"""Recover the six physical outlet counts and read the two-source exterior pattern."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SURVEY = run_path(str(HERE.parent / "read.py"))


def outlet(panel, payment):
    """Read the unique signed issue to the collector directly from the local books."""
    assert payment["units"] == payment["loss"] == 1
    exits = []
    for home in panel["sites"][1:]:
        doors = panel["doors"][str(home)]
        back = doors.index(0)
        for word in bytes.fromhex(payment["words"][str(home)]):
            if word < 3 and doors[word] == panel["sink"]:
                exits.append((home, (word - back) % 3))
    (exit_door,) = exits
    return exit_door


def records(panel, cases, cycles):
    moves, paths = SURVEY["transitions"](panel, cases)
    recurrent, _ = SURVEY["partition"](panel, moves)
    last = SURVEY["chronology"](panel, cycles, moves, paths, recurrent)
    exits, group = {}, {}
    for signature in sorted(recurrent):
        name = "".join(map(str, signature))
        group[signature] = panel["doors"]["0"][last[signature][0]]
        exits[signature] = {}
        for u, step, follow in zip(panel["sites"], cases[name], cycles[name]["after"], strict=True):
            assert step["payment"]["payer"] == follow["payer"] == u
            opened = outlet(panel, step["payment"])
            assert opened == outlet(panel, follow)
            home, d = paths[signature, u][0][-1]
            assert panel["doors"][str(home)][d] == panel["sink"]
            assert opened == (home, (d - panel["doors"][str(home)].index(0)) % 3)
            exits[signature][u] = opened
    assert Counter(group.values()) == dict.fromkeys(panel["sites"][1:], 18)
    return exits, group


def matrix(exits, group, allowed, sites, channels):
    return tuple(tuple(sum(1 for s in exits if group[s] in allowed and exits[s][u] == e)
                       for e in channels) for u in sites)


# Rows 0,I,J,K; consecutive columns I+,I-,J+,J-,K+,K-.
# J follows I in the measured door cycle at 0, K follows J.
AFTER_INSIDE = ((0, 1, 7, 6, 2, 2), (1, 9, 3, 3, 1, 1),
                (0, 0, 12, 6, 0, 0), (0, 0, 2, 2, 8, 6))


def rotate_table():
    # Give the same table in order (0,K,I,J), with column blocks (K,I,J).
    return tuple(tuple(row[k] for k in (4, 5, 0, 1, 2, 3))
                 for row in (AFTER_INSIDE[u] for u in (0, 3, 1, 2)))


def normal(row):
    total = sum(row)
    return tuple(F(x, total) for x in row) if total else ()


def tv(row, other):
    return sum(abs(x - y) for x, y in zip(row, other, strict=True)) / 2


def cut(panel, exits, group, inside):
    doors = panel["doors"]["0"]
    k = doors.index(inside)
    leaves = tuple(doors[(k + offset) % 3] for offset in range(3))
    i, j, h = leaves
    sites = (0, *leaves)
    channels = [(u, d) for u in leaves for d in (1, 2)]
    after = {u: matrix(exits, group, [u], sites, channels) for u in leaves}
    assert after[i] == AFTER_INSIDE and after[j] == rotate_table()
    ref = matrix(exits, group, leaves, sites, channels)
    assert ref[0] == (9,) * 6
    for a, u in enumerate(leaves, 1):
        assert ref[a] == tuple(21 if v == u else 3 for v, _ in channels)
    # Reciprocity on the three leaves in the reference and a signed failure after selection.
    def transfer(table, u, v):
        return sum(a for a, (home, _) in zip(table[sites.index(u)], channels, strict=True)
                   if home == v)
    for u, v in combinations(leaves, 2):
        assert transfer(ref, u, v) == transfer(ref, v, u) == 6
    assert (transfer(after[i], i, j), transfer(after[i], j, i)) == (6, 0)
    ext = {u: tuple(row[2:] for row in t[:2]) for u, t in after.items()}
    assert ext[i] == ((7, 6, 2, 2), (3, 3, 1, 1))
    assert ext[j] == ((0, 1, 7, 6), (0, 0, 2, 2))
    assert ext[h] == ((2, 2, 0, 1), (0, 0, 0, 0))
    for p in (F(0), F(1, 6), F(1, 2), F(2, 3), F(1)):
        dist = []
        for a in (0, 1):
            mixed = [(1-p)*F(n,18) + p*F(b+c,36)
                     for n, b, c in zip(ext[i][a], ext[j][a], ext[h][a], strict=True)]
            assert sum(mixed) == ((34-15*p) if a == 0 else (16-12*p))/36
            dist.append(normal(mixed))
        centre, inner = dist
        skew = (centre[0]-centre[1]) - (inner[0]-inner[1])
        assert skew == (2-3*p)/(34-15*p) and (2-34*skew)/(3-15*skew) == p
        side = sum(centre[:2])-sum(inner[:2])
        assert side == (3*p-2)*(6*p-1)/((34-15*p)*(4-3*p))
        if p == F(1, 6):
            assert side == 0 and tv(centre, inner) == F(1, 42)
        if p == F(2, 3):
            assert centre == inner == (F(1, 4),)*4
    # Resolve an arbitrary J/K split with two independent outlet imbalances.
    for n_i in range(7):
        for n_j in range(7-n_i):
            weights = (F(n_i, 6), F(n_j, 6), F(6-n_i-n_j, 6))
            patterns = []
            for donor in (0, 1):
                row = [sum(w * ext[v][donor][c] for w, v in zip(weights, leaves, strict=True))
                       for c in range(4)]
                patterns.append(normal(row))
            c, lower = patterns
            assert bool(lower) == (weights[2] != 1)
            if lower:
                assert lower[0] == lower[1] and lower[2] == lower[3]
            a, b = c[0]-c[1], c[2]-c[3]
            transmission = 12/(1-5*a-7*b)
            middle = (1-(a-b)*transmission)/3
            assert (middle+a*transmission, middle, middle-b*transmission) == weights
            assert transmission == sum(n*w for n, w in zip((17, 14, 5), weights, strict=True))
    return after


def groupings(exits, donors, numbered=True):
    groups = defaultdict(list)
    for s, readings in exits.items():
        key = tuple(readings[u] if numbered else readings[u][0] for u in donors)
        groups[key].append(s)
    return groups


def matched_key(row, leaves):
    home = row[0][0]
    return (row[0], *(row[u] for u in leaves if u != home))


def decoder(exits, group, sites):
    leaves = sites[1:]
    keybook = {matched_key(row, leaves): (s, group[s]) for s, row in exits.items()}
    assert len(keybook) == len(exits) == 54
    full = groupings(exits, sites)
    assert len(full) == 54
    blind = groupings(exits, sites, numbered=False)
    assert len(blind) == 12
    assert sum(max(Counter(group[s] for s in cases).values()) for cases in blind.values()) == 39
    # A second donor can depend on the first exit. Pick the best second donor on each branch.
    best_setting = best_group = 0
    for first in sites:
        setting_score = group_score = 0
        for members in groupings(exits, [first]).values():
            sub = {s: exits[s] for s in members}
            choices = [groupings(sub, [v]) for v in sites if v != first]
            setting_score += max(map(len, choices))
            group_score += max(sum(max(Counter(group[s] for s in cases).values())
                                   for cases in blocks.values()) for blocks in choices)
        best_setting = max(best_setting, setting_score)
        best_group = max(best_group, group_score)
    assert (best_setting, best_group) == (22, 48)
    assert max(len(groupings(exits, donors)) for donors in combinations(sites, 3)) == 38
    return keybook


def main():
    load = SURVEY["load"]
    panels = load(HERE.parents[3] / "books.json.gz")
    cases = load(HERE.parent / "books.json.gz")
    cycles = load(HERE.parent / "cycles.json.gz")
    assert set(panels) == set(cases) == set(cycles) == {"1477/0", "1477/1", "2026/0", "2026/1"}
    book = None
    for key in sorted(panels):
        panel = panels[key]
        exits, group = records(panel, cases[key], cycles[key])
        sites = panel["sites"]
        for i in sites[1:]:
            after = cut(panel, exits, group, i)
            if key == "1477/0" and i == 7:
                for u in (7,65,33):
                    print(f"0 last paid {u}; 4x6 counts: {after[u]}")
        this_book = decoder(exits, group, sites)
        if book is None:
            book = this_book
        for s, row in exits.items():
            assert book[matched_key(row, sites[1:])] == (s, group[s])
        print(key, "54 settings, 216 initial and 216 post-cycle rays; all three cuts verified")
    print("Balanced tilt: D=(2-3p)/(34-15p); adaptive three probes 54/54, best two 22/54")


if __name__ == "__main__":
    main()
