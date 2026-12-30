"""Test one issue/receipt clock on the Z drive and the gravity team's motor links."""

from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LIGHT = run_path(str(HERE / "read.py"))
N, Z = LIGHT["N"], LIGHT["Z"]
FORK = (
    HERE.parents[5]
    / "source_cone_geometry/free_release/source_motion/approach"
    / "guide_control/after_source/radial_control/two_job_clocks"
)
GRAV = run_path(str(FORK / "read.py"))["LAB"]


def envelope(pairs):
    # Local date = credits + x*(issues - credits).
    dates = [(r - c, i - s - r + c) for (s, c), (i, r) in pairs]
    return {(a - b, u - v) for (a, u), (b, v) in permutations(dates, 2)}


def witness(samples, i, j):
    (s, c), (v, w) = samples[i - 1]
    (y, t), (a, b) = samples[j - 1]
    d = w - c - b + t
    return (d, v - s - a + y - d)


def spread(lines, x):
    return max(a + x * u for a, u in lines)


def optimum(lines):
    # Only the largest intercept can bind at each slope.
    top = {}
    for a, b in lines:
        top[b] = max(top.get(b, a), a)
    candidates = {F(0), F(1)} | {
        F(y - x, m - n) for m, x in top.items() for n, y in top.items() if m != n
    }
    values = {x: spread(lines, x) for x in candidates if 0 <= x <= 1}
    bound = min(values.values())
    active = [x for x in values if values[x] == bound]
    return bound, min(active), max(active)


def drive(page):
    pos = {N: [0, 0], Z: [0, 0]}
    edges = {N: [], Z: []}
    for k, exposure in enumerate(page["drive"], 1):
        for u, v, *_ in exposure["tickets"]:
            if u in pos:
                pos[u][0] += 1
            if v in pos:
                pos[v][1] += 1
            if {u, v} == {N, Z}:
                edges[u].append((tuple(pos[u]), tuple(pos[v])))
        if k in (18, 36):
            assert pos == {N: [k // 2, k // 2], Z: [7 * k // 6, k // 6]}
    return edges


def particle():
    runs = LIGHT["LOAD"](HERE / "books.json.gz")
    all_lines = set()
    for name, run in runs.items():
        for load, page in run["ordinary"].items():
            edges = drive(page)
            for samples in edges.values():
                lines = envelope(samples)
                assert spread(lines, F(1, 3)) <= F(4, 3)
                all_lines.update(lines)
            if not load:
                assert edges[Z][:4] == [
                    ((1, 0), (0, 1)),
                    ((4, 1), (3, 4)),
                    ((7, 1), (4, 5)),
                    ((10, 1), (5, 6)),
                ]
                assert witness(edges[Z], 2, 1) == (2, -2)
                assert witness(edges[Z], 4, 8) == (-2, 10)
                assert witness(edges[Z], 11, 1) == (10, -26)
    assert optimum(all_lines) == (F(4, 3), F(1, 3), F(1, 3))
    return all_lines


def observations(panel):
    for mode, conditions in panel["trials"].items():
        for occ, source in conditions.items():
            for case, arm in source["trials"].items():
                h, k = map(int, case.split("/"))
                if k != 2:
                    continue
                t = arm["timing"]
                _, pairs, _ = GRAV["OPT"]["books"](
                    t["prior"], t["words"], panel["roster"]
                )
                path = GRAV["OPT"]["ordinary"](
                    h, pairs, {u for u in pairs if u[0] in t["drivers"]}
                )
                y = path[-2][1][0]
                sender = t["clocks"][str(y)]

                def book(u):
                    return bytes.fromhex(t["prior"][str(u)] + t["words"][str(u)])

                def when(u, j):
                    credits = sum(w % 8 >= 3 for w in book(u)[:j])
                    return (j - credits, credits)

                samples = [
                    (when(u, i), when(v, j))
                    for (u, i), (v, j) in sorted(pairs.items())
                    if u == sender and v == y
                ]
                assert len(samples) == 19
                yield (mode, occ, "near" if h == 15 else "far"), samples


def main():
    p = particle()
    print("Particle", optimum(p), "quiet-fork weights", spread(p, F(1, 4)))
    panels = GRAV["load"](FORK / "clocked.json.gz")
    g = set()
    assert set(panels) == {"14", "18"}
    for name, panel in panels.items():
        expected = {
            (m, s, r)
            for m in ("bypass", "ring")
            for s in ("0", "1")
            for r in ("near", "far")
        }
        for key, samples in observations(panel):
            expected.remove(key)
            lines = envelope(samples)
            g.update(lines)
            occupied = key[:2] == ("ring", "1")
            assert spread(lines, F(1, 3)) == (F(17, 3) if occupied else 5)
            assert spread(lines, F(1, 4)) == (F(3, 4) if occupied else 1)
            if key == ("ring", "1", "far"):
                assert witness(samples, 5, 19) == (-13, 54)
            print(
                name,
                key,
                "Z weights",
                spread(lines, F(1, 3)),
                "quiet weights",
                spread(lines, F(1, 4)),
                "own optimum",
                optimum(lines),
            )
            if key == ("ring", "0", "near"):
                assert witness(samples, 10, 8) == (3, -8)
                assert optimum(envelope(samples[:8])) == (0, F(1, 4), F(1, 4))
        assert not expected
    assert spread(p, F(1, 4)) == F(7, 2)
    assert optimum(g) == (F(29, 31), F(8, 31), F(8, 31))
    assert optimum(p | g) == (F(101, 40), F(23, 80), F(23, 80))
    for kind, lines in (("gravity", g), ("joint", p | g)):
        bound, x, last = optimum(lines)
        print(
            kind, bound, x, last, sorted((a, b) for a, b in lines if a + b * x == bound)
        )


if __name__ == "__main__":
    assert __debug__
    main()
