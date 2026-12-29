"""Two exact tests of the direct flat arrival hypothesis. Standard library only."""

from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from math import prod
from pathlib import Path
import runpy
from random import Random

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE / "read.py"))
forecast = runpy.run_path(str(HERE / "route.py"))["forecast"]
certify = runpy.run_path(str(HERE / "error.py"))["certify"]
POWERS = [m for n in range(7) for m in combinations_with_replacement(range(4), n)]


def differences(dates):
    return tuple(t - dates[0] for t in dates[1:])


def rank(rows, p=1009):
    """A full-rank minor modulo a prime certifies full real column rank."""
    basis = {}
    for z in rows:
        row = [prod(z[i] for i in m) % p for m in POWERS]
        for j, entry in enumerate(row):
            if not entry:
                continue
            if j not in basis:
                factor = pow(entry, -1, p)
                basis[j] = [(v * factor) % p for v in row[j:]]
                break
            for k, value in enumerate(basis[j], j):
                row[k] = (row[k] - entry * value) % p
        if len(basis) == len(POWERS):
            break
    return len(basis)


def triples(dates):
    """Hold four dates fixed up to translation. Separate three readings of the fifth."""
    witnesses = []
    for omit in range(5):
        sets = defaultdict(dict)
        for h, row in sorted(dates.items()):
            keep = row[:omit] + row[omit+1:]
            sets[differences(keep)].setdefault(row[omit] - keep[0], h)
        best = (0, (), ())
        for choices in sets.values():
            if len(choices) < 3:
                continue
            lo, hi = min(choices), max(choices)
            for x in sorted(choices):
                separation = min(x-lo, hi-x)
                if separation > best[0]:
                    best = separation, (choices[lo], choices[x], choices[hi]), (lo, x, hi)
        witnesses.append(best)
    return witnesses


def summary(dates):
    patterns = {0}
    for row in dates.values():
        for t in row:
            patterns.add(sum(1 << i for i, x in enumerate(row) if x <= t))
    rows = sorted(set(map(differences, dates.values())))
    Random(0).shuffle(rows)  # Avoid processing whole equal-coordinate slices first.
    return len(dates), len(patterns), rank(rows), [t[0] for t in triples(dates)]


def chart(dates):
    """Bracket each receiver in the explicit equal-epoch construction.

    With k differences, k space coordinates suffice. Test the two
    squared-distance inequalities after clearing denominators.
    """
    diffs = list(map(differences, dates.values()))
    length = 4 * max(1, max(abs(t) for d in diffs for t in d))
    for row in diffs:
        assert len(row) in (3, 4)
        for twice_r, sign in ((length, 1), (6 * length, -1)):
            numerators = [length**2 - d**2 - twice_r * d for d in row]
            assert all(twice_r + 2*d > 0 for d in row)
            assert sign * (sum(v**2 for v in numerators) - (length * twice_r)**2) > 0


def control():
    """Direct flights. Reduce squared range equations over the same prime field."""
    roots = {n * n % 1009: n for n in range(505)}
    anchors = ((0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (3, 4, 5))
    gen = Random(301)
    rows = []
    for _ in range(30000):
        x = tuple(gen.randrange(1009) for _ in range(3))
        squares = [sum((u-v)**2 for u, v in zip(x, h)) % 1009 for h in anchors]
        if all(n in roots for n in squares):
            rows.append(differences([roots[n] + i for i, n in enumerate(squares)]))
            if len(rows) == 219:
                break
    assert len(rows) == 219 and rank(rows) == 209
    # Keep four measured dates and give the fifth the same range as
    # the first, with one return of additional launch delay.
    # This fixture has a genuine three-space construction.
    rows = [(x, y, z, 1) for x in range(-3, 4) for y in range(-3, 4) for z in range(-3, 4)]
    chart({i: (0, *r[:3]) for i, r in enumerate(rows)})
    assert rank(rows) == 84


def compare(sites, sources):
    silent = {h: (a, b, bytes(x & 7 for x in bytes.fromhex(words)).hex())
              for h, (a, b, words) in sites.items()}
    d0, onset = forecast(silent, sources[0])
    d4, guess = forecast(silent, sources[4])
    raw, echoes, links = reader["readings"](sites, sources)
    assert len(raw) == len(sites) - 5
    assert all((onset[h], guess[h]) == (row[0], row[4]) for h, row in raw.items())
    assert all((d4[h] - d0[h]) % 2 == 0 for h in echoes)
    errors = Counter(row[4] - row[0] - (d4[h] - d0[h]) // 2 for h, row in echoes.items())
    return links, raw, echoes, errors


def audit():
    control()
    report = []
    for setting, sources, _, sites in reader["archive"]():
        links, raw, echoes, errors = compare(sites, sources)
        bounds = {(1477, 1): (4, 13), (31091, 1): (5, 14), (31091, 2): (10, 45)}
        for table, bound in zip((raw, echoes), bounds[setting[:2]]):
            assert certify(list(map(differences, table.values())), bound)
            chart(table)
            for i in range(5):
                chart({h: row[:i] + row[i+1:] for h, row in table.items()})
        report.append((setting, links, summary(raw), summary(echoes), dict(errors)))
        if setting == (1477, 1, False):
            assert [echoes[h] for h in (146, 688, 1015)] == [
                (13, 5, 14, 18, 7), (13, 5, 15, 18, 7), (14, 6, 17, 19, 8)
            ]
    return report


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for result in audit():
        print(result)
