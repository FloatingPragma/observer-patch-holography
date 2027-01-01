"""Forecast a 55-entrance word from the earlier path measurements."""

from collections import Counter
import gzip
from itertools import product
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CASES = run_path(str(HERE / "cases.py"))
LEDGER = run_path(str(HERE / "ledger.py"))
SPECTRUM = run_path(str(HERE / "spectrum.py"))


def geometry(tour, doors, path):
    """Count last-door chains to each individual exit, in path order."""
    assert len(set(tour)) == len(tour) == 55
    hits = Counter()
    for word in tour:
        for i in path:
            j = i
            for _ in range(4):
                k = doors[j][word[j]]
                if k not in path:
                    hits[i, j, word[j]] += 1
                    break
                j = k
            else:
                raise ValueError("Cyclic last doors")
    gram = []
    for i in path:
        row = []
        for j in path:
            values = {hits[i, j, d] for d, v in enumerate(doors[j]) if v not in path}
            assert len(values) == 1
            row.append(values.pop())
        gram.append(row)
    assert gram == [[21, 8, 3, 1], [8, 24, 9, 3], [3, 9, 24, 8], [1, 3, 8, 21]]
    return gram


def shifts(distances, path):
    """Use only the six pair differences, the middle balance and A's index."""
    b = distances[0][1]
    t = [(b + r[0] - r[1]) * pow(2 * b, -1, 55) % 55 for r in distances]
    assert t[:2] == [0, 1]
    delta = t[2] - 3
    w = [t[path.index(i)] + delta for i in range(4)]
    return tuple(x * pow(w[0], -1, 55) % 55 for x in w)


def phase(word, doors, shift):
    total = 0
    for i, d in enumerate(word):
        for j in doors[i][:d + 1]:
            total += shift[i] - (shift[j] if j in range(4) else 0)
    return total % 55


def currents(sequence):
    """Net left-to-right changes of last payee at B and W per cycle."""
    pairs = list(zip(sequence, sequence[1:] + sequence[:1]))
    result = []
    for i in (1, 2):
        counts = Counter((x[i], y[i]) for x, y in pairs)
        result.append(counts[i - 1, i + 1] - counts[i + 1, i - 1])
    return tuple(result)


def directions(tour, doors, path):
    return [
        tuple(path.index(v) if v in path else 4 for v in (doors[i][w[i]] for i in path))
        for w in tour
    ]


def orbits(path, advance):
    """Exhaust the two possible cyclic orders at each interior reader."""
    speeds = [advance[i] for i in path]
    result = {}
    for b, w in product((1, -1), repeat=2):
        doors = [
            (1, 4, 4), (0, 2, 4) if b == 1 else (0, 4, 2),
            (1, 3, 4) if w == 1 else (1, 4, 3), (2, 4, 4),
        ]
        orbit = [None] * 55
        for word in product(range(3), repeat=4):
            out = tuple(doors[i][d] for i, d in enumerate(word))
            if any(out[i] == i + 1 and out[i + 1] == i for i in range(3)):
                continue
            index = phase(word, doors, speeds)
            assert orbit[index] is None
            orbit[index] = out
        assert None not in orbit
        flux = currents(orbit)
        assert flux == ((5 * b, 2 * w) if path[0] == 0 else (6 * b, 10 * w))
        result[flux] = orbit, doors
    assert len(result) == 4
    return result


def forecast(row, copies):
    path = CASES["order"](row)
    doors, states, _ = LEDGER["report"](row, row["books"])
    tour = states[:55]
    assert states[55:] == tour
    SPECTRUM["check"](tour, path)
    gram = geometry(tour, doors, path)
    distances = [
        [gram[i][i] + gram[j][j] - 2 * gram[i][j] for j in range(4)]
        for i in range(4)
    ]
    advance = shifts(distances, path)
    assert advance == ((1, 3, 8, 21) if path[0] == 0 else (1, 21, 7, 37))
    for j in range(4):
        assert advance[path[j]] * gram[path.index(0)][3] % 55 == gram[j][3]
    start = phase(tour[0], doors, advance)
    assert all(phase(w, doors, advance) == (start + i) % 55 for i, w in enumerate(tour))

    # Reconstruct the payee cycle without using the reference waveform.
    flux = currents(directions(tour, doors, path))
    orbit, canonical = orbits(path, advance)[flux]
    # The canonical doors start at the left neighbour (at U, the right).
    # At endpoints preserve the two different exits by their cyclic slots.
    first = []
    for i, u in enumerate(path):
        base = doors[u].index(path[i - 1 if i else 1])
        first.append((tour[0][u] - base) % 3)
    slot = phase(first, canonical, [advance[i] for i in path])
    observed, overlaps = [], []
    for j, (q, books) in enumerate(zip(CASES["sources"](row), copies, strict=True)):
        k = sum(x * y for x, y in zip(q, advance)) % 55
        expected = tour[k:] + tour[:k]
        peers, marks, work = LEDGER["report"](row, books)
        assert peers == doors and marks[55:] == expected
        assert directions(marks[55:], peers, path) == [
            orbit[(slot + k + i) % 55] for i in range(55)
        ]
        audit, busy = LEDGER["clearance"](row, books, q)
        assert audit[81:191] == marks
        if busy:
            assert j >= 6 and busy == [1] and row["level"] == 2
            overlaps.append(j)
        observed.append((k, work[55:]))
    assert observed[4][0] == observed[5][0]
    assert copies[4][-3][:2] != copies[5][-3][:2]  # B's opening entry
    assert observed[6][0] == observed[7][0] == (11 if path[0] == 0 else 22)
    for before, after in zip(observed[6][1], observed[7][1], strict=True):
        assert [after[i] - before[i] for i in path] == [-3, 0, 0, 3]
    return overlaps, (path[0], flux)


def check():
    run_path(str(HERE / "capacity.py"))["check"]()
    data = gzip.decompress((HERE / "changes.json.gz").read_bytes())
    assert sha256(data).hexdigest() == "135fd6e8aa4cb3b135b5e9264cde1b52f2c9ae9fb7c27ee3cf9ec0dd610ded52"
    total, flows = Counter(), Counter()
    for row, copies in zip(CASES["openings"](), json.loads(data), strict=True):
        found, key = forecast(row, copies)
        total.update(found)
        flows[key] += 1
    assert flows == {
        (0, (-5, 2)): 4, (0, (5, 2)): 2, (2, (6, -10)): 2,
        (2, (-6, -10)): 2, (2, (6, 10)): 2,
    }
    assert total == {6: 4, 7: 2}
    print("96 changed words match over 55 entrances. Six first entrances overlap.")
    print("Equal phase, different work. Every local nonconstant scalar needs >= 50 bins.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
