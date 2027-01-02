"""The order of the first receipts at 3 and 4 reverses before a common return."""

from gzip import decompress
import json
from pathlib import Path
from runpy import run_path

TURNS = run_path(str(Path(__file__).resolve().parents[1] / "check.py"))
BASE, HERE = TURNS["BASE"], TURNS["HERE"]
TAIL = (3, 0, 3, 6, 9, 4, 17, 26, 17, 4)


def readings(path, durations):
    # Use only differences on this single connected chain. A path index is not a date.
    assert len(durations) == len(path) - 1 and min(durations) > 0
    (a, b, c), (d, e, f) = ([j for j, u in enumerate(path) if u == w] for w in (3, 4))
    assert tuple(path[b : f + 1]) == TAIL
    assert (c - b, e - c, f - e) == (2, 3, 4)
    x, p, r, y, q = (
        sum(durations[i:j]) for i, j in ((a, b), (b, c), (c, e), (d, e), (e, f))
    )
    # Date of first receipt at 4 relative to first at 3.
    assert x + p + r - y == sum(durations[a:d]) - sum(durations[d:a])
    return (x, p), (y, q), r


def panel(programs, doors, slots, opening):
    books = {p[0]: rows for p, rows in programs if p in ([21], [28])}
    assert set(books) == {21, 28}
    for w in set(TAIL):
        # Includes every compact entry, grant delimiters, and the later probe.
        assert w not in {21, 28, 18}
        left, right = ([r[1].get(str(w)) for r in books[s]] for s in (21, 28))
        assert left == right and left[0]
    assert (opening[3], opening[4], opening[12]) == (97, 98, 91)
    rows = []
    for s in (21, 28):
        trial = books[s][:1]
        path = TURNS["read_grant"](trial[0][1], s, doors, slots)
        for w, payers in ((3, [6, 12, 0]), (4, [1, 9, 17])):
            assert [a for a, b in zip(path, path[1:]) if b == w] == payers
        assert path.index(4) - path.index(3) == (7 if s == 21 else -21)
        # The bit that 12 could report on its next issue to 3.
        visits = [(a, c) for a, b, c in zip(path, path[1:], path[2:]) if b == 12]
        assert visits == ([(3, 15), (15, 3)] if s == 21 else [(15, 15), (3, 3)])
        old = tuple(
            TURNS["model"](
                TURNS["echoes"](trial, (s,), w, opening[w] + 1, doors, slots, opening)
            )
            for w in (3, 4)
        )
        unit = readings(path, [1] * (len(path) - 1))
        assert old == unit[:2]
        bit = visits[0][0] == 3
        extra = {(3, 12, 3): 12, (3, 6, 9): 28 if bit else 0}
        cost = [1] + [1 + extra.get(t, 0) for t in zip(path, path[1:], path[2:])]
        alternative = readings(path, cost)
        rows.append((unit, alternative))
    assert rows == [
        (((14, 2), (12, 4), 3), ((14, 2), (40, 4), 31)),
        (((2, 2), (28, 4), 3), ((14, 2), (40, 4), 3)),
    ]
    return rows


def audit():
    assert BASE["audit"]() == (HERE / "RECEIPT.json").read_text()
    doors, slots, _, opening = BASE["opening"]()
    normal, reverse = json.loads(decompress((HERE / "books.json.gz").read_bytes()))
    result = panel(normal, doors, slots, opening)
    assert result == panel(reverse, doors, [s[::-1] for s in slots], opening)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for source, (fixed, alternative) in zip((21, 28), audit(), strict=True):
        print(
            f"Grant {source}, (3 gaps, 4 gaps, bridge): parity {fixed}, extra bit {alternative}"
        )
