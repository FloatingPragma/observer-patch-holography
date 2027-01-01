"""A sharp grid limit for one flight per grant. See FLIGHT.md."""

from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
GRID = run_path(str(HERE / "grid.py"))
CLOCK = GRID["CLOCK"]
LINKS = CLOCK["G"]
EQUAL = run_path(str(Path(LINKS["__file__"]).with_name("equal_flights.py")))
TEN = (10, (0, 1, 3, 5, 6, 8), 1)
FINE = (
    (59, (0, 2, 27, 31, 32, 57), 3),
    (59, (0, 6, 22, 34, 37, 53), 9),
)


TRANSFER = (61, (0, 2, 15, 45, 46, 59), 29)
# Here the flight advances a whole number of positions.
LEAST_MEMORY = (
    (102, (0, 2, 5, 57, 58, 61), 12),
    (102, (0, 2, 5, 51, 64, 67), 24),
    (102, (0, 2, 5, 57, 64, 67), 24),
)


def candidates(n):
    """Integer phase positions. Flight is measured in half positions."""
    for u in range(1, n):
        for s in range((n+u)//2+1, n):
            a = 2*s-u-n
            # Twice a flight is a whole number of positions.
            # Remove any overlap between a phase and its shifted copies.
            blocked = {(a*k) % (2*n) for k in range(-16, 17) if k}
            if 0 in blocked:
                continue
            for b in range(u+1, n-s):
                v, t = u+b, s+b
                fixed = (0, u, v, s, t)
                if any(2*(y-x) in blocked for x in fixed for y in fixed if x < y):
                    continue
                for r in range(v+a+1, s):
                    if any(2*abs(r-x) in blocked for x in fixed):
                        continue
                    yield n, (0, u, v, r, s, t), a


def equal_dates(sites, chart, run):
    p, h, _, _, x, _, y = sites
    books = {int(u): bytes.fromhex(w) for u, w in run["words"].items()}
    sent, _ = LINKS["match"](chart, books)
    _, incoming, todo = LINKS["project"](books, sent, (p, h, x, y))
    ticks = {}
    for u, v in ((p, h), (h, p)):
        local, _ = CLOCK["local"](books[u], u, v, chart, 192)
        ticks.update(local)
    direct = [(a, b) for a, b in sent.items() if a in ticks and b in ticks]
    assert len(direct) == 384
    # Twice the phase gradients in u,b,r at fixed d/T. The turn
    # indices are fixed. Every directly pinned transfer stays exact.
    slopes = ((0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 0, 2), (1, 0, 0), (1, 2, 0))
    assert len(set(slopes)) == 6
    for axis in zip(*slopes):
        origin = axis[chart[p][0].index(h)]-axis[4]
        delta = {(u, i): axis[books[u][i-1]]+origin*(u == h) for u, i in ticks}
        assert all(delta[a] == delta[b] for a, b in direct)

    limits = ((1, (0, 0, 0, 1, 1, 1), 0), (1, (0, 0, 0, 2, 2, 2), 1))
    for n, positions, d in (*limits, TEN, *FINE, TRANSFER, *LEAST_MEMORY):
        phases = positions if n == 1 else tuple(2*j for j in positions)
        origin = phases[chart[p][0].index(h)]+d-phases[4]
        dates = {(u, i): 2*n*b+phases[books[u][i-1]]+origin*(u == h)
                 for (u, i), b in ticks.items()}
        assert all(dates[b]-dates[a] == d for a, b in direct)
        assert EQUAL["exact"](todo, dates, sent, incoming, d, strict=n > 1)
    return len(sent)


def translated(records, p, grid):
    n, positions, d = grid
    phases = tuple(2*j for j in positions)
    words = GRID["grid_words"](records, p, n, phases)
    assert len(words) == 17
    if n == 10:
        assert GRID["lags"](words, n) == 1360
        return

    # Check every collision at the proposed times, then fold eight contacts.
    assert len({(i+k*d) % (2*n) for i in phases for k in range(17)}) == 102
    times, folded = {}, {}
    stride = 2 if d % 2 == 0 else 1
    period = 16*n//stride
    for k, word in enumerate(words):
        for i, code in word.items():
            first = (2*i+k*d)//stride
            assert folded.setdefault(first % period, code) == code
            for j in range(4):  # four periods within the measured window
                assert times.setdefault(first+j*period, code) == code
    assert len(folded) == 816
    if n == 102:
        assert len(folded) == period
        assert all(any(value == code for value in word.values())
                   for word in words for code in range(6))
    # Actual pairs inside the window, without assuming the hidden state returns.
    for lag in range(1, period):
        assert any(t+lag in times and times[t+lag] != code for t, code in times.items())
    return period


def check():
    assert tuple(g for n in range(54, 60) for g in candidates(n)) == FINE
    # The source interval test needs r-v > v+(n-t).
    surviving = []
    for n in range(54, 62):
        for grid in candidates(n):
            _, _, v, r, _, t = grid[1]
            if r-v > v+n-t:
                surviving.append(grid)
    assert surviving == [TRANSFER]
    result = {}
    for sites, chart, records in GRID["PAUSE"]["series"]():
        p = sites[0]
        if p == 662994:
            books = {int(u): bytes.fromhex(w) for u, w in records[0]["words"].items()}
            sent, _ = LINKS["match"](chart, books)
            EQUAL["comparison"](sites, books, sent)
        translated(records, p, TEN)
        grids = (*FINE, TRANSFER, *LEAST_MEMORY)
        dimensions = tuple(translated(records, p, g) for g in grids)
        result[p] = dimensions, sum(equal_dates(sites, chart, run) for run in records)
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
