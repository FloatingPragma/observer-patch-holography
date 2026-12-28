"""Read the coincidence and signed order from separate receivers and fit eight ties."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
events = runpy.run_path(str(HERE / "read.py"))["events"]
MENU = list(product(range(3), repeat=4))
TIES = ((0, 0, 0, 0), (1, 0, 1, 0), (0, 1, 1, 0), (1, 0, 0, 1),
        (2, 0, 1, 1), (0, 2, 1, 1), (1, 1, 2, 0), (1, 1, 0, 2))
ORIENT = (1, 0, 0, 0)


def solve(a, errors):
    """Use a as unit. Invert the eight specified linear observations."""
    z, p, q, r, s, t, u, v = errors
    c, d = z+a-p, z+a-r
    b = c+q-z
    return (z, (0, a, c+d-z+s), (0, b, c+d-z+t),
            (0, c, z+a+b-u), (0, d, z+a+b-v))


def margin(fit, row):
    z, a, b, c, d = fit
    i, j, k, l = row
    return z + a[i] + b[j] - c[k] - d[l]


def error_test():
    largest = 0
    tight = False
    for errors in product((-1, 1), repeat=8):
        fit = solve(0, errors)
        assert tuple(margin(fit, row) for row in TIES) == errors
        for row in MENU:
            order = abs(sum(row[:2])-sum(row[2:]))
            error = abs(margin(fit, row))
            largest = max(largest, error)
            if order:
                assert error + 1 <= 8 * order
                tight |= error + 1 == 8 * order
    assert tight and largest == 9


def observed(at_zero, at_eleven, stamp, silent):
    # The stamp and incoming word are both recorded at 0.
    issue, who, mask = next(events(at_zero))
    assert not issue and who == 11 and stamp in (1, 2)
    if silent:
        assert mask == 0
    remote = 0 if stamp == 2 else (None if silent else (-1 if mask & 16 else 1))
    # Independently inspect the order at 11.
    first, second, third = list(events(at_eleven))[:3]
    assert not first[0] and first[1] in (14, 18)
    if second[0]:
        assert second == (True, 0, mask)
        local = -1 if first[1] == 14 else 1
    else:
        assert {first[1], second[1]} == {14, 18} and third == (True, 0, mask)
        local = 0
    return remote, local


def audit():
    error_test()
    raw = gzip.decompress((HERE / "series.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "5a07878bf4d77ca945288001a3e85b95283a9de0f6c87f4b44191b93cbc7b71e"
    counts = Counter()
    for (seed, rev, wiring, rows), setup in zip(json.loads(raw), ((1477, False), (1477, True),
                                                                 (31091, False)), strict=True):
        assert (seed, rev) == setup
        at_home, replies = {}, {}
        for (row, silent, digest, body, reports), case in zip(rows, product(MENU, (False, True)),
                                                             strict=True):
            query = tuple(row)
            assert (query, silent) == case and len(digest) == 64
            books = {h: (*wiring[h], body[h]) for h in wiring}
            launch = list(events(books["10"]))[:2]
            assert [(u, v) for u, v, _ in launch] == [(True, 1), (True, 15)]
            remote, local = observed(books["0"], books["11"], reports[0], silent)
            if silent:
                assert at_home[query] == local
                assert (local == 0) == (remote == 0) and remote in (0, None)
                counts["muted"] += 1
            else:
                at_home[query] = local
                replies[query] = remote
        assert all(replies[row] == 0 for row in TIES) and replies[ORIENT] == 1
        fit = solve(1, [replies[row] for row in TIES])
        for row in MENU:
            x = margin(fit, row)
            assert (x > 0) - (x < 0) == replies[row] == at_home[row]
            if row not in TIES and row != ORIENT:
                counts["tie" if x == 0 else "ordered"] += 1
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(audit())
