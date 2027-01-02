"""Turn tracking at intermediate local receipts. See TEN_TURNS.md."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "crossed.py"))
F = run_path(str(HERE / "six_fringes.py"))
TRACE = run_path(str(HERE / "two_returns.py"))
A = Q(201, 2)
B = Q(199, 2)
Q0 = Q(71, 201) ** 2
Q1 = Q(89, 199) ** 2
CAP = 3 * Q1 - 2 * Q0


def dates(words, raw, rev, trial, stride, limit):
    # Enclose actual end readings in rational intervals, including the two
    # intermediate choices specified in the note.
    book, latest = TRACE["past"](words, rev)
    edges, order = TRACE["P"]["graph"](book)
    y = (A, B, Q(100), A)[trial]
    ratio = Q0 + trial * (Q1 - Q0)
    bracket = (
        (Q(71, 2),) * 2,
        (Q(89, 2),) * 2,
        (Q(5246, 100), Q(5247, 100)),
        (A * Q(592040814490, 10**12), A * Q(592040814491, 10**12)),
    )
    lo, hi = bracket[trial]
    assert lo**2 <= ratio * y * y <= hi**2
    assert F["N"][trial] - Q(1, 2) <= lo <= hi <= F["N"][trial] + Q(1, 2)
    times = {}
    n = {19: 0, 40: 0}
    step = Q(1, 10**16)
    for event in order:
        u, k = event
        a, b = Q(0), Q(1)
        if u in n and book[u][k - 1] > 0:
            n[u] += 1
            j = n[u]
            p = int(u == 40)
            assert latest[event][1 - p] == max(raw[p][j - 1] - [122, 121][p], 0)
            if j % stride == 0:
                small, big = (lo, hi) if u == 19 else (y, y)
                a = max(a, (Q(j, 3) - limit) / small)
                b = min(b, (Q(j, 3) + limit) / big)
        times[event] = max([a] + [times[v] for v in edges[event]]) + step
        assert times[event] < b
    assert (n[19], n[40]) == (F["L"][trial], 300)


def check():
    assert CAP == Q(560791681, 1599920001)
    assert CAP + Q(6, 10000) < Q(16, 27) ** 2
    panel = P["READ"](HERE / "crossed.json.gz", P["DIGESTS"]["crossed"])
    for rev, (key, start, rows) in zip((False, True), panel, strict=True):
        assert key == [rev, 0, 0, 0, 113, 118] and start == [121, 122]
        for trial, g in enumerate(F["GRANTS"][:4]):
            _, words, raw = next(row for row in rows if row[0] == g)
            for stride, i, j, lower in (
                (3, 126, 132, 1001871561),
                (1, 131, 136, 1056975607),
            ):
                if trial == 3:
                    assert raw[1][j - 1] - 121 >= i
                d = Q(lower, 10**8)
                assert (Q(i, 3) - d) ** 2 > CAP * (Q(j, 3) + d) ** 2
                dates(words, raw, rev, trial, stride, d + Q(1, 10**8))
        print(
            "Reversed", rev, "both tracking bounds and all four signed orders checked."
        )
    return True


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
