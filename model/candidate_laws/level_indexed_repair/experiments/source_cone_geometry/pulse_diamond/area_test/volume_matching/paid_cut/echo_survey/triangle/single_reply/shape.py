"""Read what the order of the six measured echoes implies under monotone local clocks."""

from fractions import Fraction as Q
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
A, B, C = 312, 444, 724


def intervals(records, mask):
    sides = {}
    for i in (A, B, C):
        start = None
        sides[i] = {}
        for j in (A, B, C):
            if i == j:
                continue
            row = records[f"{mask}/{i}/{j}"]
            ask = row["requestIssue"]
            if start is not None:
                assert ask == start
            start = ask
            assert row["requestReceipt"]["credit"] == row["replyIssue"]["credit"]
            end = row["returnReceipt"]
            sides[i][j] = (end["credit"] - ask["credit"], end["ticket"], end["entry"])
    assert sides[C][A] == sides[C][B]
    assert sides[A][B][0] < sides[A][C][0] and sides[B][A][0] < sides[B][C][0]
    return sides


def verify():
    raw = json.loads((HERE / "records.json").read_bytes())
    s = intervals(raw, 10)
    assert s == intervals(raw, 11)
    # Prefix lengths until the short-side return, followed by the lengths
    # to the common long side. Each clock has its own arbitrary unit.
    a, b = s[A][B][0], s[B][A][0]
    c, d = s[A][C][0] - a, s[B][C][0] - b
    assert (a, c, b, d) == (2, 3, 4, 1)
    # Let u be base/(leg-base). For two blocks of n and m ticks,
    # u ranges from n/(Km) to Kn/m given longest/shortest tick <= K.
    first, second = Q(a, c), Q(b, d)
    k_squared = max(first, second) / min(first, second)
    assert k_squared == 6

    def bounds(K):
        lo = max(first, second) / K
        hi = min(first, second) * K
        return (lo / (1 + lo), hi / (1 + hi)) if lo <= hi else None

    assert bounds(Q(2)) is None
    assert bounds(Q(3)) == (Q(4, 7), Q(2, 3))
    # Explicit piecewise-linear clocks at K=3. Normalize each long side
    # to one and realize both extremal shapes and an interior point.
    for f in (Q(4, 7), Q(3, 5), Q(2, 3)):
        for n, m in ((a, c), (b, d)):
            ticks = [f / n] * n + [(1 - f) / m] * m
            assert (
                max(ticks) <= 3 * min(ticks) and sum(ticks[:n]) == f and sum(ticks) == 1
            )
    print("short/long side at K=3: [4/7, 2/3]; minimum K squared: 6")


if __name__ == "__main__":
    if not __debug__:
        raise ValueError("run with assertions enabled")
    verify()
