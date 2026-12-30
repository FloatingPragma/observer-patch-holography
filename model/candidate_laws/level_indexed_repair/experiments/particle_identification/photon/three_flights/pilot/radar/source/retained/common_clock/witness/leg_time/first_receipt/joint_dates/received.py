"""Bracket R's received marks by a second receiver's own acknowledged marks."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FEEDBACK = HERE.parent / "ruler/feedback"
PAIRED = run_path(str(FEEDBACK / "paired.py"))
SOURCE = PAIRED["source"]
F, R, PAYER, GUIDE = 62737, 62742, 1945, 1950


def received_paths():
    meter = SOURCE["C"]["G"]
    log, matched = meter["signed"](meter["load"](FEEDBACK / "period.json.gz"), False)
    edges = {
        (u, i): [((u, (i + 1) % len(word)), int(i + 1 == len(word)))]
        for u, word in log.items()
        for i in range(len(word))
    }
    for receipt, issue in matched.items():
        edges[issue].append((receipt, 0))
    (tick,) = [(R, i) for i, row in enumerate(log[R]) if row[:2] == ("in", F)]
    assert tick == (R, 4) and matched[tick] == (F, 5)
    sent = [(PAYER, i) for i, row in enumerate(log[PAYER]) if row[:2] == ("out", GUIDE)]
    assert sent == [(PAYER, 2), (PAYER, 5)]
    assert len(log) == 752 and sum(map(len, log.values())) == 2280
    offsets = []
    for a, b in ((sent[0], tick), (tick, sent[0])):
        blocks, hops = SOURCE["shortest"](edges, a, b)
        assert hops[0][0] == a and hops[-1][1] == b
        assert all(p[1] == q[0] for p, q in zip(hops, hops[1:]))
        assert sum(dict(edges[first])[last] for first, last in hops) == blocks
        offsets.append(blocks)
    return offsets


def check():
    PAIRED["check"]()
    out, back = received_paths()
    assert (out, back) == (273, 93)
    # At the cut, 190 issues to R have settled. The next complete block
    # contains F's issue 191 and R's matched receipt on that contact.
    for m, expected in ((437, (493, 1170)), (637, (593, 1370))):
        even = m + 2 - m % 2
        tick = 191 + (even - 380) // 2 + out
        guide_after = even + 2 * (out + back)
        assert (tick, guide_after) == expected
    # The finite recurrence in ../ruler/feedback/ translates the second
    # restored reply by N blocks and preserves those two directed paths.
    n = 2**21
    inner = 437 + 2 * n - 1170
    outer = 1170 + 2 * n - 437
    minimum = inner + 1  # both inner endpoint marks lie strictly inside
    maximum = outer - 1  # both outer endpoint marks lie strictly outside
    assert (minimum, maximum) == (2 * n - 732, 2 * n + 732)
    print(
        f"For {n} R intervals: {minimum} to {maximum} guide marks between R endpoints."
    )
    lo, hi = Q(n, outer), Q(n, inner)
    assert lo < Q(1, 2) < hi < Q(3, 4)
    print("Uniform 1950 period per mean R interval, open bounds:", lo, hi)
    print(float(lo), float(hi))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
