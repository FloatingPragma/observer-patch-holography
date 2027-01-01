"""Check both local clocks at every return to 16 without running the order solver."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "check.py"))
D = run_path(str(HERE / "adjust.py"))
B, UNIT = D["B"], D["UNIT"]


def check():
    mismatches = Counter()
    total = 0
    unique = 0
    foreign = 0
    all_dates = 0
    for roster, e, row in B["panel"]():
        words = row["words"]
        w = {u: bytes.fromhex(words[str(u)]) for u in D["WINDOW"]}
        assert w[16][:2] == (bytes((3, 5)) if e else bytes((3, 2)))
        fixed, spans = D["dates"](roster, row)
        all_dates += sum(spans.values())
        unique += len(fixed)
        total += 1

        # Compare to the earlier dates with no change at 16. The issue gap
        # and every other dated receipt are to stay fixed.
        compare = {k: 3 * t for k, t in B["F"]["phase"](words, e, 0)}
        for k, t in B["A"]["stamps"](words, e).items():
            if k[0] in (33, 35) and w[k[0]][k[1]] == 4:
                compare[k] = t
        for k, t in compare.items():
            assert 2 * fixed[k] == t + 6 * e * (k[0] == 16 and w[k[0]][k[1]] == 5)

        # Matched 33 -> 16 flights can be dated at both ends. The send dates
        # and flights stay put when the receiver changes its proposed shift.
        clock33 = dict(D["chart"](33, w[33]))
        baseline = dict(D["chart"](16, w[16], shift=0))
        candidates = Counter()
        for i, _, target in B["A"]["contacts"](words, roster, 33):
            u, k = target
            if u == 16 and i in clock33 and k in baseline:
                error = clock33[i] + 7 * UNIT // 2 + 1 - baseline[k]
                mismatches[e, error] += 1
                candidates[error] += 1
        assert candidates == {3 * e: 72}

        # Every named intake at 52 uses only the intake number and the
        # current door. The two other senders consistently pay first.
        for d, p, q, off in R["loops"](roster, e, row):
            assert fixed[52, d] - fixed[52, d - 1] == UNIT + 2
            assert off == 3 * e
        foreign += sum(1 for i, t in D["chart"](52, w[52]) if w[52][i] == 5)

    assert total == 62 and mismatches == {(0, 0): 2232, (1, 3): 2232}
    return total, mismatches, foreign, all_dates, unique


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
