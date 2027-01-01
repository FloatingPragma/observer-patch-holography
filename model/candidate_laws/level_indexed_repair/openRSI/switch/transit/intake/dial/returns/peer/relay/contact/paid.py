"""Compare the return dates observed at 170 and 96 for three receipts at 131."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

B = run_path(str(Path(__file__).with_name("bridge.py")))
R, W, Z = B["R"], B["W"], B["Z"]


def ratio(t):
    a, b, c = t
    assert a < b < c
    return F(c - b, b - a)


def pair(w, u, v):
    """One-based entries of the issue and receipt of each payment, by ordinal."""
    sent = (i for i, event in enumerate(w[u], 1) if event == (0, v))
    received = (j for j, event in enumerate(w[v], 1) if event == (1, u))
    return tuple(zip(sent, received, strict=True))


def dates(w, r, u, entries):
    start = r["start"][str(u)][0]
    return entries, tuple(start + sum(a for a, _ in w[u][:i]) for i in entries)


def echoes(w, r, u, events):
    """Last contact reaching 131 through A, first contact back strictly after A."""
    there, back = pair(w, u, 131), pair(w, 131, u)
    sends = tuple(max(i for i, j in there if j <= a) for a in events)
    replies = tuple(next((i, j) for i, j in back if i > a) for a in events)
    issues, receives = zip(*replies)
    assert all(s < t for s, t in zip(sends, receives))
    return dates(w, r, u, sends), dates(w, r, u, receives), issues


def local(w, r):
    """Use only the signed book of 170 and its starting credit."""
    pulses = [i for i, event in enumerate(w[170], 1) if event == (1, 135)]
    sends = tuple(pulses[j - 1] + 1 for j in (2, 3, 8))
    assert all(w[170][s - 1] == (0, 131) for s in sends)
    receipts = tuple(w[170].index((1, 131), s) + 1 for s in sends)
    return dates(w, r, 170, sends), dates(w, r, 170, receipts)


def midpoint(sends, receives):
    # The common factor of one half cancels.
    return tuple(
        ratio(tuple(x + y for x, y in zip(a, b))) for a, b in zip(sends, receives)
    )


def handling(w, events, issues, returns):
    # Count the intervening receipts and record the actual short-wait labels.
    counts, labels = [], []
    for a, i, j in zip(events, issues, returns):
        block = w[131][a:i]
        assert [v for inc, v in block if not inc] == [96, 168, 170]
        counts.append(sum(inc for inc, _ in block))
        pos = next(n for n in range(1, i) if w[131][i - n - 1][0])
        end = next(k for k in range(j, len(w[170])) if not w[170][k][0])
        labels.append((pos, tuple(v for _, v in w[170][j:end])))
    return tuple(counts), tuple(labels)


def short(w, r):
    """Check the independent timing prediction for the closes following the echoes."""
    es = W["arrows"](w, r, W["READERS"])
    basis = W["build"]([e for e in es if len(e[3]) <= 1])

    def gap(i, j):
        return W["equation"]((170, i), (170, j))

    def equals(x, y, scale):
        assert not W["reduce"](W["plus"](x, y, -scale), basis)

    first, second = gap(20, 23), gap(23, 35)
    equals(second, first, F(13, 2))
    equals(gap(23, 25), first, F(3, 2))
    equals(gap(25, 38), second, 1)


# Each line gives the send dates, receipt dates and both midpoint gap ratios
# at 96. Each pair uses signed entries first, then lifetime credits.
READINGS = (
    (((18, 24, 66), (50, 53, 74)), ((22, 31, 73), (53, 58, 79)), (F(28, 5), F(21, 4))),
    (((18, 24, 72), (50, 53, 77)), ((22, 31, 74), (53, 58, 79)), (F(91, 15), F(45, 8))),
    (((19, 25, 72), (51, 54, 77)), ((24, 31, 74), (54, 58, 79)), (F(90, 13), F(44, 7))),
)


def check(paired):
    missed, classes, waits, tested = Counter(), Counter(), Counter(), set()
    changed = 0
    for key, w, r, _ in R["books"](paired):
        if Z["stops"](w, r) != "111":
            continue
        sends, returns = local(w, r)
        yes = ratio(returns[0]) == F(13, 2)
        assert ratio(returns[1]) == ratio(returns[0])
        # Independent disclosure. The 131 to 96 classification uses no echoes.
        b, a = zip(*Z["P"]["read"](w, r))
        events = B["entries"](w, r, 131, a)
        s, e, issues = echoes(w, r, 170, events)
        assert (s, e) == (sends, returns)
        outgoing = pair(w, 170, 131)
        assert all(x in outgoing for x in zip(sends[0], events))
        assert yes == (B["transfer"](w, r) is not None)
        if not yes:
            missed[returns] += 1
            continue

        assert b == (20, 23, 35)
        assert B["entries"](w, r, 170, b) == (6, 12, 36)
        assert sends == ((7, 13, 37), b)
        assert returns == ((11, 15, 41), (22, 24, 37))
        assert midpoint(s, e) == (5, 5)
        counts, labels = handling(w, events, issues, returns[0])
        waits[counts] += 1
        standard = (1, (135,))
        special = (2, ()) if key == "139" else standard
        assert labels == (standard, special, standard)
        changed += special != standard

        s, e, issues = echoes(w, r, 96, events)
        assert issues == tuple(a + 1 for a in events)
        classes[READINGS.index((s, e, midpoint(s, e)))] += 1
        if not paired and key in {"base", "33", "54"}:
            assert dates(w, r, 170, (12, 16, 42))[1] == (23, 25, 38)
            short(w, r)
            tested.add(key)

    assert changed == 1
    assert tested == (set() if paired else {"base", "33", "54"})
    assert [classes[j] for j in range(3)] == ([127, 9, 2] if paired else [129, 8, 2])
    assert missed == Counter(
        {
            ((11, 15, 37), (22, 24, 35)): 5 if paired else 4,
            ((7, 13, 37), (20, 23, 35)): 2,
            ((7, 15, 37), (20, 24, 35)): 2,
            ((11, 15, 43), (22, 24, 38)): 1,
        }
    )
    assert classes.total() + missed.total() == 148
    print("D" if paired else "S", classes, missed.total(), flush=True)
    return waits


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    assert check(False) + check(True) == Counter(
        {(1, 2, 2): 252, (1, 3, 1): 16, (1, 3, 2): 6, (1, 2, 3): 2, (1, 2, 1): 1}
    )
