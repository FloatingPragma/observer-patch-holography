"""Can we keep the 29 clock and extend the issue spacing to all three payees of 18?"""

from pathlib import Path
from runpy import run_path

B = run_path(str(Path(__file__).with_name("receiver.py")))
A, F, T = B["A"], B["F"], B["T"]


def extend(roster, words, dates, clock):
    """Check whole groups at 29 and 7 and the intake at 18."""
    for u, first, rest, recipients in (
        (29, 9, (2, 0), (16, 14, 48)),
        (7, 8, (2, 0), (16, 18, 0)),
    ):
        w = bytes.fromhex(words[str(u)])
        out = list(A["contacts"](words, roster, u))
        for j in range(72):
            k = 3 * (j + 1)
            start = out[k][0]
            assert w[start - 1] >= 3 and w[start : start + 3] == bytes((1, *rest))
            base = (12 * (j - (u == 7)) + first + 2) * 3072
            for z, expected in enumerate(recipients):
                i, _, target = out[k + z]
                assert i == start + z and target[0] == expected
                if z == 0:
                    assert clock[target] == base
                else:
                    assert dates.setdefault(target, base + z * 2) == base + z * 2


def compare_rows(rows, full=True):
    total = 0
    trials = 0
    missing = 0
    for roster, e, row in rows:
        words = row["words"]
        dates = dict(B["door_dates"](bytes.fromhex(words["29"])))
        clock = {k: 3 * v for k, v in F["phase"](words, e, 0)}
        contacts = list(A["contacts"](words, roster, 18))
        count = 0
        for (i, _, a), (j, _, b), (k, _, c) in zip(
            contacts, contacts[1:], contacts[2:]
        ):
            if (
                (b[0], c[0]) != (7, 35)
                or j + 1 != k
                or b not in clock
                or c not in clock
            ):
                continue
            assert i + 1 == j and a[0] == 9
            assert clock[c] - clock[b] == 1536
            if full:
                w = bytes.fromhex(words["18"])
                start = i
                while start and w[start - 1] >= 3:
                    start -= 1
                assert w[start:i] in (bytes((3, 4, 5)), bytes((3, 5)))
                missing += int(i - start == 2)
                for idx in range(start, i):
                    t = clock[b] + (w[idx] - 10) * 3072 + 2
                    assert dates.setdefault((18, idx), t) == t
            # Send to 9 one spacing before 7. Both flights cost two.
            dates[a] = clock[b] - 2
            count += 1
        assert count == 72
        if full:
            extend(roster, words, dates, clock)
        trials += count
        extra = {(18, 35): 1534, (35, 18): 1534}
        total += T["compare"](row, roster, e, additional=dates, flight_excess=extra)[0]
    return trials, total, missing


def check(full=True):
    trials, total, missing = compare_rows(B["panel"](), full)
    assert (trials, total) == (4464, 2784198)
    assert missing == (124 if full else 0)
    return trials, total, missing


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
