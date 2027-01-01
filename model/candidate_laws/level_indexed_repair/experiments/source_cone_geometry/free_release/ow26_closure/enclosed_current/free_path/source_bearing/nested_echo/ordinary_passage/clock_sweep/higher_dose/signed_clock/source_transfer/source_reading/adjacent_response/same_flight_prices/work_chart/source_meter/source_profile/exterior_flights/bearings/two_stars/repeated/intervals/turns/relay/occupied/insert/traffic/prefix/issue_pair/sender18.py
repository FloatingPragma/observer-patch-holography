"""Check the arrival gap for consecutive payments by 18, keeping both clocks fixed."""

from collections import Counter
from pathlib import Path
from runpy import run_path

B = run_path(str(Path(__file__).with_name("receiver.py")))
A, F = B["A"], B["F"]


def signed_sum(words, roster, clock):
    """Use first minus second at each sender. Shared receiver origins cancel."""
    tau = 2
    unit = 3072
    start = 53 * 12 * unit
    records = {}
    pieces = []
    for u, first, second in ((16, 33, 7), (18, 7, 35), (52, 35, 33)):
        paid = [
            (i, v)
            for i, _, v in A["contacts"](words, roster, u)
            if v[0] in (first, second)
            and v in clock
            and start <= clock[v] < start + 12 * unit
        ]
        (i, x), (j, y) = paid
        assert j == i + 1 and (x[0], y[0]) == (first, second)
        records[u, first] = x
        records[u, second] = y
        pieces.append(clock[x] - clock[y] + tau)
    assert pieces == [unit * 3 // 2 + tau, -unit // 2 + tau, 0]
    gaps = []
    for v, early, late in ((7, 16, 18), (35, 18, 52), (33, 16, 52)):
        x, y = records[early, v], records[late, v]
        assert x[1] + 1 == y[1]
        gaps.append(clock[y] - clock[x])
    assert gaps == [unit, unit + 140 * tau, unit + 141 * tau]
    assert sum(pieces) == gaps[0] + gaps[1] - gaps[2] + 3 * tau == unit + 2 * tau


def check():
    gaps = Counter()
    loops = 0
    for index, (roster, e, row) in enumerate(B["panel"]()):
        words = row["words"]
        clock = {k: 3 * v for k, v in F["phase"](words, e, 0)}
        corrected = A["stamps"](words, e)
        for key, date in corrected.items():
            u, i = key
            if u in (33, 35) and bytes.fromhex(words[str(u)])[i] == 4:
                clock[key] = date
        if index >= 54:
            signed_sum(words, roster, clock)
            loops += 1
        paid = list(A["contacts"](words, roster, 18))
        differences = []
        for (i, _, a), (j, _, b) in zip(paid, paid[1:]):
            if (
                j != i + 1
                or (a[0], b[0]) != (7, 35)
                or a not in clock
                or b not in clock
            ):
                continue
            assert bytes.fromhex(words["7"])[a[1]] == 5
            assert bytes.fromhex(words["35"])[b[1]] == 3
            assert clock[a] == (12 * (len(differences) - 1) + 5) * 3072
            differences.append(clock[b] - clock[a])
        assert len(differences) == 72
        gaps.update(differences)
    # One comparison unit is 3072. The candidate send spacing is 2.
    assert gaps == {1536: 4464}
    assert loops == 8
    return gaps, loops


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
