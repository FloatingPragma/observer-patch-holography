"""Compare 29's local intake count with the arrival intervals predicted at 16."""

from collections import Counter
from itertools import groupby
from pathlib import Path
from runpy import run_path

T = run_path(str(Path(__file__).with_name("transfer.py")))
A, F, R, THIRD, HERE = (T[k] for k in ("A", "F", "R", "THIRD", "HERE"))


def panel():
    p, q = R["load"](HERE.parent.parent / "books.json.gz", R["T"]["DIGEST"]).values()
    roster = p["roster"]
    assert roster == q["roster"] and roster["29"][1] == [14, 16, 48]
    for e, k in enumerate(("late-full", "early-full")):
        assert p["arms"][k]["words"] == q["arms"][k]["words"]
        yield roster, e, p["arms"][k]
    for batch in (
        R["load"](HERE.parent / "replies.json.gz", R["DIGEST"]),
        R["load"](HERE.parent / "middle.json.gz", R["MIDDLE"]),
        F["capture"](),
        THIRD["purchases"](),
    ):
        a, b = batch.values()
        assert a == b
        for k, row in a.get("arms", a).items():
            yield roster, int(k[0]), row


def door_dates(w):
    """Use the door on arrival. Keep an empty slot when a neighbour is silent."""
    run = -1
    for i, c in enumerate(w):
        if c < 3:
            continue
        if not i or w[i - 1] < 3:
            run += 1
        if 1 <= run <= 72:
            yield (29, i), (12 * (run - 1) + 4 + (c - 4)) * 3072 + 2


def check():
    starts, groups, intervals = Counter(), Counter(), Counter()
    total = payments = 0
    for roster, e, row in panel():
        words = row["words"]
        w = bytes.fromhex(words["29"])
        arrivals = {i: v for i, _, v in A["contacts"](words, roster, 16)}
        targets = [arrivals[6 * (j + 1) + e + 2] for j in range(72)]
        assert all(u == 29 for u, i in targets)
        dates = []
        run = -1
        for i, c in enumerate(w):
            if c < 3:
                continue
            if not i or w[i - 1] < 3:
                run += 1
                start = i
            if (29, i) == targets[len(dates)]:
                assert c == 4
                dates.append((run, i - start))
                if len(dates) == 72:
                    break
        assert len(dates) == 72
        starts[tuple(dates[:3])] += 1
        grouped = [bytes(g) for incoming, g in groupby(w, lambda c: c >= 3) if incoming]
        groups.update(grouped[r] for r, j in dates)
        intervals.update((b - a, k - j) for (a, j), (b, k) in zip(dates, dates[1:]))
        additional = dict(door_dates(w))
        assert all(
            additional[t] == (12 * j + 4) * 3072 + 2 for j, t in enumerate(targets)
        )
        total += len(additional)
        payments += T["compare"](row, roster, e, additional=additional)[0]
    assert starts == {((1, 1), (2, 0), (3, 1)): 62}
    assert groups == {
        bytes([3, 4, 5]): 2238,
        bytes([3, 4]): 1110,
        bytes([4, 5]): 862,
        bytes([4]): 254,
    }
    assert intervals == {(1, 0): 2232, (1, -1): 1116, (1, 1): 1054}
    assert (total, payments) == (10912, 2784198)
    return starts, groups, intervals, total, payments


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
