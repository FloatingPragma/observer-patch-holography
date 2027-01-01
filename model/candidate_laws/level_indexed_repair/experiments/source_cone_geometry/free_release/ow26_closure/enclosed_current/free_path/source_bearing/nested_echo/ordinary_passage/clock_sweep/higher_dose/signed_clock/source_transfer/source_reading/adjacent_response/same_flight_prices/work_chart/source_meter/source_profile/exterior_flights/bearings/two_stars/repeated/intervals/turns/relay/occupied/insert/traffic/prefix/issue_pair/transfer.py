"""Fix both senders' dates and compare their recipients through the same clock rule."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "read.py"))
THIRD = run_path(str(HERE.parent / "third.py"))
C, R, F = A["C"], A["R"], A["F"]


def compare(row, roster, e, *, additional=None, flight_excess=None):
    words = row["words"]
    fixed = dict(F["phase"](words, e, 0))
    dates = {key: 3 * t for key, t in fixed.items()}
    for key, t in A["stamps"](words, e).items():
        u, i = key
        if u in (33, 35) and bytes.fromhex(words[str(u)])[i] == 4:
            dates[key] = t

    def impose(target, date):
        assert dates.setdefault(target, date) == date

    # The same unit of 1/3072, with both issue spacings equal to 2 units.
    u16 = {i: v for i, _, v in A["contacts"](words, roster, 16)}
    data = bytes.fromhex(words["16"])
    for j in range(72):
        k = 6 * (j + 1) + e
        assert (
            data[k - 1 : k + 3] == bytes((5, 1, 2, 0)) and dates[16, k - 1] == j * 36864
        )
        for a, recipient in enumerate((33, 7, 29)):
            target = u16[k + a]
            assert target[0] == recipient
            send = j * 36864 + 6144 + 2 * (a - 1)
            impose(target, send + 6144 + 4610 * int(recipient == 33))
    w = bytes.fromhex(words["52"])
    sent = iter(A["contacts"](words, roster, 52))
    marks = 0
    for b, z, door, credit in THIRD["runs"](w):
        i, c, target = next(sent)
        assert i + 1 == z + credit and c == door
        send = (24 * b + 9) * 1536 + 2 * (z - 2)
        impose(target, send + 6144)
        marks += int(target[0] == 79)
    if additional is not None:
        for target, date in additional.items():
            impose(target, date)
    graph = C["graph"](
        row, roster, e, fixed=dates, scale=1536, flight_excess=flight_excess
    )
    assert C["solve"](graph, 4610, 4610, True)
    return len(graph[0]) - row["loss"], marks


def check():
    p, q = R["load"](HERE.parent.parent / "books.json.gz", R["T"]["DIGEST"]).values()
    roster = p["roster"]
    assert q["roster"] == roster
    fresh = THIRD["purchases"]()
    assert THIRD["forecast"](fresh) == 16
    rows = [(e, p["arms"][k]) for e, k in enumerate(("late-full", "early-full"))]
    for batch in (
        R["load"](HERE.parent / "replies.json.gz", R["DIGEST"]),
        R["load"](HERE.parent / "middle.json.gz", R["MIDDLE"]),
        F["capture"](),
    ):
        a, b = batch.values()
        assert a == b
        rows.extend((int(k[0]), r) for k, r in a.get("arms", a).items())
    result = []
    for group in (
        [(int(k[0]), r) for k, r in next(iter(fresh.values())).items()],
        rows,
    ):
        counts = Counter()
        for e, row in group:
            THIRD["compare"](row, roster, e, counts, solve=False)
            deliveries, marks = compare(row, roster, e)
            counts["deliveries"] += deliveries
            counts["verified"] += marks
        assert counts["verified"] == counts["marks"]
        result.append((len(group), counts["deliveries"], counts["marks"]))
        print(result[-1], flush=True)
    assert result == [(8, 301536, 608), (54, 2482662, 4102)]
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
