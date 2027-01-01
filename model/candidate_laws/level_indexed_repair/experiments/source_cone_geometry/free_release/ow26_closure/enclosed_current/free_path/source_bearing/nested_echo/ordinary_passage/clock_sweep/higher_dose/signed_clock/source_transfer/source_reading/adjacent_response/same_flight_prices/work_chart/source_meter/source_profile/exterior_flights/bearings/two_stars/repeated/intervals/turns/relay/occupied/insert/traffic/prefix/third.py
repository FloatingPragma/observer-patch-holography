"""Compare 79's directly received numbers with 52's runs of issues."""
from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "fourth_clock.py"))
C, R = F["C"], F["R"]
DIGEST = "7e07f6e6322422ec32c93b77b4dbe7832a85600e6603cdab44a29218b2ce3ea8"


def purchases():
    return R["load"](HERE / "third.json.gz", DIGEST)


def forecast(data):
    a, b = data.values()
    assert a == b
    count = 0
    for rows in data.values():
        for e, y in product(range(2), repeat=2):
            prior = None
            for x in (0, 1):
                row = rows[f"{e}/{x}/{y}"]
                i, j = (row["cuts"][s] for s in ("52", "79"))
                source, dest = (row["journals"][s] for s in ("52", "79"))
                event = dest[j+183]
                earlier = dest[j+179]
                assert event["contact"][1:] == [0, 58] and earlier["contact"][1:] == [0, 57]
                assert event["clock"]["credit"] == 111 == dest[j]["clock"]["credit"]+92
                expected = 173-2*x
                assert earlier["latestForeignCredit"] == 169
                assert event["latestForeignCredit"] == expected
                for op, entry in ((270, earlier), (277-2*x, event)):
                    issue = source[i+op]
                    assert issue["kind"] == "debit" and entry["kind"] == "credit"
                    assert issue["contact"] == entry["contact"]
                    assert issue["clock"]["credit"] == entry["latestForeignCredit"]
                # Compare every field up to and including the first differing mark.
                same = dest[:j+183] + [{k: v for k, v in event.items() if k != "latestForeignCredit"}]
                if x:
                    assert same == prior
                prior = same
                count += 1
    assert count == 16
    return count


def runs(word):
    """Run index b, total issue number z, door and cumulative credit at 52."""
    b, z, n, start = -3, 0, 0, 0
    for i, c in enumerate(word):
        if c >= 3:
            n += 1
            continue
        if i and word[i-1] >= 3:
            if b >= -1:
                assert 2 <= z-start <= 3
            start = z
            b += 1
            if b == 86:
                return
            assert (n == 1 if b == -2 else 2 <= n <= 3)
            n = 0
        z += 1
        assert -2 <= b <= 85 and c == z % 3
        yield b, z, c, i+1-z
    raise AssertionError("short window")


def compare(row, roster, early, totals, *, solve=True, shift7=None):
    words = row["words"]
    w = {u: bytes.fromhex(words[str(u)]) for u in (52, 79, 33, 35)}
    assert roster["52"][0] == [79, 35, 33]
    assert [roster[str(u)][1].index(52) for u in (79, 35, 33)] == [0, 1, 1]
    slots = {u: iter([i for i, op in enumerate(w[u]) if op == 3+(u != 79)])
             for u in (79, 35, 33)}
    # Use units 1/1536. At 35 change the offset from one half to a third.
    fixed = {}
    for (u, i), t in F["phase"](words, early, 0):
        delta = 3*w[u][:i].count(4) - (u == 35) if u in (33, 35) else 0
        fixed[u, i] = t*3//2 + delta
    previous = None
    for b, z, c, credit in runs(w[52]):
        u = roster["52"][0][c]
        i = next(slots[u])
        assert roster[str(u)][1][w[u][i]-3] == 52
        arrival = (24*b+13)*768 + z-2
        if u == 79:
            h = sum(a >= 3 and (k == 0 or w[79][k-1] < 3)
                    for k, a in enumerate(w[79][:i+1]))
            totals["miss"] += h-2 != b
            totals["marks"] += 1
            if "journals" in row:
                tick = sum(a >= 3 for a in w[79][:i+1])
                stamp = row["front"][tick-1]
                assert stamp == credit + row["journals"]["52"][row["cuts"]["52"]]["clock"]["credit"]
                if z == 138:
                    assert (i+1, tick, stamp) in ((183, 92, 171), (183, 92, 173))
                    assert (b, credit+z) == (52-(stamp == 171), 277-2*(stamp == 171))
            else:
                stamp = credit  # Reconstructed on earlier copies, no registered mark.
            if previous is None:
                estimate = -1
            else:
                gap = stamp-previous
                assert 2 <= gap <= 6
                estimate += (gap+2)//3
                totals["gaps"] += 1
            assert estimate == b
            previous = stamp
        elif (u, i) in fixed:
            assert fixed[u, i] == arrival
            totals["shared"] += 1
        # Include the third payee and the issues past 35's original window.
        fixed[u, i] = arrival
    if shift7 is not None:
        pos, change = shift7
        fixed[7, pos] += change
    if solve:
        net = C["graph"](row, roster, early, fixed=fixed, scale=768)
        assert C["solve"](net, 2688, 3456, True)
        totals["deliveries"] += len(net[0])-row["loss"]
    return fixed


def check():
    old = R["load"](HERE.parent / "books.json.gz", R["T"]["DIGEST"])
    p, q = old.values()
    roster = p["roster"]
    data = purchases()
    assert set(data) == set(old) and roster == q["roster"]
    print(forecast(data))
    rows = [(0, p["arms"]["late-full"]), (1, p["arms"]["early-full"])]
    for batch in (R["load"](HERE / "replies.json.gz", R["DIGEST"]),
                  R["load"](HERE / "middle.json.gz", R["MIDDLE"]), F["capture"]()):
        a, b = batch.values()
        assert a == b
        rows.extend((int(k[0]), r) for k, r in a.get("arms", a).items())
    fresh = [(int(k[0]), r) for k, r in next(iter(data.values())).items()]
    for batch, expected in ((rows, (54, 2482662, 7452, 4102, 4048, 432)),
                            (fresh, (8, 301536, 1104, 608, 600, 124))):
        totals = Counter()
        for e, row in batch:
            compare(row, roster, e, totals)
        result = (len(batch), totals["deliveries"], totals["shared"],
                  totals["marks"], totals["gaps"], totals["miss"])
        assert result == expected
        print(result, flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
