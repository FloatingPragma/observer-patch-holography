"""Use the past count of one payer to correct two readers' marks, across all forks."""
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "common.py"))
R = C["R"]
SECOND = "dd7badc14697d715bea14746b2b2350eec535a67e7ca5819ba469d9ba8e5dc79"


def capture():
    return R["load"](HERE / "second.json.gz", SECOND)


def reports(data):
    prior = R["load"](HERE / "middle.json.gz", R["MIDDLE"])
    assert set(prior) == set(data) and len(data) == 2
    count = 0
    for name, rows in data.items():
        initial, middle, final = {}, {}, {}
        for e, x, y, z in product((0, 1), repeat=4):
            row = rows[f"{e}/{x}/{y}/{z}"]
            old = prior[name]["arms"][f"{e}/33/{x}/{y}"]
            limits1 = row["limits"][0]["33"]
            for j, stop in enumerate(row["limits"]):
                books = {u: row["books"][u][:n] for u, n in stop.items()}
                viewer, payer = books["0"], books["33"]
                last = viewer[-1]
                assert last["kind"] == "credit" and last["peer"] == payer[0]["owner"]
                assert last["contact"][1:] == [1, 51+e+j]
                assert last["clock"]["credit"] == 184+e+3*j
                mark = (134, 136+y, 139+y)[j]
                assert last["latestForeignCredit"] == payer[-1]["clock"]["credit"] == mark
                reply = next(rec for rec in reversed(payer) if rec.get("peer") == viewer[0]["owner"])
                assert reply["kind"] == "debit" and reply["contact"] == last["contact"]
                assert reply["clock"]["credit"] == mark
                # No later purchase may be visible in these prefixes.
                if j == 0:
                    assert initial.setdefault(e, books) == books
                elif j == 1:
                    assert middle.setdefault((e, y), books) == books
                    assert payer == old["journal"]
                else:
                    assert final.setdefault((e, y), books) == books
                    assert [t["kind"] for t in payer[-6:]] == ["credit"]*3+["debit"]*3
                    assert [t["gateway"] for t in payer[-6:-3]] == [1, 0, 7]
                    assert all(t["latestForeignCredit"] == 187+e for t in payer[-6:-3])
                    # Follow 54's door-zero ordinal 35 even across the edge.
                    via54 = [a for a in payer[limits1:] if a["kind"] == "credit"
                             and a["gateway"] == 7]
                    assert [a["contact"][1:] for a in via54] == ([[0, 35], [0, 36]] if y else [[0, 35]])
                    assert via54[0]["clock"]["credit"] == (137 if y else 139)
                    assert via54[-1]["clock"]["credit"] == mark
                    count += 1
    assert count == 32
    return count


def phase(words, early, sign=1):
    # Dates in 1/1024 units. Only count earlier deliveries before this intake.
    for u, start, first, count, j0 in (
            (16, 3+early, -4, 87, 0), (7, 4, 6, 73, -1),
            (33, 5+early, 11, 86, 0), (35, 3, 11, 73, -2)):
        w = bytes.fromhex(words[str(u)])
        i = start
        for j in range(j0, j0+count):
            assert w[i] == 3
            change = 0
            if u in (33, 35):
                change = sign*(2*w[:i].count(4)-int(u == 35))
            n = 0
            while w[i] >= 3:
                yield (u, i), (24*j+first+2*n)*512+change
                i += 1
                n += 1
            assert 1 <= n <= 3 and sorted(w[i:i+3]) == [0, 1, 2]
            i += 3


def verify(row, roster, early, sign=1):
    fixed = dict(phase(row["words"], early, sign))
    net = C["graph"](row, roster, early, fixed=fixed, scale=512)
    # Other links take 2. The flight to 33 from 16 and back takes 4.
    assert C["solve"](net, 2048, 2048, True) == (sign == 1)
    if sign == 1:
        assert C["solve"](net, 1792, 2304, True)
    return len(fixed), len(net[0])-row["loss"]


def check():
    old = R["load"](HERE.parent / "books.json.gz", R["T"]["DIGEST"])
    p, q = old.values()
    roster = p["roster"]
    assert roster == q["roster"] and roster["35"][1][1] == roster["33"][1][1] == 52
    data = capture()
    n = reports(data)
    rows = []
    for early in (0, 1):
        label = "early-full" if early else "late-full"
        row = p["arms"][label]
        assert row["words"] == q["arms"][label]["words"]
        for sign in (0, -1):
            verify(row, roster, early, sign)
        rows.append((early, row))
    for batch in (R["load"](HERE / "replies.json.gz", R["DIGEST"]),
                  R["load"](HERE / "middle.json.gz", R["MIDDLE"]), data):
        a, b = batch.values()
        assert a == b
        rows.extend((int(key[0]), row) for key, row in a.get("arms", a).items())
    dated = deliveries = 0
    for early, row in rows:
        dates, working = verify(row, roster, early)
        dated += dates
        deliveries += working
    return n, len(rows), dated, deliveries


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
