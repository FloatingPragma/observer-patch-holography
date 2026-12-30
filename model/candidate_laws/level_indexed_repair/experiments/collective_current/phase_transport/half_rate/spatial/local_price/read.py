"""Forecast all local work prices from complete intakes and verify the held purchases."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import json
import gzip

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE.parent / "positions.py"))
OLD = run_path(str(HERE.parents[1] / "read.py"))
NEAR = OLD["READ"]["near"]


def load(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def forecast(home, offset, desc, row, start, n):
    # The same sparse physical labels need not index the two collar arrays alike.
    u = start
    stock = 2 + sum(int(t[1]) == u for t in row["early"]) - sum(int(t[0]) == u for t in row["early"])
    assert stock >= 1
    raw = bytes.fromhex(row["books"][str(u)])
    sides = bytes(k % 8 for k in raw).hex()
    tape = OLD["READ"]["decode"](home, offset, desc, sides)
    group, rows = [], []
    for pos, op in enumerate(tape):
        if op < 3:
            if 3 in group:
                assert group.count(3) == 1 and group.count(4) <= 1
                bit = int(4 in group)
                # The following issue attests that the whole intake has closed.
                rows.append((pos, bit, max(0, 13-stock)))
                if len(rows) == n:
                    break
            group.clear()
            stock -= 1
        else:
            stock += 1
            group.append(op)
        assert stock >= 1
    assert len(rows) == n
    return rows


def pay(offer, disc, h):
    codes, pages = offer
    assert len(codes) == 12 and set(codes) == {0, 8} and codes == sorted(codes)
    source = str(disc.sparse(h))
    votes = bytes.fromhex(pages[source])
    assert len(votes) == 12 and all(word%8 == (votes[0]%8+i)%3 for i, word in enumerate(votes))
    neighbours = NEAR(h)
    assert set(pages) == {source, *(str(disc.sparse(v)) for v in neighbours)}
    for k, peer in enumerate(neighbours):
        paid = [w//8 for w in votes if w%8 == k]
        receive = bytes.fromhex(pages[str(disc.sparse(peer))])
        assert len(paid) == len(receive) == 4
        assert paid == [w//8 for w in receive]
        assert all(w%8 == 3+sorted(NEAR(peer)).index(h) for w in receive)
    return codes.count(8)


def check():
    archive, physical = load(HERE.parent / "books.json.gz"), load(HERE / "books.json.gz")
    counts, done = Counter(), 0
    priced = {}
    for setup, rows in archive.items():
        level, rot, desc, reverse = map(int, setup.split("/"))
        disc, xy, offset, orbits, _, _ = S["layout"](level, rot)
        n = 3 if level == 202 else 2
        for key, row in rows.items():
            held = level == 202 and rot == desc == 0 and key in physical[str(reverse)]
            if held:
                actual = physical[str(reverse)][key]
                assert actual["early"] == row["early"]
            for orbit in orbits:
                h, origin = orbit[0], str(disc.sparse(orbit[0]))
                # The reader is on an even stripe, with one resident plus its
                # row-zero prebudget. These are inputs of the original opening.
                assert xy[h][1] == 0 and disc.distance[h] % 2 == 0
                assert S["RIG"]["TABLE"][0][0][1] == 1
                samples = forecast(h, offset[h], desc, row, int(origin), n)
                for t, (pos, bit, bill) in enumerate(samples):
                    assert bill == 11-bit
                    counts[level,bill] += 1
                    if held:
                        assert actual["words"][origin] == row["books"][origin]
                        cut, offer, bonus = actual["cuts"][origin][t]
                        assert cut == pos
                        assert pay(offer, disc, h) == bill
                        assert pay(bonus, disc, h) == bill-1 and offer[1] == bonus[1]
                        priced[reverse, key, origin, t] = bill
                        done += 1
    assert done == len(priced) == 54
    assert counts == {(202, 10):792, (202, 11):504, (5, 10):540, (5, 11):324}
    names = ("65266", "65180", "64128")
    answers = {}
    for key in ("0/0/0", "4/0/4", "off/off/off"):
        for reverse in (0, 1):
            table = [[priced[reverse, key, u, t] for t in range(3)] for u in names]
            if reverse:
                assert table == answers[key]
            else:
                answers[key] = table
    return counts, done, answers


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    counts, done, answers = check()
    print("Forecasts:",dict(counts),"physical comparisons:",done,"matched +1 controls:",done)
    print("Three local bills per observer:",answers)

    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "three-spatial-work-amplitudes" and deck["rows"] == ["OW-03", "OW-30"]
    assert all((HERE / f["evidence"]).is_file() for f in deck["frames"])
    values = [[v["value"] for v in f["values"]] for f in deck["frames"]]
    uniform, alternate = answers["0/0/0"], answers["4/0/4"]
    as_text = lambda seq: ", ".join(str(k) for k in seq)
    assert values[0] == ["12", as_text(uniform[1]), as_text(alternate[0])]
    assert values[1] == [str(done), str(done), str(sum(counts.values()))]
    def second(bills):
        a, b, c = (21-2*p for p in bills)
        return str(a-2*b+c).replace("-", "−")
    assert values[2] == [second(uniform[1]), second([s[1] for s in uniform]), second([s[1] for s in alternate])]
