"""Recover intervening ticks without service order and check two exact sampling controls."""

from collections import Counter
from pathlib import Path
from runpy import run_path
import json
import gzip

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def read(level, descending, rows, prior):
    disc, _, offset = OLD["LAB"]["LAB"]["chart"](level, 0)
    orbit, roster = OLD["LAB"]["layout"](level, 0)
    h = roster[orbit[0]][0]
    near = OLD["READ"]["near"]
    receiver = str(disc.sparse(h))
    neighbours = [near(h)[(j - offset[h]) % 3] for j in range(3)]
    primary, reporter, secondary = (disc.sparse(v) for v in neighbours)
    assert primary not in orbit and secondary not in orbit and reporter in orbit
    local = {}
    spans, samples = {}, {}
    n = 3 if level == 202 else 2
    for arm, row in rows.items():
        assert row["early"] == prior[arm]["early"] and row["total"] == prior[arm]["total"]
        for u in (receiver, str(primary)):
            assert row["books"][u] == prior[arm]["books"][u]
        local[arm] = {}
        for u in (h, *neighbours):
            raw = row["books"][str(disc.sparse(u))]
            sides = bytes(w % 8 for w in bytes.fromhex(raw)).hex()
            local[arm][u] = tuple(OLD["READ"]["decode"](u, offset[u], descending, sides))
        tape = local[arm][h]
        for side, v in enumerate(neighbours):
            back = (near(v).index(h) + offset[v]) % 3
            source = local[arm][v]
            assert source.count(back) == tape.count(3 + side) > 0
            assert source.count(back + 3) == tape.count(side) > 0
            src_mark = bytes.fromhex(row["books"][str(disc.sparse(v))])
            rec_mark = bytes.fromhex(row["books"][receiver])
            assert [x >> 3 for x, t in zip(src_mark, source) if t == back] == [
                x >> 3 for x, t in zip(rec_mark, tape) if t == 3 + side]
            assert [x >> 3 for x, t in zip(src_mark, source) if t == back + 3] == [
                x >> 3 for x, t in zip(rec_mark, tape) if t == side]
        series = []
        # A following issue must close the group. Neither the native slot order
        # within a group nor a counter shared by different observers is used.
        for j, group in enumerate(OLD["READ"]["groups"](tape)):
            clock = j % 2 * 2
            if group.count(str(clock)) != 1 or str(2 - clock) in group:
                break
            predicted = {"blank": int(j % 2 == 0), "both": j % 2,
                         "first": (j // 2) % 2, "opposite": 1 - (j // 2) % 2}[arm]
            phase = int("1" in group)
            if phase != predicted:
                break
            series.append(phase)
        spans[arm] = len(series)
        assert spans[arm] >= 2*n
        samples[arm] = tuple(series[:2*n])

    for side in (0, 2):
        v = neighbours[side]
        back = (near(v).index(h) + offset[v]) % 3
        for arm, sites in local.items():
            book = sites[v]
            end = [i for i, word in enumerate(book) if word == back][n-1] + 1
            assert book[:end] == local["blank"][v][:end]
            key = str(disc.sparse(v))
            assert rows[arm]["books"][key][:2*end] == rows["blank"]["books"][key][:2*end]
    assert {k: s[:2] for k, s in samples.items()} == {
        "blank": (1, 0), "both": (0, 1), "first": (0, 0), "opposite": (1, 1)
    }
    assert len({b[0] for b in samples.values()}) == 2
    assert len({b[:2] for b in samples.values()}) == 4
    return samples, spans


def aliases():
    # Integer samples of sine/cosine at multiples of pi/2; no fitted phases.
    C, S = (1, 0, -1, 0), (0, 1, 0, -1)
    low = [C[j] + S[j] for j in range(4)]
    high = [C[3*j%4] - S[3*j%4] for j in range(4)]
    assert low == high == [1, 1, -1, -1]
    return low


def check():
    new, old = load(HERE / "books.json.gz"), load(HERE.parent / "books.json.gz")
    assert set(new) == {k for k in old if k.split("/")[1] == "0"}
    lengths, by_level = {}, Counter()
    for label, rows in new.items():
        level, _, desc, _ = map(int, label.split("/"))
        samples, spans = read(level, desc, rows, old[label])
        lengths.setdefault(level, []).extend(spans.values())
        by_level[level] += sum(len(s) for s in samples.values())
        matched = tuple(a-b for a,b in zip(samples["opposite"], samples["first"]))
        assert matched == tuple(aliases()[j%4] for j in range(len(matched)))
    return {l: (min(rows), max(rows)) for l, rows in lengths.items()}, by_level


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    bounds, totals = check()
    print("Confirmed clock-tagged bits by level:", dict(totals))
    print("Full initial matching groups (before first mismatch or incomplete group):", bounds)

    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "interleaved-orbit-clocks" and deck["rows"] == ["OW-03", "OW-30"]
    assert all((HERE / f["evidence"]).is_file() for f in deck["frames"])
    values = [[v["value"] for v in f["values"]] for f in deck["frames"]]
    assert values[0] == ["65157", "65171", str(sum(totals.values()))]
    assert values[1] == ["2", "4", "00 / 11"]
    assert values[2] == [", ".join(str(v).replace("-", "−") for v in aliases()), "1 and 3"]
