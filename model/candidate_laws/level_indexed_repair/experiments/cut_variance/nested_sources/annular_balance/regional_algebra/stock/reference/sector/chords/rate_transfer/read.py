"""Derive endpoint rates using only training receipts and score the withheld experiment."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STOCK = HERE.parents[3]
CUT = next(p for p in HERE.parents if p.name == "cut_variance")


def pair(r, way, arm, rows, sites, unpack):
    sign = 1 if way == 0 else -1
    path = r["path"][::sign]
    clocks = r["clockPayers"][::sign]
    full = path + path[-2::-1]
    n = len(path) - 1
    both = {}
    for mode, row in rows.items():
        books, receipts = unpack(row["words"], arm["starts"], sites)
        last = 0
        signal = []
        for u, v in zip(full, full[1:]):
            out = next(
                e
                for e in books[u]
                if e["kind"] == "out" and e["payee"] == v and e["page"] > last
            )
            got = receipts[out["ticket"]]
            signal.append((out, got))
            last = got["page"]
        assert [list(out["ticket"]) for out, _ in signal] == row["tags"]
        stamps = [signal[0][0], signal[n - 1][1], signal[n][0], signal[-1][1]]
        raw = []
        marks = []
        for h, payer, start, end in (
            (path[0], clocks[0], stamps[0], stamps[3]),
            (path[-1], clocks[1], stamps[1], stamps[2]),
        ):
            word = [
                e
                for e in books[h]
                if start["page"] < e["page"] <= end["page"] and e["kind"] == "in"
            ]
            raw.append(end["credit"] - start["credit"])
            marks.append(sum(e["payer"] == payer for e in word))
            assert len(word) == raw[-1]
            assert sum(e["kind"] == "out" for e in books[payer]) == 3 * sum(
                e["kind"] == "in" and e["payer"] == payer for e in books[h]
            )
        assert mode != "immediate" or marks[1] == 0
        assert mode != "held" or marks[1] >= 5
        both[mode] = dict(
            stamps=[[e["page"], e["credit"]] for e in stamps], full=raw, marked=marks
        )
    assert rows["immediate"]["tags"] == rows["held"]["tags"]
    assert both["immediate"]["stamps"][:2] == both["held"]["stamps"][:2]
    dc, dm = [
        v - u for u, v in zip(both["immediate"]["marked"], both["held"]["marked"])
    ]
    assert dc > 0 and dm > 0
    return dict(trials=both, ratio=str(Fraction(dc, dm)), increase=[dc, dm])


def recorded(stage):
    radial = run_path(str(STOCK / "parity/ranging/read.py"))
    load = radial["load"]
    data = load(HERE / (stage + ".json.gz"))
    topo = load(HERE.parent / "books.json.gz")["routes"]
    sites = {
        int(h): s for h, s in load(CUT / "books-202-1500.json.gz")["sites"].items()
    }
    out = {}
    for h, arm in data.items():
        out[h] = {}
        for key, row in arm["windows"].items():
            if not key.endswith("/immediate"):
                continue
            name = key.rsplit("/", 1)[0]
            tag, way = name.rsplit("/", 1)
            out[h][name] = pair(
                topo[tag],
                int(way),
                arm,
                {"immediate": row, "held": arm["windows"][name + "/held"]},
                sites,
                radial["unpack"],
            )
    return out


def frozen(record=False):
    train = recorded("training")
    assert set(train) == {"9"} and len(train["9"]) == 6
    ratios = {}
    for r in (3, 4, 5):
        a = Fraction(train["9"][f"{r}/0-1/0"]["ratio"])
        b = Fraction(train["9"][f"{r}/1-2/0"]["ratio"])
        ratios[str(r)] = [str(q) for q in (1, 1 / a, 1 / (a * b))]
    path = HERE / "frozen.json"
    if record:
        path.write_text(json.dumps(ratios, indent=2, sort_keys=True) + "\n")
    assert json.loads(path.read_text()) == ratios
    # Independent numerical predictions, using an earlier programme's measured
    # marked credits without reading any new third-edge or other-source trial.
    older = run_path(str(STOCK / "parity/ranging/read.py"))["load"](
        HERE.parent / "readings.json.gz"
    )
    duration = {
        k.removesuffix("/0/fast"): w["callerTicker"] - w["turnaround"]
        for k, w in older["sources"]["9"].items()
        if k.endswith("/0/fast")
    }
    other = HERE / "prior-durations.json"
    if record:
        other.write_text(json.dumps(duration, indent=2, sort_keys=True) + "\n")
    assert duration == json.loads(other.read_text()) and len(duration) == 9
    return ratios, train


def score():
    ratios, train = frozen()
    test = recorded("withheld")
    assert sum(map(len, test.values())) == 48
    allrows = {h: dict(rows) for h, rows in test.items()}
    assert not set(train["9"]) & set(test["9"])
    allrows["9"].update(train["9"])
    topo = run_path(str(STOCK / "parity/ranging/read.py"))["load"](
        HERE.parent / "books.json.gz"
    )["routes"]
    lengths = {}
    rawset = {}
    misses = Counter()
    probes = Counter()
    side = Counter()
    for h in ("9", "4", "6"):
        for name, row in allrows[h].items():
            r, edge, way = name.split("/")
            i, j = map(int, edge.split("-"))
            if way == "1":
                i, j = j, i
            g1, g2 = (Fraction(ratios[r][k]) for k in (i, j))
            assert Fraction(row["ratio"]) == g1 / g2
            values = {}
            for mode, w in row["trials"].items():
                travel = Fraction(w["marked"][0]) / g1 - Fraction(w["marked"][1]) / g2
                full = Fraction(w["full"][0]) / g1 - Fraction(w["full"][1]) / g2
                values[mode] = [str(travel), str(full)]
                if h == "9" and i < j and mode == "immediate":
                    lengths[(r, edge)] = travel
                rawset.setdefault((r, edge), set()).add(full)
                if h != "9" or name not in train["9"]:
                    probes["withheldWindows"] += 1
                    misses["rawVersusMarked"] += full != travel
                    misses["afterRemovingMandatoryReply"] += full - 1 / g1 != travel
                    side[w["full"][0] - 1 - w["marked"][0]] += 1
                    assert w["full"][1] == w["marked"][1]
            assert values["immediate"] == values["held"]
            row["corrected"] = values
    for rows in allrows.values():
        for name, row in rows.items():
            r, edge, _ = name.split("/")
            cal = lengths[(r, edge)]
            assert all(Fraction(v[0]) == cal for v in row["corrected"].values())
            assert (
                cal
                == json.loads((HERE / "prior-durations.json").read_text())[
                    f"{r}/{edge}"
                ]
            )
            assert cal == len(topo[f"{r}/{edge}"]["path"]) - 1
    return dict(
        rates=ratios,
        sources=allrows,
        markedDurations={f"{r}/{pair}": str(t) for (r, pair), t in lengths.items()},
        fullDurations={
            f"{r}/{e}": sorted(map(str, ts)) for (r, e), ts in rawset.items()
        },
        heldoutCount=probes,
        clockDifferences=misses,
        additionalCallerSideReceipts=side,
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    cli.add_argument("--freeze", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    if args.freeze:
        print(frozen(args.record)[0])
    else:
        data = score()
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        file = HERE / "readings.json.gz"
        if args.record:
            file.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(file.read_bytes()) == raw
        print(
            data["rates"],
            data["markedDurations"],
            data["heldoutCount"],
            data["clockDifferences"],
        )
