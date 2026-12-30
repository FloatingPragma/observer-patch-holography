"""Recover the Y clock and every challenged X response from signed local books."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ORIGINAL = run_path(str(HERE.parent / "read.py"))
X, Y, MOTOR = 32676889, 32676876, 32676879
INLETS = {2: 32670726, 4: 32670748}
STEM, RELAY = 32670725, 32676866


def load(path):
    with gzip.open(path, "rt") as f:
        return json.load(f)


def read():
    records = load(HERE / "books.json.gz")
    source = load(HERE.parent / "books.json.gz")
    work = load(HERE.parents[1] / "books.json.gz")
    vote = ORIGINAL["VOTE"]["local_answer"]
    counts = Counter()
    dates = (0, 1, 2, 4, 7)
    assert set(records) == {f"{s}/{p}" for s in (-1, 1) for p in (3, 5)}
    for key, data in records.items():
        sense, plate = map(int, key.split("/"))
        earlier = source[f"{sense}/1"]
        cut = earlier["rows"][f"{plate}/{plate}"]["books"]
        assert Y not in ORIGINAL["path_and_doors"](sense) and str(Y) not in cut
        assert all(Y not in branch for paths in [earlier["src"], *earlier["gates"]] for branch in paths)
        assert data["first"] == earlier["first"]
        for u in (data["first"], X):
            assert data["capture"][str(u)] == cut[str(u)]
            credits = [w for w in bytes.fromhex(cut[str(u)]) if w % 8 >= 3]
            (receipt,) = credits
            assert receipt // 8 == plate and vote(receipt) == 1

        assert set(data["prices"]) == {"0/0", "1/0", "1/1", "2/1"}
        for k, stages in data["prices"].items():
            bid, parked = map(int, k.split("/"))
            reference = work[f"{sense}/flight"]["rows"]["A" if parked else "optical"][f"1/{bid}"]
            for ws in stages:
                ORIGINAL["scatter"](earlier["chart"], ws)
            assert ORIGINAL["projection"](stages) == reference
            assert ("32674305" in stages[4]) == (bid >= 1 + parked)

        chart = data["charts"]
        for u, (doors, slots) in chart.items():
            assert doors == list(ORIGINAL["GRID"]["peers"](int(u)))
            assert [v for v in slots if v is not None] == ORIGINAL["GRID"]["inbound"](int(u))
        taps = chart[str(MOTOR)][0]
        assert Y in taps and X not in taps
        assert set(data["groups"]) == {"caught", "parked", "reloaded"}
        for kind, result in data["groups"].items():
            assert len(result["ticks"]) == max(dates)
            yprefix = []
            for pages, retired in result["ticks"]:
                flows = ORIGINAL["scatter"](chart, pages)
                assert flows == {(MOTOR, v): [0] for v in taps}
                assert retired == {str(v): 1 for v in taps}
                motor = [w % 8 for w in bytes.fromhex(pages[str(MOTOR)])]
                assert sorted(motor) == [0, 1, 2] and (motor[1]-motor[0]) % 3 == (motor[2]-motor[1]) % 3 == 1
                (tick,) = bytes.fromhex(pages[str(Y)])
                assert tick == 3 + chart[str(Y)][1].index(MOTOR)
                yprefix.append(tick)
            assert set(result["trials"]) == {str(n) for n in dates}
            for n in dates:
                probes = result["trials"][str(n)]
                assert set(probes) == {"2", "4"}
                for mark in INLETS:
                    pages = probes[str(mark)]
                    flows = ORIGINAL["scatter"](chart, pages)
                    route = [INLETS[mark], STEM, RELAY, X]
                    calibrated = {(u,v): [mark] for u,v in zip(route, route[1:])}
                    if kind == "parked":
                        assert flows == calibrated and str(Y) not in pages
                        counts[kind, "stopped"] += 1
                    else:
                        calibrated[X,Y] = [plate | mark]
                        assert flows == calibrated
                        (reply,) = bytes.fromhex(pages[str(Y)])
                        assert reply % 8 == 3 + chart[str(Y)][1].index(X)
                        assert vote(reply) == int(plate & mark != 0)
                        # Only locally received payments date this particular challenge.
                        word = bytes(yprefix[:n]) + bytes([reply])
                        assert len(word) == n + 1
                        assert all(entry != reply for entry in word[:-1])
                        counts[kind, vote(reply)] += 1
        assert data["groups"]["caught"] == data["groups"]["reloaded"]
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    counts = read()
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "caught-polarization-delay" and deck["rows"] == ["OW-03", "OW-29"]
    captured = [counts["caught", v] for v in (1, 0)]
    assert [v["value"] for v in deck["frames"][1]["values"]] == list(map(str, [sum(captured), *captured]))
    for i, measured in enumerate((counts["parked","stopped"], sum(counts["reloaded",v] for v in (1,0)))):
        assert deck["frames"][2]["values"][i]["value"] == f"{measured} / {sum(captured)}"
    assert all((HERE / frame["evidence"]).is_file() for frame in deck["frames"])
    print("Retained-challenge outcomes on both physically matched collars:", counts)
