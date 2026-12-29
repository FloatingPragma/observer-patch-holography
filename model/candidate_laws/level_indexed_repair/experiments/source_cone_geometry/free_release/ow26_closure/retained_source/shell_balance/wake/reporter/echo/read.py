"""Read 16's moving signal and 20's local response, including the prepaid controls."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FC = run_path(str(HERE / "forecast.py"))
WAKE = FC["WAKE"]


def load(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def tickets(shots, roster):
    sent, received = Counter(), Counter()
    for shot in shots:
        assert shot["loss"] == 0
        for site, tape in shot["words"].items():
            home = int(site)
            for word in bytes.fromhex(tape):
                j = word % 8
                if j < 3:
                    sent[home, roster[site]["doors"][j], word >> 3] += 1
                else:
                    assert j < 6
                    received[roster[site]["incoming"][j - 3], home, word >> 3] += 1
    assert sent == received
    directions = Counter()
    for (u, v, _), count in sent.items():
        directions[u, v] += count
    return directions


def check():
    staged, batch, marked = [
        load(f"{name}.json.gz") for name in ("books", "batch", "marked")
    ]
    report = load("../books.json.gz")
    (_, b, c) = report["homes"]
    _, depth = WAKE["inputs"]()
    (score, step, w, _), eligible = FC["forecast"]()
    assert (score, step, w, eligible) == (-8, 6, 16, 53)
    tally = Counter()
    for donor, controls in staged["rows"].items():
        formed = report["rows"][donor]["turned"]["formation"]
        source = WAKE["FLIGHT"](int(donor), formed, report["roster"], [])[-1][1]
        for arm, row in controls.items():
            assert row["source"] == source
            if arm == "report":
                assert row["exposure"] == report["rows"][donor]["turned"]["reply"]
                assert row["runs"] == controls["matched"]["runs"]
            reads_b = (source == b and arm in ("report", "matched")) or (
                source == c and arm == "crossed"
            )
            shots = row["runs"]
            st = tickets(shots, staged["roster"])
            assert all(min(depth.get(u, 7), depth.get(v, 7)) >= 2 for u, v in st)
            clock_words = [
                z for s in shots for z in bytes.fromhex(s["words"].get("16", ""))
            ]
            first = next(j for j, z in enumerate(clock_words) if z % 8 >= 3)
            assert first == (2 if reads_b else 5)
            edges = WAKE["FLIGHT"](w, shots[-1], staged["roster"], [])
            payer, mark = next((u, z) for u, v, z in edges if v == w)
            assert edges[0][1] == payer == (113 if reads_b else 23) and mark == 16
            quoted = [WAKE["quote"](row["prices"], h, staged["roster"]) for h in (b, c)]
            assert quoted == ([1, 2] if source == b else [2, 1])
            for data, tagged in ((batch, False), (marked, True)):
                bulk = data["rows"][donor][arm]
                assert tickets(bulk["runs"], data["roster"]) == st
                assert [
                    WAKE["quote"](bulk["prices"], h, data["roster"]) for h in (b, c)
                ] == quoted
                assert bulk["clock"] == row["clock"] == [0, 2]
                words = bulk["runs"][0]["words"]
                assert [v % 8 for v in bytes.fromhex(words["16"])] == [
                    0,
                    1,
                    2,
                    0,
                    1,
                    3,
                    2,
                    4,
                    0,
                ]
                credit, issue = bytes.fromhex(words["20"])
                assert (
                    credit % 8 >= 3
                    and data["roster"]["20"]["incoming"][credit % 8 - 3] == 23
                )
                assert issue % 8 < 3 and data["roster"]["20"]["doors"][issue % 8] == (
                    23 if reads_b else 115
                )
                assert credit >> 3 == issue >> 3 == (16 if tagged else 0)
            tally[arm, source == b, reads_b] += 1
    assert len(staged["rows"]) == 8
    print(
        "Receiver 16 distinguishes all eight sources on the staged echo. Its prepaid local words tie."
    )
    print(
        "Receiver 20 decides all eight from its issue after one marked prepaid science receipt. Crossing the report reverses all eight."
    )
    print(dict(tally))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
