"""Follow bilateral tickets to the first fixed receiver without consulting routing settings."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def follow(sample, doors, source, meters, cell_index):
    books = {int(u): bytes.fromhex(words) for u, words in sample.items()}
    used = Counter()
    counts = Counter()
    credits = Counter()
    path = [source]
    visits = []
    while path[-1] not in meters:
        u = path[-1]
        if u in cell_index and (not visits or visits[-1] != cell_index[u]):
            visits.append(cell_index[u])
        word = books[u][used[u]]
        op, tag = word % 8, word // 8
        assert op < 3 and tag == 0
        used[u] += 1
        v = doors[u][op]
        incoming = books[v][used[v]]
        assert 3 <= incoming % 8 <= 5 and incoming // 8 == tag
        assert sorted(doors[v])[incoming % 8 - 3] == u
        used[v] += 1
        counts[u, v] += 1
        credits[v] += 1
        path.append(v)
    assert all(used[u] == len(book) for u, book in books.items())
    assert sum(credits[m] for m in meters) == 1
    return dict(
        output=meters.index(path[-1]),
        receiver=path[-1],
        credit=credits[path[-1]],
        lastTicket=[
            path[-2],
            doors[path[-2]].index(path[-1]),
            counts[path[-2], path[-1]],
        ],
        payments=len(path) - 1,
        cells=visits,
    )


def measure():
    records = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    ports = {int(u): v for u, v in records["doors"].items()}
    cells = {u: i for i, c in enumerate(records["cells"]) for u in c}
    modes = {}
    for trial, sample in records["trials"].items():
        mode, index = trial.split("/")
        inp = int(index)
        reading = follow(
            sample, ports, records["sources"][inp], records["meters"], cells
        )
        modes.setdefault(mode, [None] * 3)[inp] = reading
    rows = {}
    for mode, readings in modes.items():
        outputs = [r["output"] for r in readings]
        if mode.startswith("partial"):
            assert len(set(outputs)) < 3
        else:
            for q, r in enumerate(readings):
                pos = q
                traversed = []
                for j, k in enumerate(map(int, mode)):
                    lower = j % 2
                    if pos in (lower, lower + 1):
                        traversed.append(j)
                        if k:
                            pos = 2 * lower + 1 - pos
                assert pos == r["output"] and traversed == r["cells"]
        rows[mode] = dict(outputs=outputs, readings=readings)
    assert rows["1100"]["outputs"] == [2, 0, 1] and rows["0110"]["outputs"] == [1, 2, 0]
    for m in ("1010", "0101"):
        assert rows[m]["outputs"] == [0, 1, 2]
    return dict(sources=records["sources"], meters=records["meters"], modes=rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    a = parser.parse_args()
    result = measure()
    payload = json.dumps(result, indent=2) + "\n"
    target = HERE / "readings.json"
    if a.record:
        target.write_text(payload)
    else:
        assert target.read_text() == payload
    for k in (
        "0000",
        "1000",
        "0100",
        "1100",
        "0110",
        "1010",
        "0101",
        "1111",
        "partial-0-0",
    ):
        r = result["modes"][k]
        print(k, r["outputs"], [x["payments"] for x in r["readings"]])
    print(result["sources"], result["meters"])
