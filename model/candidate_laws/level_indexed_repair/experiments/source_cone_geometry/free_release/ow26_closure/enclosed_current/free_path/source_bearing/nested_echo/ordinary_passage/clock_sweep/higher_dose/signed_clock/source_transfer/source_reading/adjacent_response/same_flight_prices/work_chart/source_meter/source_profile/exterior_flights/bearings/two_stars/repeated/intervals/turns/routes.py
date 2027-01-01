"""Select every short or long excursion that departs and arrives by the same pair."""
from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TRAIN = run_path(str(HERE.parents[1] / "read.py"))
R = TRAIN["R"]
RAW = R["load"](HERE.parents[1] / "books.json.gz")
ROSTER = {int(k): v for k, v in RAW["roster"].items()}
SINK = R["OLD"]["P"]["PRIOR"]["input_opening"]()[3]


def paths(key):
    for index, shot in enumerate(RAW["pairs"][key]["train"]["shots"]):
        source = 7 if index % 2 == 0 else 20
        assert shot["grant"][0] == source
        path, _ = R["route"](source, shot["books"], ROSTER, SINK)
        for local, peer in ((7, 16), (16, 7)):
            visits = [j for j, u in enumerate(path) if u == local]
            for a, b in zip(visits, visits[1:]):
                if path[a+1] != peer or path[b-1] != peer:
                    continue
                walk = path[a:b+1]
                links = Counter(zip(walk, walk[1:]))
                assert all(links[v, u] == n for (u, v), n in links.items())
                yield index//2+1, source, a, walk


def targets(key):
    return {u for _, _, _, path in paths(key) for u in path}
