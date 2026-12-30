"""The enrolled buyers and observers on the two already surveyed screens."""

import gzip
import json
from collections import deque
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def panel(level):
    row = load(SOURCE / "late.json.gz")[str(level)]
    chart = {int(h): doors for h, doors in row["chart"].items()}
    deposit = row["target"]
    donors = row["standardSources"][:2]
    depth = {deposit: 0}
    queue = deque([deposit])
    while queue:
        h = queue.popleft()
        for v in chart[h][0]:
            if v in chart and v not in depth:
                depth[v] = depth[h] + 1
                queue.append(v)
    sites = [*donors, deposit]
    for k in (2, 6):
        shell = [h for h in chart if h not in donors and depth[h] == k]
        sites.extend((min(shell), max(shell)))
    assert len(set(sites)) == 7 and len(depth) == len(chart)
    return row, chart, sites


def archive(path, body, record):
    raw = json.dumps(body, sort_keys=True, separators=(",", ":")).encode()
    if record:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
