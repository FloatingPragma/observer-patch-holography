"""Mount a trap-side detector on each existing preparation and settle freely."""

from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
W = LAB["W"]
OUT = HERE / "side.json.gz"
GUIDES = {2: [1994, 1999, 1992, 2033, 1936], 3: [2037, 2038, 2035, 1940, 1943, 1938]}


def mount(lane, n, order, distance):
    line = [u ^ lane for u in GUIDES[n]]
    y, relay = line[:2]
    stop = W.chart(relay)[(W.chart(relay).index(y)+1) % 3]
    assert stop not in line

    def prepare(original, sites):
        watched = set(sites) | set(line) | {stop}
        mesh = W.native_map(watched)
        pos = {u: 2 * mesh.names.index(u//2) + u % 2 for u in watched}
        stock, hand, priority = mesh.stock.copy(), mesh.hand.copy(), mesh.priority.copy()
        for u, i in sites.items():
            stock[pos[u]] = original.a.stock[i]
            hand[pos[u]] = original.a.hand[i]
        for u in [*line, stop]:
            assert u not in sites or not original.a.stock[sites[u]]
            assert mesh.active[pos[u]]
            stock[pos[u]] = int(u != y and u != stop)
        for u, v in zip(line[1:], line):
            hand[pos[u]] = W.chart(u).index(v)
        hand[pos[y]] = W.chart(y).index(relay)
        if order:
            for i in pos.values():
                working = [int(j) for j in priority[i] if j >= 0]
                priority[i] = [*reversed(working), *([-1]*(3-len(working)))]
        for u in line:
            assert all(i != mesh.sink for i in mesh.near[pos[u]])
        bank = W.Settlement(replace(mesh, hand=hand, stock=stock, priority=priority))
        return bank, pos, line[distance] if distance else None

    return prepare


def acquire():
    old = json.loads(gzip.decompress((LAB["ROUND"] / "books.json.gz").read_bytes()))
    for name in LAB["ARCHIVES"].values():
        for key in json.loads(gzip.decompress((HERE / name).read_bytes())):
            lane, length, _, _, order = key.split("/")
            n = int(length)
            settings = {}
            for distance in (0, n, n+2):
                meter = mount(int(lane), n, int(order), distance)
                rows = {}
                for trigger in LAB["TRIGGERS"]:
                    args = key, old[key], trigger
                    row, bank = LAB["run"](*args, False, meter)
                    again, back = LAB["run"](*args, True, meter)
                    assert row == again
                    LAB["audit"](bank, back)
                    rows[trigger] = row
                settings[distance] = rows
            yield key, settings


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. Omit --record to verify.")
    raw = json.dumps(dict(acquire()), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with OUT.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(OUT.read_bytes()) == raw
    print(sha256(raw).hexdigest(), len(raw), OUT.stat().st_size)
