"""Acquire complete signed books in the two mountings, including controls."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[2] / "experiments/collective_current/flight_clocks"
                   / "contact_clocks/widths/wire/acquire.py"))
M = run_path(str(HERE / "design.py"))


def mount(level, reverse):
    a = LAB["prepare"](level=level, seed=31000, placement=1, stock=1)
    near = {u: a.near[u].tolist() for u in range(a.sink) if a.active[u]}
    graph = {u: set(row) - {a.sink} for u, row in near.items()}
    arrows = M["orientation"](graph, reverse)
    count = M["target"](graph, a.sources)
    for u, row in near.items():
        first, order = M["rotation"](row, a.sink, arrows[u])
        a.priority[u, :len(order)] = order
        a.hand[u] = first
        a.stock[u] = M["funding"](u, len(order), count)
    cut = min(u for u, adj in graph.items() if not u % 2 and len(adj) == 2)
    assert near[cut][(int(a.hand[cut]) + 2) % 3] != a.sink
    return a, count, cut


def capture(level, reverse):
    a, count, cut = mount(level, reverse)
    print(level, reverse, count, cut, int(a.stock.sum()), flush=True)
    records = []
    plans = [(0, False), (31, False)]
    plans.extend((31 ^ (1 << j), False) for j in range(5))
    for mask, less in plans + [(31, True)]:
        a.mask[a.sources] = [mask & (1 << j) for j in range(5)]
        if less:
            a.stock[cut] -= 1
        bank, sites = LAB["settle"](a)
        if not records:
            layout = {key: pair[:2] for key, pair in sites.items()}
        assert layout == {key: pair[:2] for key, pair in sites.items()}
        records.append([mask, less, bank.fingerprint(), {k: v[2] for k, v in sites.items()}])
    return [level, reverse, a.sink, a.sources, layout, records]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    assert LAB["VERSION"] == "level_indexed_repair/0.1"
    result = [capture(n, rev) for n in (0, 1) for rev in (False, True)]
    raw = json.dumps(result, separators=(",", ":"), sort_keys=True).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:]:
        with file.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(file.read_bytes())
    print(len(raw), file.stat().st_size, sha256(raw).hexdigest())
