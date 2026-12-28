"""Acquire native release, interrupted-guide and paid task records on two collars."""
import argparse
from collections import deque
from dataclasses import replace
import gzip
from itertools import pairwise
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from matter.neutral_pair.acquire import books, snapshot  # noqa: E402
from outlets.three_captures.acquire import mounting  # noqa: E402
from outlets.full.run import chart, drain  # noqa: E402
from continuation import reserve, advance_reserved  # noqa: E402
from engine import Settlement  # noqa: E402

ROUTE = (369, 374, 371, 380, 357, 358, 353, 304)
SCHEDULES = {f"mask{mask}": [tuple(i for i in range(3) if mask & (1 << i))]
             for mask in range(8)}
SCHEDULES.update(early=[(0,), (1,), (2,)], late=[(2,), (1,), (0,)])


def contact_distance(start, stop):
    seen = {start}
    queue = deque([(start, 0)])
    while queue:
        u, length = queue.popleft()
        if u == stop:
            return length
        for v in chart(u):
            if v not in seen and not drain(v // 2):
                seen.add(v)
                queue.append((v, length + 1))
    raise ValueError("Unreachable detector")


def stage(bank, group, locate, roster):
    grants = [locate(u) for u in group]
    before = snapshot(bank)
    child = reserve(bank, grants)
    advance_reserved(child, grants)
    assert child.settled and child.stock[child.a.sink] == 0
    return child, books(child, before, roster)


def collect(collar):
    result = dict(route=ROUTE, distances={}, trials={}, rosters={})
    for priority in (0, 1):
        mesh, _, sites = mounting(1841, 0, 6 + collar, bool(priority), True)
        assert sites["traps"] == [369, 1843, 1895]
        result["sites"] = sites
        by_home = {h: i for i, h in enumerate(mesh.names)}

        def locate(u):
            return 2 * by_home[u // 2] + u % 2

        roster = result["rosters"][str(priority)] = {}
        for length in (1, 3, 6):
            endpoint = ROUTE[length]
            result["distances"][str(length)] = [
                contact_distance(endpoint, other) for other in sites["traps"][1:]
            ]
            for held in [None, 0] + ([length // 2] if length > 1 else []):
                hand, stock = mesh.hand.copy(), mesh.stock.copy()
                for u, v in pairwise(ROUTE[:length + 2]):
                    i = locate(u)
                    hand[i] = chart(u).index(v)
                    stock[i] = int(u != endpoint and (held is None or u != ROUTE[held]))
                base = Settlement(replace(mesh, hand=hand, stock=stock)).advance()
                assert base.settled and not snapshot(base).any()
                for mode, groups in SCHEDULES.items():
                    bank = base
                    release = []
                    for group in groups:
                        bank, words = stage(bank, [sites["inputs"][i] for i in group],
                                            locate, roster)
                        release.append(words)
                    for cue in ((0,) if held is None else (0, 1)):
                        cleared, transfer = stage(bank, [ROUTE[held]] if cue else [], locate, roster)
                        _, tasks = stage(cleared, [endpoint, *sites["traps"][1:]], locate, roster)
                        key = f"{priority}/{length}/{held}/{cue}/{mode}"
                        result["trials"][key] = dict(release=release, transfer=transfer, tasks=tasks)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    archive = collect(1)
    assert archive == collect(3)
    payload = json.dumps(archive, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as out:
            out.write(gzip.compress(payload, mtime=0))
    assert gzip.decompress(path.read_bytes()) == payload
    print(f"{len(archive['trials'])} preparations and task checks agree across collars.")
