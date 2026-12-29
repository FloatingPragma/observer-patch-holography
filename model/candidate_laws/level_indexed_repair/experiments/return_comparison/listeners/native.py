"""Acquire nine pairings and check them against one actual set of books."""

from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from functools import lru_cache
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire import ARMS, ROOTS, Settlement, change, mount  # noqa: E402
from outside import listen_at  # noqa: E402

PANELS = [(n, u, 1477) for n, u in ROOTS.items()] + [(2, 30, 1477), (4, 912, 1478)]
COUNT = 48


def trace(bank, sources, targets):
    """Match by directed side and ordinal, independently of native front."""
    a = bank.a
    positions = {u: i for i, u in enumerate(sources)}

    @lru_cache(None)
    def page(u):
        # For each receipt store the payer and directed ticket ordinal.
        # For each issued ticket store the number of receipts already in hand.
        incoming, outgoing = [], [[], [], []]
        seen = [0, 0, 0]
        for op in bank.words(u)[:4 * COUNT].tobytes():
            if op < 3:
                outgoing[op].append(len(incoming))
            else:
                slot = op - 3
                v = int(a.priority[u, slot])
                door = a.near[v].tolist().index(u)
                incoming.append((v, door, seen[slot]))
                seen[slot] += 1
        return incoming, outgoing

    @lru_cache(None)
    def latest(u, k):
        if not k:
            return (0, 0, 0)
        v, door, ordinal = page(u)[0][k - 1]
        r = page(v)[1][door][ordinal]
        dates = list(map(max, latest(u, k - 1), latest(v, r)))
        if u in positions:
            dates[positions[u]] = k
        return tuple(dates)

    reports = []
    for v in targets:
        lines = [latest(v, k) for k in range(1, COUNT + 1)]
        reports.append([list(column) for column in zip(*lines, strict=True)])
    page.cache_clear()
    latest.cache_clear()
    return reports


def capture(a, path, pilots, arm):
    b = replace(a, hand=a.hand.copy(), stock=a.stock.copy())
    change(b, path, arm)
    readers = path + pilots
    ordinary = Settlement(b).advance()
    assert ordinary.settled
    other = Settlement(b).advance(reverse=True)
    assert other.settled and ordinary.fingerprint() == other.fingerprint()
    books = [ordinary.words(u).tobytes() for u in readers]
    targets, sources = pilots[::2], path[::2]
    reports = trace(ordinary, sources, targets)
    for j, v in enumerate(targets):
        for i, u in enumerate(sources):
            mesh, ids = listen_at(b, u, v)
            for reverse in (False, True):
                pair = Settlement(mesh).advance(reverse=reverse)
                assert pair.settled and pair.credit[ids[v]] >= COUNT
                assert all(pair.words(ids[w]).tobytes() == s
                           for w, s in zip(readers, books, strict=True))
                assert pair.front[1, :COUNT].tolist() == reports[j][i]
    return dict(pages=[s[:4 * COUNT].hex() for s in books], reports=reports)


def panel(args):
    level, origin, seed, phase, reverse = args
    a, path, pilots, radius = mount(level, origin, phase, reverse, seed=seed)
    readers = path + pilots
    arms = {arm: capture(a, path, pilots, arm) for arm in ARMS}
    print(args, flush=True)
    return dict(level=level, seed=seed, phase=phase, reverse=reverse, radius=radius,
                sites=readers, names=[a.address(u) for u in readers],
                doors=a.near[readers].tolist(), slots=a.priority[readers].tolist(),
                arms=arms)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    settings = [(*p, phase, rev) for p in PANELS for phase in range(3)
                for rev in (False, True)]
    with ProcessPoolExecutor(max_workers=3) as pool:
        rows = list(pool.map(panel, settings))
    file = HERE / "panels.json.gz"
    if sys.argv[1:] == ["--write"]:
        file.write_bytes(gzip.compress(json.dumps(rows).encode(), mtime=0))
    else:
        assert rows == json.loads(gzip.decompress(file.read_bytes()))
        print("All pair instruments agree with the traced receipts.")
