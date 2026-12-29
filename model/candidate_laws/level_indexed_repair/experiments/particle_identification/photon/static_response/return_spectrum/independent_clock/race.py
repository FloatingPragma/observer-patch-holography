"""Race a free first return against another paid loop with no removal of deposits."""

from collections import deque
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
API, SMALL, STATIC = (A[k] for k in ("API", "SMALL", "STATIC"))


def run(level):
    reg = json.load(
        gzip.open(STATIC / ("small.json.gz" if level == 1 else "books.json.gz"))
    )
    mesh, ids, _ = (
        API["LAB"]["apparatus"](12)
        if level == 202
        else (
            SMALL["prepare"](1, placement=1, stock=1),
            {i: i for i in range(160)},
            None,
        )
    )
    sites = reg["sites"]
    loc = [ids[u] for u in sites]

    def name(i):
        return 2 * int(mesh.names[i // 2]) + i % 2

    s, p = loc[0], loc[6]
    port = list(mesh.near[p])
    k = port.index(s)
    out, back = int(port[(k - 1) % 3]), int(port[(k + 1) % 3])
    # The science ends at station 16 and never visits the exterior clock branch.
    forbidden = set(loc[:12] + [loc[16]]) | {mesh.sink}

    def routes(length):
        dist = {back: 0}
        q = deque([back])
        while q:
            u = q.popleft()
            for w in mesh.near[u]:
                v = int(w)
                if v not in forbidden and v not in dist:
                    dist[v] = 1 + dist[u]
                    q.append(v)

        def visit(path):
            left = length - 4 - (len(path) - 1)
            u = path[-1]
            if left == 0:
                if u == back:
                    yield [s, p, *path, p, s]
                return
            if u == back:
                return
            for w in mesh.near[u]:
                v = int(w)
                if v in dist and dist[v] <= left - 1 and v not in path:
                    yield from visit([*path, v])

        yield from visit([out])

    groups = reg["groups"]["far/0"]
    hands = np.zeros_like(mesh.hand)
    hands[loc[:12]] = reg["initial"]
    for sh in groups[:15]:
        for i, hexdata in sh.items():
            hands[loc[int(i)]] = (
                int(hands[loc[int(i)]]) + sum(w < 3 for w in bytes.fromhex(hexdata))
            ) % 3
    assert (
        mesh.near[s, hands[s]] == loc[5] and mesh.near[s, (int(hands[s]) - 1) % 3] == p
    )
    rows = {}
    for length in (6, 8, 10, 12, 16, 20):
        route = next(routes(length), None)
        if route is None:
            continue
        setting = hands.copy()
        setting[s] = (int(hands[s]) - 1) % 3
        for u, v in zip(route[1:-2], route[2:-1]):
            setting[u] = list(mesh.near[u]).index(v)
        assert mesh.near[p, (int(setting[p]) + 1) % 3] == s
        stock = np.zeros_like(mesh.stock)
        stock[loc[:12]] = 1
        stock[route[2:-2]] = 1
        for science in (False, True):
            root = (
                API["S"]
                .Settlement(
                    replace(
                        mesh, hand=setting, stock=stock, mask=np.zeros_like(mesh.mask)
                    )
                )
                .advance()
            )
            bank = API["S"].reserve(root, [s, s])
            API["S"].advance_reserved(bank, [s], limit=0)
            while not bank.debit[s]:
                bank.advance(limit=1)
            assert bank.debit[s] == 1 and bank.credit[p] == 1 and bank.stock[s] == 1
            if science:
                API["S"].advance_reserved(bank, [s], limit=0)
            # Stop at the physical reference receipt. The complete science path
            # is checked whenever its capture is already present at that cut.
            while not bank.sent[p, k]:
                assert not bank.settled
                bank.advance(limit=1)
            assert bank.stock[mesh.sink] == 0
            pages = {
                str(name(i)): bank.words(i).tobytes().hex()
                for i in np.flatnonzero(bank.credit + bank.debit)
            }
            chart = {
                str(name(i)): [
                    [name(int(v)) if v != mesh.sink else None for v in mesh.near[i]],
                    [name(int(v)) for v in mesh.priority[i] if v >= 0],
                ]
                for i in np.flatnonzero(bank.credit + bank.debit)
            }
            rows[f"{length}/{int(science)}"] = dict(
                route=[name(u) for u in route],
                pages=pages,
                chart=chart,
                scienceCatch=int(bank.credit[loc[16]]),
            )
    return rows


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    for lv in (1, 202):
        r = run(lv)
        print(lv, [(k, v["scienceCatch"]) for k, v in r.items()])
        API["write_or_check"](
            f"return_spectrum/independent_clock/race{lv}.json.gz", r, bool(sys.argv[1:])
        )
