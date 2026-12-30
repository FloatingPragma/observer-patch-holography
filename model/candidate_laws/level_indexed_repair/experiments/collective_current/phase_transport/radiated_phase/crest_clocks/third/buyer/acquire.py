"""Buy a specified return at the fixed neighbour just after far intake twelve."""

from copy import deepcopy
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
THREE = run_path(str(HERE.parent / "acquire.py"))
LAB, RIG = THREE["LAB"], THREE["RIG"]
PAY = LAB["BASE"]["PAY"]
FAR, CLOCK, BUYER = 62737, 63112, 62832


def measure(radius, reverse, arm, gap):
    b, coords, _ = LAB["WIDE"](radius, reverse)
    paths = THREE["paths"](gap)
    ids, _, contacts = RIG["layout"](202, paths)
    index = {int(u): i for i, u in enumerate(b.a.names)}

    def idx(u):
        return 2 * index[u // 2] + u % 2

    def name(j):
        return 2 * int(b.a.names[j // 2]) + int(j % 2)

    f, buyer = idx(FAR), idx(BUYER)
    roster = sorted({FAR, BUYER, *map(name, b.near[f]), *map(name, b.near[buyer])})
    chart = {
        u: [[name(j) for j in b.near[idx(u)]], [name(j) for j in b.priority[idx(u)]]]
        for u in roster
    }
    origin = RIG["CENTRE"]
    so, m = coords[origin], coords[contacts(origin)[1]]
    tag = 3 + list(b.priority[so]).index(m)
    while tag not in b.words(so):
        b.advance(limit=1, reverse=reverse)
    early = []
    for ph in THREE["ARMS"][arm]:
        for u, v in zip(paths[ph], paths[ph][1:]):
            ticket = PAY(b, coords[u])
            assert list(map(int, ticket[:2])) == [ids[u], ids[v]]
            early.append(ticket)
    ref = 3 + chart[FAR][1].index(CLOCK)
    while sum(int(w) % 8 == ref for w in b.words(f)) < 8 + gap:
        assert not b.settled
        b.advance(limit=1, reverse=reverse)

    def books(bank):
        return {u: bank.words(idx(u)).tobytes().hex() for u in roster}

    before = books(b)
    start_i = {u: len(bytes.fromhex(s)) for u, s in before.items()}

    def shop(q, shop_index):
        bids = []
        for _ in range(3):
            attempt = PAY(q, shop_index)
            refused = attempt is None
            if refused:
                q.stock[shop_index] += 1
                attempt = PAY(q, shop_index)
            assert attempt is not None
            bids.append([refused, attempt])
        return bids

    home = shop(deepcopy(b), f)
    branches = {}
    for label in ("free", "cap", "local"):
        q = deepcopy(b)
        held = max(0, int(q.stock[f]) - 3) if label != "free" else 0
        q.stock[f] -= held
        q.stock[q.a.sink] += held
        q.advance(limit=1, reverse=reverse)
        q.stock[q.a.sink] -= held
        q.stock[f] += held
        moved = {u: q.words(idx(u))[n:].tobytes().hex() for u, n in start_i.items()}
        assert moved[FAR] and all(v < 3 for v in bytes.fromhex(moved[FAR]))
        if label == "local":
            q.stock[buyer] += 1
        branches[label] = dict(held=held, contacts=moved, bids=shop(q, buyer))
    return dict(chart=chart, early=early, before=before, home=home, branches=branches)


def acquire():
    return {
        f"{radius}/{gap}/{int(rev)}/{arm}": measure(radius, rev, arm, gap)
        for radius in (44, 52)
        for gap in (2, 4)
        for rev in (False, True)
        for arm in ("blank", "first_two", "third_only", "three")
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates missing books.")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "Thirty-two delayed train acquisitions with three independent buyer controls reproduced."
    )
