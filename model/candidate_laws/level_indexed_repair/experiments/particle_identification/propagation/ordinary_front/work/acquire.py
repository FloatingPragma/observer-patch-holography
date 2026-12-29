"""Cross the optical mark and first door payments, and spend the work at the receiver."""

from collections import deque
from copy import deepcopy
from dataclasses import replace
import ctypes
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PI = HERE.parents[2]
LAW = HERE.parents[4]
sys.path.insert(0, str(LAW))
from engine import FIELDS, View, native, Settlement, prepare  # noqa: E402

INFO = json.loads(
    gzip.decompress(
        (
            PI / "joint/pair_line/return_scan/natural/information/books.json.gz"
        ).read_bytes()
    )
)["202"]
LIMIT = 256
CUTS = (0, 1, 94, 95, 96, 97, 98)


def name(op, u):
    return str(2 * int(op.names[u // 2]) + u % 2) if 0 <= u < op.sink else None


def labels(op):
    ids = {name(op, u): u for u in range(op.sink)}
    j, a, b = (ids[r["name"]] for r in INFO["examples"]["local/new/8"])
    s = op.sources[1]
    dist = {a: 0}
    queue = deque([a])
    while queue:
        u = queue.popleft()
        for entry in op.near[u]:
            v = int(entry)
            if v != op.sink and v not in dist:
                dist[v] = 1 + dist[u]
                queue.append(v)
    comp = max(dist, key=dist.get)
    assert dist[s] == 95 and dist[comp] > 98
    first = int(op.near[s, 0])
    assert [dist[int(v)] for v in op.near[s]] == [94, 96, 96]
    return dict(S=s, U=first, J=j, A=a, B=b, K=comp)


def pay(bank, u):
    action = ctypes.c_int32(u)
    view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
    status = native().mounted(
        ctypes.byref(view),
        bank.a.sink,
        bank.a.bea,
        bank.front.shape[1],
        ctypes.addressof(action),
        1,
    )
    assert status in (0, 8)
    if status:
        return None
    w = int(bank.words(u)[-1])
    v = int(bank.near[u, w & 7])
    receipt = None if v == bank.a.sink else int(bank.words(v)[-1])
    return [
        name(bank.a, u),
        name(bank.a, v),
        w,
        receipt,
        int(bank.debit[u]),
        None if receipt is None else int(bank.credit[v]),
    ]


def assay(bank, u):
    child = deepcopy(bank)
    issued = []
    while (ticket := pay(child, u)) is not None:
        issued.append(ticket)
    return issued


def one(op, addrs, stock, hand, on, balance, limit):
    s, u, j, a, b, k = (addrs[key] for key in ("S", "U", "J", "A", "B", "K"))
    h = op.hand.copy()
    h[s] = hand
    m = op.mask.copy()
    m[s] = 2 if on else 0
    funds = op.stock.copy()
    funds[s] = stock
    if balance:
        funds[k] += 4 - stock
    mesh = replace(op, hand=h, stock=funds, mask=m)
    bank = Settlement(mesh)
    sites = list(addrs.values())
    ends = {name(op, i): [] for i in sites}
    prices, gate = {}, {}
    for t in range(limit + 1):
        if t:
            bank.advance(limit=1)
        for i in sites:
            ends[name(op, i)].append(int(bank.credit[i] + bank.debit[i]))
        if t in CUTS:
            targets = (s, u) if t <= 1 else (j, a, b)
            prices[t] = {name(op, i): assay(bank, i) for i in targets}
        if t == 94 and stock == 4 and hand == op.hand[s] and on and balance:
            before = assay(bank, a)
            fresh = deepcopy(bank)
            ticket = pay(fresh, j)
            assert ticket[:2] == [name(op, j), name(op, a)]
            gate = dict(before=before, local=ticket, after=assay(fresh, a))
    books = {name(op, i): bank.words(i).tobytes().hex() for i in sites}
    inc = {n: bytes(b - a for a, b in zip(d, d[1:])).hex() for n, d in ends.items()}
    return dict(raw=books, increments=inc, prices=prices, gate=gate)


def take():
    op = prepare(202)
    idx = labels(op)
    s = idx["S"]
    default = int(op.hand[s])
    basic = [
        (1, default),
        *((n, h) for n in (2, 3) for h in range(3)),
        (4, default),
        (5, default),
    ]
    settings = {
        f"{n}/{h}/{int(on)}": one(op, idx, n, h, on, True, 98)
        for n, h in basic
        for on in (True, False)
    }
    controls = {
        f"{n}/{h}": one(op, idx, n, h, True, False, LIMIT)
        for n, h in [*((0, h) for h in range(3)), (1 + 3 * ((LIMIT + 1) // 2), default)]
    }
    return dict(
        sites={k: name(op, v) for k, v in idx.items()},
        sources=INFO["sources"],
        defaultDoor=default,
        limit=LIMIT,
        charts={
            name(op, v): dict(
                out=[name(op, int(j)) for j in op.near[v]],
                incoming=[name(op, int(j)) for j in op.priority[v]],
            )
            for v in idx.values()
        },
        settings=settings,
        extremes=controls,
        held={
            f"{n}/{h}": one(op, idx, n, h, True, False, LIMIT)
            for n, h in ((37, 2), (389, 0))
        },
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = take()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "books.json.gz"
    if sys.argv[1:] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(file.read_bytes())
    print(
        "Verified 18 balanced source/mark preparations plus four funding extrema and two held stocks."
    )
