"""Free single releases on a physical guide. Retain the paid doors across exposures."""

import ctypes as ct
from dataclasses import replace
import gzip
import json
from math import gcd
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))
from engine import Settlement, native, View, FIELDS  # noqa: E402
from opening import prepare  # noqa: E402
from continuation import reserve, advance_reserved  # noqa: E402

GUIDE = run_path(str(HERE / "layout.py"))["guide"]
POSITIONS = tuple(range(-15, 16))
LEVELS = (3, 202)
DOSE = 4096


def settings(r):
    m = gcd(r, 16)
    tent = [
        (1 if j >= 0 else -1) * min(abs(j) * (16 - r), r * (16 - abs(j))) // m
        for j in POSITIONS
    ]
    scale = 3 // gcd(3, tent[15 + r])
    tent = [t * scale for t in tent]
    flat = 3 * ((max(tent) + 5) // 2)
    return tent, flat


def programme(r):
    if not r:
        yield "plain", [6 if abs(j) == 15 else 3 for j in POSITIONS]
        return
    odd, flat = settings(r)
    base = [
        flat * (1 + (abs(j) == 15)) - (flat // 3 if abs(j) == r else 0)
        for j in POSITIONS
    ]
    yield "flat", base
    for k in (-3, -2, -1, 0, 1, 2, 3, 4):
        yield (
            f"bid{k:+d}",
            [
                b + t + k * ((j == r) - (j == -r))
                for j, b, t in zip(POSITIONS, base, odd, strict=True)
            ],
        )
    for src in (-r, r):
        yield f"pulse{src:+d}", [DOSE * int(j == src) for j in POSITIONS]


def acquire(level):
    mesh = prepare(level, placement=1)
    path, sides = GUIDE(mesh)
    sites = list(path)
    for group in sides:
        sites.extend(group)
    for r in (3, 4, 6):
        for j in (-r, r):
            for u in mesh.near[sides[j + 15][0]]:
                if int(u) not in sites:
                    sites.append(int(u))
    idx = {u: i for i, u in enumerate(sites)}
    chart = [
        [
            [idx.get(int(v)) for v in mesh.near[u]],
            [idx.get(int(v)) for v in mesh.priority[u] if v >= 0],
        ]
        for u in sites
    ]
    outs = [[idx[u] for u in row] for row in sides]
    initial = np.zeros_like(mesh.hand)
    for i, u in enumerate(path):
        initial[u] = (list(mesh.near[u]).index(sides[i][0]) + 1) % 3
    for r in (3, 4, 6):
        for j in (-r, r):
            u = sides[15 + j][0]
            end = next(v for v in mesh.near[u] if v != path[15 + j])
            initial[u] = (list(mesh.near[u]).index(end) + 1) % 3
    mesh = replace(mesh, mask=np.zeros_like(mesh.mask))
    archive = {}
    library = {}
    # Cache native flights only in the archive encoding. Every actual shot executes.
    for r in (0, 3, 4, 6):
        pockets = [sides[15 + j][0] for j in (-r, r)] if r else []
        active = path + pockets
        active_set = set(active)
        cold = np.zeros_like(mesh.stock)
        cold[active] = 1
        for label, grants in programme(r):
            assert min(grants) >= 0
            hands = initial.copy()
            indices = []
            priced = []
            for i, count in enumerate(grants):
                if not count:
                    continue
                stock = cold.copy()
                stock[path[i]] += 1
                for _ in range(count):
                    bank = Settlement(replace(mesh, stock=stock, hand=hands)).advance()
                    assert bank.settled and not bank.stock[mesh.sink]
                    written = np.flatnonzero(bank.credit + bank.debit)
                    words = tuple(
                        (idx[int(u)], bank.words(u).tobytes().hex()) for u in written
                    )
                    indices.append(library.setdefault(words, len(library)))
                    terminals = [u for u in written if u not in active_set]
                    (dest,) = terminals
                    assert (
                        bank.stock[dest] == 1
                        and bank.credit[dest] == 1
                        and not bank.debit[dest]
                    )
                    assert (
                        np.all(bank.stock[active] == 1)
                        and bank.stock.sum() == len(active) + 1
                    )
                    hands = bank.hand
                    if len(indices) == 1:
                        # Prove the first terminal's actual use: attempt its next job,
                        # fund the refusal, and read the issuer and confirmed payee.
                        # Branch from capture so the priced job does not change later trips.
                        priced = price(bank, int(dest))
            archive[f"{r}/{label}"] = dict(grants=grants, flights=indices, price=priced)
    return dict(
        level=level,
        positions=POSITIONS,
        sites=sites,
        addresses=[mesh.address(u) for u in sites],
        chart=chart,
        sides=outs,
        hands=[int(initial[u]) for u in sites],
        books=list(library),
        cases=archive,
    )


def price(bank, u):
    b = reserve(bank, {u: 1})

    def offer():
        a = np.array([u], dtype=np.int32)
        view = View(*(getattr(b, k).ctypes.data for k in FIELDS))
        return native().mounted(
            ct.byref(view), b.a.sink, b.a.bea, b.front.shape[1], a.ctypes.data, 1
        )

    assert offer() == 8
    before = int(b.credit[u] + b.debit[u])
    advance_reserved(b, {u: 1}, limit=0)
    assert offer() == 0
    word = int(b.words(u)[-1])
    assert word in (0, 1, 2) and int(b.credit[u] + b.debit[u]) == before + 1
    v = int(b.near[u, word])
    assert v != b.a.sink
    receipt = int(b.words(v)[-1])
    assert 3 <= receipt <= 5 and b.priority[v, receipt - 3] == u
    return [u, before, word, v, int(b.words(v)[-1]), list(map(int, b.priority[v]))]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates missing records.")
    for level in LEVELS:
        data = acquire(level)
        raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
        dest = HERE / f"level{level}.json.gz"
        if sys.argv[1:] and not dest.exists():
            with dest.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(dest.read_bytes()) == raw
        print("Verified all guide releases on level", level, flush=True)
