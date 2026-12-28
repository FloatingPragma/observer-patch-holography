"""Deliver a native first-door report and a triggered spectral standard to Level 4."""

from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np
from scipy.linalg import eigh_tridiagonal

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
SHORT = LAW / "openwave/recoil_comparison/port_tracks/short_control"
old = runpy.run_path(str(SHORT / "acquire.py"))
Settlement, funded = (old["native"][k] for k in ("Settlement", "funded"))
ENERGY = HERE.parents[1] / "energy"
meter = runpy.run_path(str(ENERGY / "meter.py"))
P, C, W, ALT = 4156, 4147, 4684, 4697
PAID = {
    "blank": (4156, None),
    "local": (4156, 4159),
    "A": (4156, 4129),
    "B": (4154, 4156),
    "C": (4156, 4154),
}


def paid_opening(reverse):
    a = old["native"]["prepare"](
        4, seed=6275, placement=1, stock=1, reverse_priority=reverse
    )
    stock, hand = a.stock.copy(), a.hand.copy()
    stock[[4159, C, W, 4152, 4674, 4141]] = 0
    for u, v in (
        (4129, 4134),
        (4134, 4133),
        (4133, P),
        (P, 4159),
        (4159, P),
        (4154, 4159),
        (C, W),
        (4152, 4141),
    ):
        hand[u] = list(a.near[u]).index(v)
        assert a.mask[u] == a.mask[v] == 0
    assert a.near[4154].tolist() == [4149, 4159, 4139]
    return replace(a, stock=stock, hand=hand)


@cache
def standards():
    _, diagonal, link = meter["original_radial"]()
    eigen = eigh_tridiagonal(
        diagonal,
        np.full(len(diagonal) - 1, link),
        eigvals_only=True,
        select="i",
        select_range=(0, 0),
    )[0]
    menu = {"one": ((0, 1),), "two": ((-0.5, 0.5), (0.5, 0.5))}
    result = {
        k: int(
            np.rint(
                meter["FULL_SCALE"]
                * sum(w * np.sin(4 * (eigen + s)) for s, w in offsets)
            )
        )
        for k, offsets in menu.items()
    }
    cal = json.loads((ENERGY / "dwell/dwell-books.json").read_bytes())["exposures"]
    assert all(result[k] == cal[k]["signedWord"] for k in result)
    return result


def seat(a):
    order = np.arange(a.sink + 1, dtype=np.int32)
    order[[0, 1, P, P + 1]] = (P, P + 1, 0, 1)
    ranks = a.priority[order]
    names = a.names.copy()
    names[0], names[P // 2] = names[P // 2], names[0]
    b = replace(
        a,
        names=names,
        bea=int(order[C]),
        near=order[a.near[order]],
        priority=np.where(ranks < 0, -1, order[ranks]),
        stock=a.stock[order],
        hand=a.hand[order],
        active=a.active[order],
        mask=a.mask[order],
        sources=[int(order[u]) for u in a.sources],
    )
    assert b.address(0) == a.address(P) and b.address(b.bea) == a.address(C)
    return Settlement(b).advance(), order


def original(reverse, name, mark):
    a = old["native"]["prepare"](
        4, seed=6275, placement=1, stock=1, reverse_priority=reverse
    )
    nodes = old["GUIDES"][name if name in ("A", "B") else "B"]
    hand, stock, mask = a.hand.copy(), a.stock.copy(), a.mask.copy()
    stock[C] = stock[W] = 0
    for u, v in reversed(list(zip(nodes, [*nodes[1:], W], strict=True))):
        hand[u] = list(a.near[u]).index(v)
    if mark:
        mask[P] |= 2
    grants = [nodes[0]] if name in ("A", "B") else [C] if name == "direct" else []
    return replace(a, stock=stock, hand=hand, mask=mask), None, grants


def take(a, primer, source):
    cold, order = seat(a)
    assert not (cold.credit + cold.debit).any()
    assert cold.a.near[order[ALT], cold.hand[order[ALT]]] == order[W]
    assert cold.stock[order[ALT]] == 1 and cold.stock[order[W]] == 0

    def step(bank, grants):
        updated, words = funded(bank, {int(order[u]): 1 for u in grants}, {})
        return updated, {str(int(order[int(u)])): word for u, word in words.items()}

    primed, pre = step(cold, [] if primer is None else [primer])
    bank, flight = step(primed, source)
    i = int(order[C])
    captured = bool(bank.credit[i])
    assert int(bank.credit[i]) in (0, 1)
    assert not captured or bank.words(i)[0] % 8 == 3 + list(bank.priority[i]).index(0)
    reception = dict(
        words=bank.words(i).tobytes().hex(),
        dates=bank.front[1, : bank.credit[i]].tolist(),
        direct=bank.direct.tolist(),
        first=bank.first.tolist(),
        mask=int(bank.mask[i]),
        known=bank.known[i].tolist(),
        pages=bank.page[i].tolist(),
        offer=bank.offer.tolist(),
        ack=bank.ack.tolist(),
        stock=int(bank.stock[i]),
        hand=int(bank.hand[i]),
    )
    report = {}
    for setting in ("one", "two", "first"):
        positive = captured and (
            (bank.first[1] == 3) if setting == "first" else standards()[setting] > 0
        )
        _, entries = step(bank, [C if positive else ALT])
        assert set(entries) == {str(C if positive else ALT), str(W)}
        report[setting] = entries
    return dict(primer=pre, flight=flight, receiver=reception, reporting=report)


def run():
    initial = json.loads(gzip.decompress((SHORT / "books.json.gz").read_bytes()))
    out = {}
    for priority, reverse in (("standard", False), ("reversed", True)):
        for name, row in initial[priority]["trials"].items():
            arm = name.split("/")[0]
            marked = arm in ("dark", "direct") or name.endswith("/1")
            a, primer, source = original(reverse, arm, marked)
            shot = take(a, primer, source)
            assert not shot["primer"] and shot["flight"] == row["flight"]
            out[f"{priority}/preset/{name}"] = shot
        a = paid_opening(reverse)
        for name, (primer, src) in PAID.items():
            out[f"{priority}/paid/{name}"] = take(
                a, primer, [] if src is None else [src]
            )
    return dict(standards=standards(), shots=out)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as fp:
            fp.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print(
        "22 native source preparations and 66 physically reported decisions reproduced."
    )
