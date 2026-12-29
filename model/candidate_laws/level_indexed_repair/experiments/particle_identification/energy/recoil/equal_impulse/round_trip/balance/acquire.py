"""Launch distinguishable payments from one clock around two arms of a hexagon."""

from dataclasses import replace
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
whole = run_path(str(HERE.parent / "acquire.py"))["whole"]
RULER = run_path(str(HERE.parents[1] / "incoming/common_ruler/acquire.py"))


def mount(lane, arm):
    a = 2027 ^ lane
    long = [a, whole.chart(a)[arm]]
    for _ in range(4):
        u = long[-1]
        ds = whole.chart(u)
        long.append(ds[(ds.index(long[-2]) - 1) % 3])
    b = long[-1]
    assert whole.chart(a)[(arm + 1) % 3] == b
    assert whole.chart(b)[(whole.chart(b).index(a) + 1) % 3] == long[-2]
    return long


def bid(bank, pos, b, doors, dose):
    """Attempt three consecutive jobs on a fresh copy at the same source."""
    funding = [pos[b]] * dose
    probe = whole.reserve(bank, funding)
    whole.advance_reserved(probe, funding, limit=0)
    view = RULER["View"](*(getattr(probe, k).ctypes.data for k in RULER["FIELDS"]))
    home = ctypes.c_int32(pos[b])
    for _ in range(3):
        status = RULER["native"]().mounted(
            ctypes.byref(view),
            probe.a.sink,
            probe.a.bea,
            probe.front.shape[1],
            ctypes.addressof(home),
            1,
        )
        assert status in (0, 8)
    return {
        u: probe.words(pos[u])[bank.debit[pos[u]] + bank.credit[pos[u]] :]
        .tobytes()
        .hex()
        for u in (b, *doors)
    }


def acquire(lane, arm, mode, flipped, survey=False):
    long = mount(lane, arm)
    a, b = long[0], long[-1]
    side = next(u for u in whole.chart(b) if u not in long)
    interior = {*long, side}
    watched = interior | {v for u in interior for v in whole.chart(u)}
    mesh = whole.native_map(watched)
    pos = {u: 2 * mesh.names.index(u // 2) + u % 2 for u in watched}
    near = {u: whole.chart(u) for u in watched}
    priorities = {u: list(whole.priorities(u)) for u in watched}
    priority = mesh.priority.copy()
    for u in watched:
        if flipped:
            priorities[u].reverse()
        priority[pos[u]] = [
            *([2 * mesh.names.index(v // 2) + v % 2 for v in priorities[u]]),
            *([-1] * (3 - len(priorities[u]))),
        ]
    stock = mesh.stock.copy()
    hand = mesh.hand.copy()
    for u in watched:
        assert mesh.active[pos[u]]
        stock[pos[u]] = int(u in interior)
    if mode == "parked":
        stock[pos[long[1]]] = 0
    hand[pos[side]] = near[side].index(b)
    for u, v in zip(long, long[1:]):
        hand[pos[u]] = near[u].index(v)
    hand[pos[b]] = near[b].index(a if mode != "crossed" else long[-2])
    opening = whole.Settlement(replace(mesh, stock=stock, hand=hand, priority=priority))
    extra = {"third": side, "local": b}.get(mode)
    grants = [pos[a]] * 2 + ([pos[extra]] if extra is not None else [])
    bank = whole.reserve(opening, grants)
    whole.advance_reserved(bank, [pos[a]], limit=0)
    while bank.debit[pos[a]] < 1:
        bank.advance(limit=1)
    assert bank.debit[pos[a]] == 1 and bank.credit[pos[a]] == 0
    second = mode != "single"
    if second:
        whole.advance_reserved(bank, [pos[a]], limit=0)
    trigger = None
    for _ in range(80):
        if extra is not None and trigger is None and bank.debit[pos[b]] == 2:
            trigger = [
                extra,
                int(bank.debit[pos[extra]] + bank.credit[pos[extra]]),
                int(bank.debit[pos[b]] + bank.credit[pos[b]]),
            ]
            whole.advance_reserved(bank, [pos[extra]], limit=0)
        complete = extra is None or bank.sent[pos[b], near[b].index(side)]
        if (bank.credit[pos[a]] >= 2 and complete) or bank.settled:
            break
        bank.advance(limit=1)
    else:
        raise AssertionError("target failed to reach cut")
    assert not bank.stock[mesh.sink]
    pages = {
        u: bank.words(i).tobytes().hex()
        for u, i in pos.items()
        if bank.credit[i] + bank.debit[i]
    }
    assert sum(len(x) // 2 for x in pages.values()) == int(
        bank.credit.sum() + bank.debit.sum()
    )
    if survey:
        result = {}
        ends = [a, b, long[-2], side]
        for stage, shot in (("open", opening), ("close", bank)):
            result[stage] = dict(
                near={u: near[u] for u in interior},
                priority=priorities,
                stock={u: int(shot.stock[i]) for u, i in pos.items()},
                hand={u: int(shot.hand[pos[u]]) for u in interior},
                ends=ends,
                dose=384,
                bids=[bid(shot, pos, b, near[b], d) for d in range(4)],
                commissioning=RULER["commission"](shot, interior, watched, pos),
                rows={
                    str(u): RULER["survey"](shot, interior, watched, pos, u, 384)
                    for u in (None, *ends)
                },
            )
        return result
    return dict(
        long=long,
        side=side,
        near=near,
        priority=priorities,
        pages=pages,
        second=second,
        trigger=trigger,
    )


def record(name, records):
    data = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / name
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as fp:
            fp.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == data


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    record(
        "books.json.gz",
        {
            f"{lane}/{arm}/{mode}/{order}": acquire(lane, arm, mode, order)
            for lane in (0, 1)
            for arm in range(3)
            for mode in ("joint", "parked", "single", "crossed", "third", "local")
            for order in (0, 1)
        },
    )
    record(
        "ruler.json.gz",
        {
            f"{lane}/{arm}/{mode}/0": acquire(lane, arm, mode, False, True)
            for lane in (0, 1)
            for arm in range(3)
            for mode in ("joint", "third", "local")
        },
    )
    print("Reacquired all 72 flights and 36 work surveys.")
