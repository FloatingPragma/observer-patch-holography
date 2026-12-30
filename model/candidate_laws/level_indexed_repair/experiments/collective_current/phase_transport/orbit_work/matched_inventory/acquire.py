"""Match every starting work balance by local grants and let three phases freely settle."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
G = OLD["MODE"]
A = G["LABFILE"]
K = OLD["KERNEL"]
from continuation import reserve, advance_reserved  # noqa: E402 (reference acquisition sets the law path)


def assay(parent, u, bonus, roster):
    b = K["fork"](parent)
    view = K["View"](*(getattr(b, k).ctypes.data for k in K["FIELDS"]))

    def pay(*items):
        actions = np.array(items, dtype=np.int32)
        return K["native"]().mounted(
            ctypes.byref(view),
            b.a.sink,
            b.a.bea,
            b.front.shape[1],
            actions.ctypes.data,
            len(items),
        )

    if bonus:
        assert pay(-u - 1, 1) == 0
    cut = b.credit + b.debit
    bids = []
    for _ in range(6):
        status = pay(u)
        assert status in (0, 8)
        if status:
            assert pay(-1 - u, 1, u) == 0
        bids.append(status == 8)
    return dict(
        bids=bids,
        books={
            str(v): b.words(i)[cut[i] :].tobytes().hex()
            for v, i in roster.items()
            if b.debit[i] + b.credit[i] > cut[i]
        },
    )


def capture(wide):
    phases = ("blank", "first", "opposite")
    banks = {}
    early = {}
    for arm in phases:
        tab = A["TABLE"]
        b, coords, _ = A["PROBE"]["prepare"](
            G["TEMPLATE"],
            (202, 0, False, 0),
            wide,
            changes=(),
            hands=tuple(tuple(h for h, _ in lane) for lane in tab),
            counts=tuple(n for _, n in tab[0]),
        )
        path = [coords[z] for z in A["ORBIT"]]
        early[arm] = []
        for phase in A["ARMS"][arm]:
            for off in (-2, -1):
                early[arm].append(G["PAY"](b, path[(phase + off) % 8]))
        banks[arm] = b

    def name(u):
        return int(2 * b.a.names[u // 2] + u % 2)

    target = np.maximum.reduce([b.stock for b in banks.values()])
    changed = sorted(
        {int(i) for b in banks.values() for i in np.flatnonzero(b.stock != target)}
    )
    readers = [path[i] for i in (0, 2, 4, 6, 5)]
    region = set(path)
    # The original four use their registered pilot even if two peers lie off orbit.
    pilots = {}
    for u, (phase, clock, companion) in zip(readers[:4], A["READERS"], strict=True):
        sites = G["LAB"]["STEPS"]
        near_home = A["LAB"]["add"](A["ORBIT"][phase], sites[clock])
        pilots[name(u)] = name(coords[near_home])
    fifth = readers[-1]
    (clock,) = [v for v in b.near[fifth] if v not in region]
    pilots[name(fifth)] = name(clock)
    roster = {
        name(s): s
        for i in [*changed, *readers, *[int(v) for u in readers for v in b.near[u]]]
        for s in (i, *b.near[i])
    }
    chart = {
        v: [[name(int(i)) for i in b.near[u]], [name(int(i)) for i in b.priority[u]]]
        for v, u in roster.items()
    }
    out = {}
    for phase, parent in banks.items():
        grants = {
            i: int(target[i] - parent.stock[i])
            for i in changed
            if parent.stock[i] < target[i]
        }
        b = reserve(parent, grants)
        advance_reserved(b, grants, limit=0)
        assert np.array_equal(b.stock, target)
        prices = {name(u): assay(b, u, False, roster) for u in changed}
        calibration = assay(b, changed[0], True, roster)
        cut = b.credit + b.debit
        pilot = roster[pilots[name(fifth)]]
        toward = list(b.near[pilot]).index(fifth)
        eleventh = int(b.sent[pilot, toward]) + 11
        while b.sent[pilot, toward] < eleventh:
            assert not b.settled
            b.advance(limit=1, reverse=wide)
        assert b.sent[pilot, toward] == eleventh
        at_cut = b.words(fifth)[cut[fifth] :]
        assert at_cut[-1] % 8 == 3 + list(b.priority[fifth]).index(pilot)
        at_receiver = dict(
            entries=len(at_cut),
            jobs=assay(b, fifth, False, roster),
            plus=assay(b, fifth, True, roster),
        )
        b.advance(reverse=wide)
        assert b.settled
        out[phase] = dict(
            early=early[phase],
            grants={name(u): n for u, n in grants.items()},
            prices=prices,
            at_receiver=at_receiver,
            plus=calibration,
            books={
                str(v): b.words(u)[cut[u] :].tobytes().hex() for v, u in roster.items()
            },
        )
    return dict(
        chart=chart,
        changed=[name(u) for u in changed],
        pilots=pilots,
        readers=[name(u) for u in readers],
        arms=out,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in (
        ["narrow"],
        ["wide"],
        ["narrow", "--record"],
        ["wide", "--record"],
    ):
        raise SystemExit("Use narrow or wide; --record writes a missing archive.")
    side = sys.argv[1]
    raw = json.dumps(
        capture(side == "wide"), sort_keys=True, separators=(",", ":")
    ).encode()
    p = HERE / (side + ".json.gz")
    if "--record" in sys.argv and not p.exists():
        with p.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print(side, "phase preparations, free continuations and paid controls verified.")
