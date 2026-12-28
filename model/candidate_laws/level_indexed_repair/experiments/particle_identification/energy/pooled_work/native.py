"""Challenge the actual two-receipt bank before and through physical clearance."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
GUIDE = HERE.parent / "guide_balance"
sys.path.insert(0, str(GUIDE / "reactions"))
from in_flight.acquire import fixture, whole
from engine import totals


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def opening(guide, collar):
    _, support, ready = fixture(2000)
    for path in guide["leads"].values():
        support.update(path)
        for u, v in zip(path, path[1:]):
            ready[u] = whole.chart(u).index(v)
    while True:
        for _ in range(collar):
            support |= {
                v for u in support for v in whole.chart(u) if not whole.drain(v // 2)
            }
        mesh = whole.native_map(support)
        physical = [2 * h + s for h in mesh.names for s in (0, 1)]
        ids = {u: i for i, u in enumerate(physical)}
        hand, stock = mesh.hand.copy(), mesh.stock.copy()
        stock[ids[1841]] = 0
        for u, door in ready.items():
            hand[ids[u]] = door
        mesh = replace(mesh, stock=stock, hand=hand)
        # A superset of all budgets finds a collar; every measured shot checks
        # the complete neighbourhood at each writing station independently.
        maximum = stock.copy()
        for u in [
            *guide["ports"]["0"]["donors"],
            *guide["ports"]["2"]["donors"],
            1833,
            1841,
            1841,
            1841,
        ]:
            maximum[ids[u]] += 1
        _, _, paid = totals(replace(mesh, stock=maximum))
        missing = set()
        for j in np.flatnonzero(paid.sum(axis=1)):
            missing.update(
                v
                for v in whole.chart(physical[j])
                if v not in ids and not whole.drain(v // 2)
            )
        if not missing:
            return whole.Settlement(mesh).advance(), ids, physical
        support |= missing


def flight(bank, ids, groups, funded):
    names = [u for group in groups for u in group]
    detector = [1833] if funded else []
    b = whole.reserve(bank, [ids[u] for u in names + detector])
    r = ids[1841]
    bridge = ids[1833]
    cut = 0
    trigger = 3 + whole.priorities(1833).index(2000)
    admission = {}
    releases = []
    for group in groups:
        releases.append(int(b.credit[r]))
        admission.update(
            {str(u): int(b.credit[ids[u]] + b.debit[ids[u]]) for u in group}
        )
        whole.advance_reserved(b, [ids[u] for u in group], limit=0)
        cut += len(group)
        while b.credit[r] < cut:
            if detector and trigger in (b.words(bridge) % 8):
                whole.advance_reserved(b, [bridge], limit=0)
                detector = []
            assert not b.settled
            whole.advance_reserved(b, limit=1)
        assert cut <= b.credit[r] <= 2 and not b.debit[r]
    assert not detector and b.stock[r] == 2
    return b, admission, releases


def acquisition(collar):
    all_guides = load(GUIDE / "books.json.gz")
    previous = load(GUIDE / "reactions/in_flight/books.json.gz")
    out = {}
    roster = {}
    for name, guide in all_guides.items():
        bank, ids, physical = opening(guide, collar)
        R = ids[1841]
        panel = [1841, *whole.chart(1841)]
        geometry_checked = set()

        def observe(b):
            for idx in np.flatnonzero(b.credit + b.debit):
                if idx in geometry_checked:
                    continue
                u = physical[idx]
                for k, v in enumerate(whole.chart(u)):
                    to = int(b.near[idx, k])
                    assert (to == b.a.sink and whole.drain(v // 2)) or (
                        to != b.a.sink and physical[to] == v
                    )
                assert tuple(
                    physical[j] for j in b.priority[idx] if j >= 0
                ) == whole.priorities(u)
                geometry_checked.add(idx)
            return {str(u): b.words(ids[u]).tobytes().hex() for u in panel}

        group = {}
        for case, row in guide["cases"].items():
            if not case.startswith("0,2/"):
                continue
            for tag in ("off", "1833"):
                cap, admission, releases = flight(
                    bank, ids, row["funding"], tag == "1833"
                )
                before = observe(cap)
                old = previous["cases"][name + "/silent"][case][tag]["pages"]
                assert (
                    admission
                    == previous["cases"][name + "/silent"][case][tag]["sources"]
                )
                actual = {
                    str(physical[j]): cap.words(j).tobytes().hex()
                    for j in np.flatnonzero(cap.credit + cap.debit)
                }
                assert actual == old, (case, tag)
                doses = []
                for dose in range(4):
                    grant = [R] * dose
                    probe = whole.reserve(cap, grant)
                    whole.advance_reserved(probe, grant, limit=0)
                    while not probe.debit[R]:
                        whole.advance_reserved(probe, limit=1)
                    first = observe(probe)
                    whole.advance_reserved(probe)
                    assert probe.settled
                    last = observe(probe)
                    exits = {}
                    for i, k in zip(*np.nonzero(probe.sent)):
                        if probe.near[i, k] != probe.a.sink:
                            continue
                        u = physical[i]
                        fringe = whole.chart(u)
                        v = fringe[k]
                        assert whole.drain(v // 2)
                        exits[str(u)] = {
                            "sides": list(fringe),
                            "books": probe.words(i).tobytes().hex(),
                        }
                    doses.append(
                        dict(
                            exits=exits,
                            first={u: v[len(before[u]) :] for u, v in first.items()},
                            last={u: v[len(before[u]) :] for u, v in last.items()},
                            collected=int(probe.stock[probe.a.sink]),
                        )
                    )
                group[case + "/" + tag] = dict(
                    arms=doses, receiverCreditsAtRelease=releases
                )
        for u in panel:
            roster[str(u)] = [whole.chart(u), whole.priorities(u)]
        out[name] = group
    return dict(cases=out, roster=roster)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collar", type=int, default=3)
    parser.add_argument("--record", action="store_true")
    a = parser.parse_args()
    raw = json.dumps(
        acquisition(a.collar), sort_keys=True, separators=(",", ":")
    ).encode()
    p = HERE / "books.json.gz"
    if a.record:
        p.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print("Verified 48 native capture banks and 192 funded work challenges.")
