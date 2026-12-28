"""Acquire paid originals, trap books and independent work witnesses on complete Level 202."""

import argparse
from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from matter.neutral_pair.acquire import books, snapshot
from outlets.full.run import chart, drain, native_map
from continuation import advance_reserved, reserve
from engine import PAIRS, Settlement


@cache
def mounting(hub, rotation, radius, ascending, mark):
    ring = chart(hub)
    relays = ring[rotation:] + ring[:rotation]
    inputs, traps = [], []
    for relay in relays:
        doors = chart(relay)
        back = doors.index(hub)
        inputs.append(doors[(back + 2) % 3])
        traps.append(doors[(back + 1) % 3])
    working = {hub, *relays, *inputs, *traps}
    assert len(working) == 10
    tasks = []
    for trap in traps:
        task = min(v for v in chart(trap) if v not in working and not drain(v // 2))
        tasks.append(task)
        working.add(task)
    assert all(not drain(u // 2) for u in working)
    envelope = working.copy()
    for _ in range(radius):
        envelope |= {v for u in envelope for v in chart(u) if not drain(v // 2)}
    mesh, _ = native_map(envelope)
    homes = {h: i for i, h in enumerate(mesh.names)}
    local = {u: 2 * homes[u // 2] + u % 2 for u in working}
    stock = np.zeros_like(mesh.stock)
    hand = mesh.hand.copy()
    mask = np.zeros_like(mesh.mask)
    for u in [hub, *inputs, *relays]:
        stock[local[u]] = 1
    for u, v in [
        (hub, relays[0]),
        *zip(inputs, relays),
        *zip(relays, [hub] * 3),
        *zip(traps, tasks),
    ]:
        hand[local[u]] = chart(u).index(v)
    mask[local[hub]] = 4
    mask[local[relays[0]]] = 2
    mask[local[inputs[0]]] = int(mark)
    priority = mesh.priority
    if ascending:
        priority = np.sort(mesh.near, axis=1)
        priority[priority == mesh.sink] = -1
    return (
        replace(mesh, stock=stock, hand=hand, mask=mask, priority=priority),
        local,
        dict(hub=hub, relays=relays, inputs=inputs, traps=traps, tasks=tasks),
    )


def original_pages(bank, local, selected):
    field = PAIRS.index((0, 1))
    result = {}
    for u in selected:
        code = int(bank.page[local[u], field])
        if code:
            credit, index = divmod(code, 1 << 32)
            author = index - 1
            result[str(u)] = [2 * bank.a.names[author // 2] + author % 2, credit]
    return result


def exposure(mount, schedule, roster, *, sealed=False):
    mesh, local, sites = mount
    inputs, traps, tasks = (sites[k] for k in ("inputs", "traps", "tasks"))
    base = Settlement(mesh).advance()
    assert base.settled
    stages = [[inputs[i] for i in group] for group in schedule]
    bank = reserve(base, [local[u] for group in stages for u in group])
    frames = []
    for group in stages:
        before = snapshot(bank)
        advance_reserved(bank, [local[u] for u in group])
        assert bank.settled
        frames.append(books(bank, before, roster))
    science_pages = original_pages(bank, local, local)
    before = snapshot(bank)
    doses = [local[u] for u in traps]
    check = reserve(bank, doses)
    advance_reserved(check, doses)
    assert check.settled
    result = dict(
        admissions=stages,
        flight=frames,
        flightPages=science_pages,
        query=books(check, before, roster),
        witnessPages=original_pages(check, local, tasks),
    )
    if sealed:
        # Freeze the visible evidence before the independent check behind the seal.
        panel = [*traps[1:], *tasks[1:]]
        result["panel"] = {}
        for station in panel:
            originals = []
            for k, code in enumerate(check.page[local[station]].tolist()):
                if code:
                    tick, owner = divmod(code, 1 << 32)
                    author = owner - 1
                    originals.append(
                        [*PAIRS[k], 2 * check.a.names[author // 2] + author % 2, tick]
                    )
            result["panel"][str(station)] = dict(
                journal=list(check.journal(local[station])), originals=originals
            )
        before_end = snapshot(check)
        hidden = local[traps[0]]
        confirm = reserve(check, [hidden])
        advance_reserved(confirm, [hidden], limit=1)
        if confirm.debit[hidden] == check.debit[hidden]:
            confirm.advance(limit=1)
        assert confirm.debit[hidden] == check.debit[hidden] + 1
        result["confirmation"] = books(confirm, before_end, roster)
    return result


def collect(radius):
    schedules = {
        str(mask): [[i for i in range(3) if mask & (1 << i)]] if mask else []
        for mask in range(8)
    }
    schedules.update(parentFirst=[[0], [1, 2]], helpersFirst=[[1, 2], [0]])
    archive = {}
    for hub in (1841, 330):
        for rot in range(3):
            for asc in (False, True):
                roster, rows = {}, {}
                for marked in (False, True):
                    mount = mounting(hub, rot, radius, asc, marked)
                    for case, schedule in schedules.items():
                        rows[f"{int(marked)}/{case}"] = exposure(
                            mount, schedule, roster
                        )
                key = f"{hub}/{rot}/{int(asc)}"
                archive[key] = dict(sites=mount[2], rosters=roster, trials=rows)
    return archive


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    payload = json.dumps(collect(3), sort_keys=True, separators=(",", ":"))
    assert payload == json.dumps(collect(5), sort_keys=True, separators=(",", ":"))
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(payload.encode(), mtime=0))
    assert gzip.decompress(path.read_bytes()).decode() == payload
    print("Verified 240 native exposures and 240 work queries on each physical collar.")
