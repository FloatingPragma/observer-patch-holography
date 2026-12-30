"""Forward the two releases through fresh residents using only ordinary service."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
plan = runpy.run_path(str(HERE / "arms.py"))
sys.path.insert(0, str(HERE.parents[1] / "particle_identification/energy/recoil"))
import sphere as whole
from engine import PAIRS, Settlement, prepare


def prepare_arms(level, group, edges, far, priority, collar, gaps):
    sites = set(edges) | set(far)
    if level == 202:
        cover = sites.copy()
        for _ in range(collar):
            cover |= {v for u in cover for v in whole.chart(u)}
        mesh = whole.native_map(cover)
        slots = {h: i for i, h in enumerate(mesh.names)}
        ids = {i: 2 * slots[i // 2] + i % 2 for i in sites}
    else:
        mesh = prepare(level, stock=1)
        ids = {i: i for i in sites}
    assert all(mesh.active[i] for i in ids.values())
    hand = np.zeros_like(mesh.hand)
    stock = np.zeros_like(mesh.stock)
    for i, j in edges.items():
        stock[ids[i]] = 1
        hand[ids[i]] = mesh.near[ids[i]].tolist().index(ids[j])
    order = np.sort(mesh.near, axis=1)
    order[order == mesh.sink] = -1
    if priority:
        order = np.sort(order, axis=1)[:, ::-1].copy()
    mask = np.zeros_like(mesh.mask)
    ink = []
    for k, label in enumerate("WUXCY" if gaps else "WUVY"):
        i = ids[group[plan["ROLES"].index(label)]]
        ink.append(i)
        mask[i] = 1 << k
    live = replace(mesh, hand=hand, stock=stock, priority=order, mask=mask, sources=ink)
    return ids, live


def exposure(ids, live, group, near, far, reverse, gaps, trials=None):
    cold = Settlement(live).advance()
    blank = Settlement(replace(live, mask=np.zeros_like(live.mask), sources=[])).advance()
    assert not cold.tape.size and not blank.tape.size
    names = {i: u for u, i in ids.items()}
    donors = dict(zip(plan["ROLES"], group))
    result = []
    if trials is None:
        trials = plan["trials"](gaps)
    for mode, launch in trials:
        inputs = [ids[donors[j]] for j in launch]
        bank = whole.reserve(blank if mode == "blank" else cold, inputs)
        if mode == "serial":
            for j in inputs:
                whole.advance_reserved(bank, [j], reverse=reverse)
                assert bank.settled
        elif gaps and mode:
            whole.advance_reserved(bank, inputs[:1], limit=mode, reverse=reverse)
            whole.advance_reserved(bank, inputs[1:], reverse=reverse)
        else:
            whole.advance_reserved(bank, inputs, reverse=reverse)
        assert bank.settled and not bank.stock[live.sink]
        books = {names[int(i)]: bank.words(i).tobytes().hex()
                 for i in np.flatnonzero(bank.credit + bank.debit)}
        pages = {}
        for u in near + far:
            copies = {}
            for (a, b), stamp in zip(PAIRS, bank.page[ids[u]], strict=True):
                if stamp:
                    credit, writer = divmod(int(stamp), 1 << 32)
                    copies[(1 << a) + (1 << b)] = [names[writer - 1], credit]
            pages[u] = copies
        result.append([books, pages])
    return result


def substitute(ids, live, group, near, far, priority, cases):
    stations = dict(zip(plan["ROLES"], (ids[i] for i in group)))
    for arm, paint, trials in cases:
        hand = live.hand.copy()
        if arm != "W":
            i = stations[arm]
            hand[i] = live.near[i].tolist().index(stations["W"])
        mask = np.zeros_like(live.mask)
        sources = [stations[u] for u in paint]
        for k, i in enumerate(sources):
            mask[i] = 1 << k
        setup = replace(live, hand=hand, mask=mask, sources=sources)
        yield from exposure(ids, setup, group, near, far, bool(priority), True, trials)


def run(gaps, donors):
    for level, group, _, contacts, working in plan["layouts"]():
        for radius in plan["radii"](level):
            edges, near, far = plan["wiring"](group, contacts, working, radius, gaps)
            for p in (0, 1):
                def execute(collar):
                    ids, mesh = prepare_arms(level, group, edges, far, p, collar, gaps)
                    if donors:
                        cases = plan["donor_cases"](level, radius, p)
                        return list(substitute(ids, mesh, group, near, far, p, cases))
                    return exposure(ids, mesh, group, near, far, bool(p), gaps)

                data = execute(2)
                if level == 202:
                    assert data == execute(4)
                yield f"{level}/{group[0]}/{radius}/{p}", data
        print(level, group[0], flush=True)


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--gaps", action="store_true")
    mode.add_argument("--donors", action="store_true")
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    name = "donors" if args.donors else "gaps" if args.gaps else "forward"
    path = HERE / (name + ".json.gz")
    data = dict(run(args.gaps or args.donors, args.donors))
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if args.record:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
