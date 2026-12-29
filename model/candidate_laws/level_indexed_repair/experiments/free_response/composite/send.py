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


def prepare_arms(level, group, edges, far, priority, collar):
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
    for k, label in enumerate("WUVY"):
        i = ids[group[plan["ROLES"].index(label)]]
        ink.append(i)
        mask[i] = 1 << k
    live = replace(mesh, hand=hand, stock=stock, priority=order, mask=mask, sources=ink)
    return ids, live


def exposure(ids, live, group, near, far, reverse):
    cold = Settlement(live).advance()
    blank = Settlement(replace(live, mask=np.zeros_like(live.mask), sources=[])).advance()
    assert not cold.tape.size and not blank.tape.size
    names = {i: u for u, i in ids.items()}
    donors = dict(zip(plan["ROLES"], group))
    result = []
    for mode, launch in plan["trials"]():
        inputs = [ids[donors[j]] for j in launch]
        bank = whole.reserve(blank if mode == "blank" else cold, inputs)
        if mode == "serial":
            for j in inputs:
                whole.advance_reserved(bank, [j], reverse=reverse)
                assert bank.settled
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


def run():
    for level, group, _, contacts, working in plan["layouts"]():
        for radius in plan["radii"](level):
            edges, near, far = plan["wiring"](group, contacts, working, radius)
            for p in (0, 1):
                def execute(collar):
                    ids, mesh = prepare_arms(level, group, edges, far, p, collar)
                    return exposure(ids, mesh, group, near, far, bool(p))

                data = execute(2)
                if level == 202:
                    assert data == execute(4)
                yield f"{level}/{group[0]}/{radius}/{p}", data
        print(level, group[0], flush=True)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only for a new file.")
    path = HERE / "forward.json.gz"
    raw = json.dumps(dict(run()), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
