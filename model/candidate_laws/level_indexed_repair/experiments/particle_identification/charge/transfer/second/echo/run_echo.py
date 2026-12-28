"""Mount a passive return from the original target to two source histories."""

from collections import deque
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
previous = runpy.run_path(str(HERE.parent / "run.py"))
chart, physical, assemble, guides = (
    previous[k] for k in ("chart", "physical", "assemble", "guides")
)


def layout(group):
    s, u, t, _, w, *_, end = group
    (join,) = set(chart(s)) & set(chart(w))
    (helper,) = set(chart(s)) - {join, u}
    (turn,) = set(chart(join)) - {s, w}
    (outside,) = set(chart(u)) - {s, t}
    k = chart(join).index(s)
    assert chart(join)[(k + 1) % 3] == turn and chart(join)[(k + 2) % 3] == w
    forbidden = (set(group) | {join, helper, turn}) - {end}
    assert len(set(group) | {join, helper, turn, outside}) == len(group) + 4
    queue = deque([(outside,)])
    seen = {outside}
    while queue:
        path = queue.popleft()
        if path[-1] == end:
            return dict(group=group, join=join, helper=helper, turn=turn, path=path)
        for v in sorted(chart(path[-1])):
            if v not in seen and v not in forbidden and not physical.drain(v // 2):
                seen.add(v)
                queue.append((*path, v))
    raise AssertionError("The terminal lead is unreachable.")


def exposure(width, priority, rig, setting, gap, roster):
    s, u, t, b, w, z, p, r, y, end = rig["group"]
    join, helper, turn, path = (rig[k] for k in ("join", "helper", "turn", "path"))
    mesh, ids, _ = assemble(width, priority, False)
    names = {i: j for j, i in ids.items()}
    stock, hand = np.zeros_like(mesh.stock), np.zeros_like(mesh.hand)
    residents = {s, u, b, w, z, p, r, y, turn, *path[1:]}
    if gap != "intact":
        residents.remove(turn if gap == "K" else end)
    for v in residents:
        stock[ids[v]] = 1
    next_doors = {
        s: chart(s)[(chart(s).index(u) + 1) % 3],
        u: chart(u)[(chart(u).index(s) + int(setting == "turn")) % 3],
        t: b,
        b: t,
        w: join,
        z: p,
        p: r,
        r: y,
        y: b,
        join: s,
        helper: s,
        turn: join,
        end: w,
        **dict(zip(path, path[1:])),
    }
    for j, v in next_doors.items():
        hand[ids[j]] = chart(j).index(v)
        assert mesh.near[ids[j], hand[ids[j]]] == ids[v]
    cold = physical.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    grants = [u if setting == "five" else s] + [u] * 4
    admitted = [ids[v] for v in grants]
    bank = physical.reserve(cold, admitted)
    physical.advance_reserved(bank, admitted, limit=0)
    cuts = []
    while not bank.settled and bank.credit[ids[w]] < 2:
        prior = bank.credit + bank.debit
        bank.advance(limit=1)
        entries = {}
        for i in np.flatnonzero(bank.credit + bank.debit != prior):
            j = names[int(i)]
            sides = chart(j)
            payers = tuple(names[int(k)] for k in bank.priority[i] if k >= 0)
            assert set(payers) == {v for v in sides if not physical.drain(v // 2)}
            assert roster.setdefault(j, (sides, payers)) == (sides, payers)
            words = bank.words(i)[int(prior[i]) :]
            for word in words:
                if word < 3:
                    assert bank.near[i, word] == ids[sides[word]]
            entries[j] = words.tobytes().hex()
        if entries:
            cuts.append(entries)
    return dict(
        grants=grants, residents=sorted(residents), cuts=cuts, cleared=bank.settled
    )


def run(width, held):
    rigs = list(map(layout, guides()))
    assert len(rigs) == 6
    rosters = [{}, {}]
    cases = {}
    for i, rig in enumerate(rigs):
        for priority, roster in enumerate(rosters):
            for setting in ("turn",) if held else ("five", "full"):
                for gap in ("intact",) if held else ("intact", "K", "D"):
                    cases[f"{i}/{priority}/{setting}/{gap}"] = exposure(
                        width, priority, rig, setting, gap, roster
                    )
    return dict(rigs=rigs, rosters=rosters, cases=cases)


def replay(filename, held):
    data = run(9, held)
    assert data == run(13, held)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / filename
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(filename, len(data["cases"]), "scientific records match on both collars.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    replay("held.json.gz", True)
    replay("books.json.gz", False)
