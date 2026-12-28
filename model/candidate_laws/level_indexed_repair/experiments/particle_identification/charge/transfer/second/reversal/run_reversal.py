"""Acquire payments and two held work-price panels for the source reversal."""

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
prices = previous["common"]["prices"]
from acquire import Q  # noqa: E402


def apparatus(group):
    s, u, t, _, w, *_, end = group
    (j,) = set(chart(s)) & set(chart(w))
    (h,) = set(chart(s)) - {u, j}
    (k,) = set(chart(j)) - {s, w}
    (x,) = set(chart(u)) - {s, t}
    (n,) = set(chart(h)) - {s} - Q.keys()
    (f,) = set(chart(h)) - {s, n}
    assert Q[f] == 3 - Q[s]
    assert chart(h)[(chart(h).index(n) + 1) % 3] == f
    forbidden = (set(group) | {j, h, k, x, n}) - {end}
    assert f not in forbidden
    queue = deque([(f,)])
    seen = {f}
    while queue:
        path = queue.popleft()
        if path[-1] == end:
            return dict(
                group=group, join=j, helper=h, turn=k, outside=x, neutral=n, path=path
            )
        for v in sorted(chart(path[-1])):
            if v not in seen and v not in forbidden and not physical.drain(v // 2):
                seen.add(v)
                queue.append((*path, v))
    raise AssertionError("The proposed passive return is unreachable.")


def exposure(width, priority, rig, setting, roster):
    s, u, t, b, w, z, p, r, y, end = rig["group"]
    j, h, k, n, path = (
        rig[name] for name in ("join", "helper", "turn", "neutral", "path")
    )
    mesh, ids, _ = assemble(width, priority, False)
    names = {i: v for v, i in ids.items()}
    stock, hand = np.zeros_like(mesh.stock), np.zeros_like(mesh.hand)
    residents = {s, u, b, w, z, p, r, y, k, *path}
    for v in residents:
        stock[ids[v]] = 1
    ready = {
        s: j if setting == "turned" else h,
        u: s,
        t: b,
        b: t,
        w: j,
        z: p,
        p: r,
        r: y,
        y: b,
        j: s,
        h: n,
        k: j,
        end: w,
        **dict(zip(path, path[1:])),
    }
    for v, dest in ready.items():
        hand[ids[v]] = chart(v).index(dest)
        assert mesh.near[ids[v], hand[ids[v]]] == ids[dest]
    cold = physical.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    panel_sites = (s, u, t, b, w, h)
    reference = prices(cold, ids, panel_sites, roster, through_cost=True)
    grants = [s, s if setting == "double" else h] + [u] * 4
    admitted = [ids[v] for v in grants]
    bank = physical.reserve(cold, admitted)
    physical.advance_reserved(bank, admitted, limit=0)
    cuts, panel = [], None
    while not bank.settled and bank.credit[ids[w]] < 2:
        before = bank.credit + bank.debit
        bank.advance(limit=1)
        entries = {}
        for i in np.flatnonzero(bank.debit + bank.credit != before):
            v = names[int(i)]
            doors = chart(v)
            payers = tuple(names[int(k)] for k in bank.priority[i] if k >= 0)
            assert set(payers) == {a for a in doors if not physical.drain(a // 2)}
            assert roster.setdefault(v, (doors, payers)) == (doors, payers)
            words = bank.words(i)[int(before[i]) :]
            for letter in words:
                if letter < 3:
                    assert bank.near[i, letter] == ids[doors[letter]]
            entries[v] = words.tobytes().hex()
        if entries:
            cuts.append(entries)
        if panel is None and bank.credit[ids[w]] == 1:
            panel = prices(bank, ids, panel_sites, roster, through_cost=True)
    assert panel is not None and bank.credit[ids[w]] == 2
    return dict(
        residents=sorted(residents),
        grants=grants,
        cold=reference,
        first=panel,
        cuts=cuts,
    )


def run(width):
    rigs = list(map(apparatus, guides()))
    assert len(rigs) == 6
    rosters = [{}, {}]
    cases = {}
    for i, rig in enumerate(rigs):
        for priority, roster in enumerate(rosters):
            for setting in ("split", "double", "turned"):
                cases[f"{i}/{priority}/{setting}"] = exposure(
                    width, priority, rig, setting, roster
                )
    return dict(rigs=rigs, rosters=rosters, cases=cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a missing archive.")
    data = run(9)
    assert data == run(13)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "36 native exposures. All directional receipts and priced panels agree on both collars."
    )
