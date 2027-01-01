"""Change the neighbours' supply after a specified local receipt at 16."""
from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
A, P, step = (BASE[k] for k in ("A", "P", "step"))
SHORT = {"3,3,0,0,0", "4,0,1,0,1"}


def prepare(src, idx, reverse, early, extra, j=86, *, grant33=None):
    second = dict(P["LATE"])
    if grant33 is not None:
        second[33] = grant33
    second[33] += int(not early)
    grants = [P["PILOT"], {7: 2, 33: 1+early}, {} if early else {16: 1},
              second, {16: 1} if early else {}, extra]
    batches = [Counter({int(idx[u]): n for u, n in g.items()}) for g in grants]
    b = A["reserve"](src, sum(batches, Counter()))
    for g, n in zip(batches[:-1], (2, 1, 1, 1, 1), strict=True):
        step(b, g, limit=n, reverse=reverse)
    u = int(idx[16])
    trigger = int(src.credit[u]+src.debit[u]) + 6*(j+1) + early
    while b.credit[u]+b.debit[u] < trigger:
        assert not b.settled
        step(b, limit=1, reverse=reverse)
    assert b.credit[u]+b.debit[u] == trigger and b.words(u)[-1] == 5
    cuts = {str(v): int(b.credit[i]+b.debit[i]-src.credit[i]-src.debit[i])
            for v in (7, 16, 29, 33, 52, 54) for i in (idx[v],)}
    return b, cuts, batches[-1]


def release(src, idx, reverse, early, full):
    extra = dict.fromkeys((7, 29, 52, 54) if full else (7, 29), 255)
    b, cuts, batch = prepare(src, idx, reverse, early, extra)
    step(b, batch, reverse=reverse)
    assert b.settled and not b.remaining
    return b, cuts


def capture():
    panels = {False: {}, True: {}}
    for native, tagged in zip(BASE["S"]["sources"](), BASE["peer_sources"](), strict=True):
        mesh, reverse, name, src, _ = native
        idx, order, label, peer = tagged
        assert (name, reverse) == (label, order)
        if name not in SHORT:
            continue
        BASE["same_books"](src, peer, idx)
        panel = {"sink": int(mesh.sink), "arms": {}}
        plain = np.arange(mesh.sink+1)
        sites = set()
        for early in (True, False):
            for full in (True, False):
                b, cuts = release(src, plain, reverse, early, full)
                twin, other = release(peer, idx, reverse, early, full)
                assert cuts == other
                BASE["same_books"](b, twin, idx)
                words = BASE["S"]["P"]["suffix"](b, src.credit+src.debit)
                sites.update(map(int, words))
                fronts = {str(u): twin.front[side, src.credit[u]:b.credit[u]].tolist()
                          for side, u in enumerate((16, 7))}
                key = ("early" if early else "late") + ("-full" if full else "-control")
                panel["arms"][key] = dict(words=words, front=fronts, cuts=cuts,
                                          loss=int(b.stock[-1]-src.stock[-1]))
                print(name, reverse, key, cuts, len(words), len(words["33"])//2, flush=True)
        panel["opening"] = {str(u): [int(src.stock[u]), int(src.hand[u]), int(src.credit[u]),
                                      int(src.debit[u]), src.known[u].tolist(),
                                      peer.known[idx[u]].tolist()] for u in sorted(sites)}
        panel["roster"] = {str(u): [mesh.near[u].tolist(), mesh.priority[u].tolist()]
                           for u in sorted(sites)}
        panels[reverse][name] = panel
    assert set(panels[False]) == SHORT and panels[False] == panels[True]
    return json.dumps(panels[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive once.")
    raw = capture()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
