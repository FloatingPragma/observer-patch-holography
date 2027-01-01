"""Move one receipt through a direct return. Register 7 and 16 on a passive copy."""
from collections import Counter
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parents[1] / "acquire.py"))
S, A = P["S"], P["A"]
step = A["advance_reserved"]


def peer_sources(peer=7, *, anchor=16):
    """Register the even anchor and peer by swapping whole homes, preserving lanes and doors."""
    a = A["prepare"](202, seed=1477)
    idx = np.arange(a.sink+1, dtype=np.int32)
    assert anchor in (16, 52, 54, 104, 176) and peer not in (0, 1, anchor, anchor+1)
    idx[[0, 1, anchor, anchor+1]] = [anchor, anchor+1, 0, 1]
    stock = np.zeros_like(a.stock)
    stock[list(A["layers"](a))] = 1
    names = a.names.copy()
    home = anchor // 2
    names[0], names[home] = names[home], names[0]
    priority = a.priority[idx]
    remap = replace(a, names=names, bea=peer, sources=[int(idx[u]) for u in a.sources],
                    near=idx[a.near[idx]], priority=np.where(priority < 0, -1, idx[priority]),
                    stock=stock[idx], mask=np.zeros_like(stock, dtype=np.uint8),
                    hand=a.hand[idx], active=a.active[idx])
    quiet = A["Settlement"](remap).advance()
    for reverse in (False, True):
        start, _ = S["E"]["shot"](quiet, 5, 97, reverse=reverse)
        mid = A["reserve"](start, {9: 1, 18: 1})
        step(mid, [9], limit=0)
        while mid.credit[18] == start.credit[18]:
            assert not mid.settled
            step(mid, limit=1, reverse=reverse)
        step(mid, [18], reverse=reverse)
        opened, _ = S["E"]["shot"](mid, anchor, 1, reverse=reverse)
        for case in S["P"]["DESIGN"]["CASES"]:
            label = S["P"]["DESIGN"]["FLIGHTS"]["label"](case)
            grants = {u: n for u, n in zip((5, 12, 25, 35, 27), case, strict=True) if n}
            source, _, _ = S["E"]["spend"](opened, grants, reverse)
            yield idx, reverse, label, source


def same_books(a, b, idx):
    for field in ("credit", "debit", "hand", "sent", "stock", "mask", "page"):
        assert np.array_equal(getattr(a, field), getattr(b, field)[idx]), field
    for u in np.flatnonzero(a.credit+a.debit):
        assert np.array_equal(a.words(u), b.words(idx[u]))
    assert not a.mask.any()


def run(src, idx, reverse, early, k=48):
    def remap(grants):
        return Counter({int(idx[u]): n for u, n in grants.items()})
    launch = {7: 2, 33: 2 if early else 1}
    extra = {} if early else {16: 1}
    second = dict(P["LATE"])
    second[33] = k + int(not early)
    balance = {16: 1} if early else {}
    batches = list(map(remap, (P["PILOT"], launch, extra, second, balance)))
    b = A["reserve"](src, sum(batches, Counter()))
    readings = []
    for grant, count in zip(batches, [2, 1, 1, 1, 1], strict=True):
        step(b, grant, limit=count, reverse=reverse)
        readings.append({str(u): [int(b.credit[idx[u]]), int(b.debit[idx[u]]),
                                  int(b.stock[idx[u]]), b.known[idx[u]].tolist()]
                         for u in (7, 16, 33)})
    step(b, reverse=reverse)
    assert b.settled and not b.remaining
    return b, readings


def capture():
    panels = {False: {}, True: {}}
    for native, tagged in zip(S["sources"](), peer_sources(), strict=True):
        mesh, reverse, key, src, _ = native
        idx, order, name, peer = tagged
        assert (name, order) == (key, reverse)
        same_books(src, peer, idx)
        plain = np.arange(mesh.sink+1)
        cut = src.credit+src.debit
        panel = {"sink": int(mesh.sink), "arms": {}}
        sites = set()
        for arm in ("early", "late"):
            b, ordinary = run(src, plain, reverse, arm == "early")
            twin, registered = run(peer, idx, reverse, arm == "early")
            same_books(b, twin, idx)
            words = S["P"]["suffix"](b, cut)
            sites.update(map(int, words))
            fronts = {str(u): twin.front[side, src.credit[u]:b.credit[u]].tolist()
                      for side, u in enumerate((16, 7))}
            panel["arms"][arm] = dict(words=words, front=fronts, ordinary=ordinary,
                                       registered=registered, loss=int(b.stock[-1]-src.stock[-1]))
            print(key, reverse, arm, [list(bytes.fromhex(words[str(u)])[:14]) for u in (7,16,33)],
                  fronts["7"][:6], flush=True)
        panel["opening"] = {str(u): [int(src.stock[u]), int(src.hand[u]), int(src.credit[u]),
                                      int(src.debit[u]), src.known[u].tolist(),
                                      peer.known[idx[u]].tolist()] for u in sorted(sites)}
        panel["roster"] = {str(u): [mesh.near[u].tolist(), mesh.priority[u].tolist()]
                           for u in sorted(sites)}
        panels[reverse][key] = panel
    assert panels[False] == panels[True]
    return json.dumps(panels[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes the archive once.")
    raw = capture()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
