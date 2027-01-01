"""Read 52 directly at 79. Change the supply only after U51."""
from gzip import compress, decompress
from hashlib import sha256
from itertools import islice, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
L = run_path(str(HERE / "acquire.py"))
LAB, BASE, step = L["LAB"], L["BASE"], L["step"]


def release(src, ids, reverse, early, x, y):
    b, cuts, _ = LAB["prepare"](src, ids, reverse, early, {52: 1, 54: 1}, 51)
    u = ids[52]
    assert (cuts["52"], b.stock[u], b.hand[u]) == (272, 3, 1)
    v = ids[16]
    before = int(b.credit[v])
    step(b, {int(u): x, 54: y}, limit=2, reverse=reverse)
    assert b.credit[v] == before+3 and b.words(v)[-1] == 5
    step(b, {int(u): 1-x, 54: 1-y}, reverse=reverse)
    assert b.settled and not b.remaining
    return b


def capture():
    scans = {False: {}, True: {}}
    tagged = BASE["peer_sources"](79, anchor=52)
    for native, other in zip(BASE["S"]["sources"](), tagged, strict=True):
        mesh, rev, name, src, _ = native
        idx, order, label, peer = other
        assert (name, rev) == (label, order)
        if name not in LAB["SHORT"]:
            continue
        BASE["same_books"](src, peer, idx)
        assert (idx[52], idx[79]) == (0, 79)
        panel = {}
        for e, x, y in product((0, 1), repeat=3):
            b = release(src, range(mesh.sink+1), rev, e, x, y)
            twin = release(peer, idx, rev, e, x, y)
            BASE["same_books"](b, twin, idx)
            words = BASE["S"]["P"]["suffix"](b, src.credit+src.debit)
            cuts = {str(u): int(src.credit[u]+src.debit[u]) for u in (52, 79)}
            journals = {str(u): list(islice(twin.journal(idx[u]), cuts[str(u)]+301))
                        for u in (52, 79)}
            front = twin.front[1, src.credit[79]:b.credit[79]].tolist()
            panel[f"{e}/{x}/{y}"] = dict(words=words, loss=int(b.stock[-1]-src.stock[-1]),
                                         cuts=cuts, journals=journals, front=front)
        scans[rev][name] = panel
        print(name, rev, len(panel), flush=True)
    assert scans[False] == scans[True] and set(scans[False]) == LAB["SHORT"]
    return json.dumps(scans[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes a new archive.")
    raw = capture()
    path = HERE / "third.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
