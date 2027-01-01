"""Fork after U8, U14 or U60. Observe the original reply in a 16 and 33 registration."""
from gzip import compress, decompress
from hashlib import sha256
from itertools import islice, product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
BASE, A, step = (LAB[k] for k in ("BASE", "A", "step"))


def run(src, idx, reverse, early, j, x, y):
    cap = {52: 1, 54: 1+int(j == 60)}
    first = {52: x, 54: y}
    rest = {u: cap[u]-first[u] for u in cap if cap[u] > first[u]}
    first = {u: n for u, n in first.items() if n}
    b, before, _ = LAB["prepare"](src, idx, reverse, early, cap, j)
    payment = {str(u): [int(b.stock[u]), int(b.hand[u])] for u in cap}
    h = idx[16]
    mark = int(b.credit[h])
    step(b, first, limit=2, reverse=reverse)
    assert b.credit[h] == mark+3 and b.words(h)[-1] == 5
    after = {str(u): int(b.credit[i]+b.debit[i]-src.credit[i]-src.debit[i])
             for u in (16, 33, 52, 54) for i in (idx[u],)}
    step(b, rest, reverse=reverse)
    assert b.settled and not b.remaining
    return b, dict(before=before, after=after, payment=payment)


def capture(middle):
    scans = {False: {}, True: {}}
    for native, tagged in zip(BASE["S"]["sources"](), BASE["peer_sources"](33), strict=True):
        mesh, reverse, name, src, _ = native
        idx, order, label, peer = tagged
        assert (name, reverse) == (label, order)
        if name not in LAB["SHORT"]:
            continue
        BASE["same_books"](src, peer, idx)
        panel = {"arms": {}}
        sites = set()
        for early, j in product((True, False), (33,) if middle else (8, 14, 60)):
            observed = []
            for x, y in product((0, 1), range(2+int(j == 60))):
                args = reverse, early, j, x, y
                b, cuts = run(src, range(mesh.sink+1), *args)
                twin, other = run(peer, idx, *args)
                assert cuts == other
                BASE["same_books"](b, twin, idx)
                words = BASE["S"]["P"]["suffix"](b, src.credit+src.debit)
                sites.update(map(int, words))
                front = {str(u): twin.front[k, src.credit[u]:b.credit[u]].tolist()
                         for k, u in enumerate((16, 33))}
                prior = int(src.credit[33]+src.debit[33])
                start = prior+cuts["before"]["33"]
                end = prior+cuts["after"]["33"]
                # Include the opening, earlier local grants, peer marks and every
                # visible contact, with the first subsequent issue as delimiter.
                journal = list(islice(twin.journal(33), end+1))
                assert journal[start+1]["kind"] == "credit"
                offset = cuts["before"]["16"]
                w = bytes.fromhex(words["16"])
                k = sum(c >= 3 for c in w[:offset])
                observed.append(front["16"][k+2]-front["16"][k-1])
                key = f'{int(early)}/{j}/{x}/{y}'
                panel["arms"][key] = dict(**cuts, words=words, front=front, journal=journal,
                                          loss=int(b.stock[-1]-src.stock[-1]))
            print(name, reverse, early, j, observed, flush=True)
        panel["opening"] = {str(u): peer.known[idx[u]].tolist() for u in sorted(sites)}
        scans[reverse][name] = panel
    assert scans[False] == scans[True] and set(scans[False]) == LAB["SHORT"]
    return json.dumps(scans[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    middle = "--middle" in sys.argv
    if middle:
        sys.argv.remove("--middle")
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    raw = capture(middle)
    target = HERE / ("middle.json.gz" if middle else "replies.json.gz")
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(target.read_bytes()) == raw
    print(sha256(raw).hexdigest())
