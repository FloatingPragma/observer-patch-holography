"""Extend only after the early bracket has closed. Settle both forks in both orders."""
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
S, A = LAB["S"], LAB["A"]
N = 2048
READERS = (7, 16, 18)
LENGTHS = (11+6*N, 8+6*N, 16+6*N)


def capture():
    old = json.loads(decompress((HERE.parent / "books.json.gz").read_bytes()))
    data = {False: {}, True: {}}
    for mesh, reverse, key, src, pair in S["sources"]():
        if key == "4,1,1,0,0":
            continue
        published = old[key]["pilot"]
        b = A["reserve"](src, {u: n + LAB["PILOT"].get(u, 0) + int(u == 7)
                               for u, n in LAB["LATE"].items()})
        cut = src.credit+src.debit
        def suffix(u):
            return b.words(u)[cut[u]:].tobytes()
        A["advance_reserved"](b, LAB["PILOT"], limit=2, reverse=reverse)
        assert suffix(7) == bytes([5]) and not suffix(16)
        A["advance_reserved"](b, {7: 1}, limit=1, reverse=reverse)
        assert LAB["local"](b) == published["receipt"]
        b.advance(limit=1, reverse=reverse)
        assert LAB["local"](b) == published["reply"]
        assert suffix(7) == bytes([5,1,2,4,5])
        A["advance_reserved"](b, LAB["LATE"], limit=2, reverse=reverse)
        assert suffix(7).count(5) == 3
        lengths = [len(suffix(u)) for u in READERS]
        assert lengths == [11, 8, 17], lengths
        assert not b.remaining
        extra = dict.fromkeys(LAB["LATE"], 3*(N+4))
        branch = A["reserve"](b, extra)
        for u in range(mesh.sink):
            if not mesh.active[u]:
                continue
            assert b.words(u).tobytes() == branch.words(u).tobytes()
        b.advance(reverse=reverse)
        assert b.settled and S["P"]["suffix"](b, cut) == published["words"]
        print(key, reverse, "extension at", lengths, "capacity", len(branch.tape), flush=True)
        A["advance_reserved"](branch, extra, reverse=reverse)
        assert branch.settled and not branch.remaining
        words = {str(u): branch.words(u)[cut[u]:cut[u]+n].tobytes().hex()
                 for u, n in zip(READERS, LENGTHS, strict=True)}
        totals = [int(sum(branch.debit-src.debit)), int(sum(branch.credit-src.credit))]
        data[reverse][key] = dict(words=words, cut=lengths, totals=totals,
                                  settled=branch.fingerprint())
        print(key, reverse, totals, flush=True)
    assert data[False] == data[True]
    return json.dumps(data[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive.")
    raw = capture()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
