"""Can 104 change the elapsed count while preserving the report on the same return?"""
from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
R = run_path(str(HERE / "read.py"))
step = A["step"]


def capture():
    original = R["data"]()
    cases = {}
    for ids, rev, name, src in A["BASE"]["peer_sources"](75):
        if name not in original:
            continue
        earlier = original[name]["25/1"]
        cut = A["prepare"](src, ids, rev, 1, 25)
        initial = {v: A["index"](cut, ids[v]) for v in (16, 75, 104)}
        reference, trial = {}, {}
        for (s, m), z in product(((0, 0), (0, 1), (1, 1), (2, 1)), range(2)):
            key = f"{s}/{m}/{z}"
            grants = Counter({48: s, 75: m, 81: z})
            b = A["reserve"](cut, A["BUDGET"] + Counter({104: 2}))
            step(b, {**grants, 54: 1}, limit=4, reverse=rev)
            assert 247 <= b.credit[0] <= 248
            assert b.words(0)[initial[16]+10] == 4
            group = {}
            for n in range(3):
                bank = A["reserve"](b, {})
                step(bank, {104: n}, limit=3, reverse=rev)
                words = {str(v): bank.words(ids[v])[initial[v]:].tobytes().hex()
                         for v in initial}
                readers = {}
                for u in (16, 75):
                    first = earlier["arms"][key]["journals"][str(u)]["prefix"]
                    book = A["journal"](bank, ids[u], initial[u], A["index"](bank, ids[u]))
                    assert first == book["prefix"]
                    readers[str(u)] = book["events"]
                group[str(n)] = dict(words=words, events=readers)
                step(bank, (A["BUDGET"]-grants)+Counter({104: 2-n}), reverse=rev)
                assert bank.settled and not bank.remaining
                for attr in ("sent", "stock", "hand"):
                    raw = getattr(bank, attr).tobytes()
                    assert reference.setdefault(attr, raw) == raw
            trial[key] = group
        assert cases.setdefault(name, trial) == trial
        print(name, rev, flush=True)
    assert set(cases) == set(original)
    return A["dump"](cases)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive once.")
    raw = capture()
    path = HERE / "side.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
