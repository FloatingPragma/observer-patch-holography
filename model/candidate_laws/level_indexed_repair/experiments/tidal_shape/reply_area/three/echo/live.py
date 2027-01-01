"""Re-open copies of each cleared echo trial for the independent paid survey."""

from gzip import compress, decompress
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent


def buy(native, prep, ids, initial, reverse):
    bank = native["Settlement"](prep).advance(reverse=reverse)
    assert bank.settled
    words = [bytes.fromhex(v) for v in initial]
    assert all(bank.words(u).tobytes() == v for u, v in zip(ids, words, strict=True))
    purchases = {}
    for i in (12, 1, 0, 3):
        for dose in (5894, 5893):
            grants = {ids[i]: dose}
            clone = native["reserve"](bank, grants)
            native["advance_reserved"](clone, grants, reverse=reverse)
            assert clone.settled and not clone.remaining
            assert clone.stock[prep.sink] == 24000 + dose
            tail = []
            for u, v in zip(ids, words, strict=True):
                w = clone.words(u).tobytes()
                assert w.startswith(v) and clone.stock[u] == 1
                tail.append(w[len(v) :].hex())
            purchases[f"{i}-{dose}"] = tail
    return purchases


def collect():
    native = run_path(str(HERE.parent / "acquire.py"))
    cases = []
    for r in json.loads(decompress((HERE / "returns.json.gz").read_bytes())):
        if r["kind"] == "work":
            continue
        native["SITES"][202] = r["sites"][:12]
        a, ids = native["setup"](202, r["priority"], "long", r["sites"][12:])
        a.stock[ids[-1]] = 24001
        answer = buy(native, a, ids, r["words"], False)
        assert answer == buy(native, a, ids, r["words"], True)
        cases.append(dict(sites=ids, priority=r["priority"], purchases=answer))
    return json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Optional --record writes once.")
    raw = collect()
    path = HERE / "live.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, compresslevel=5, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print("All four copies and their controls reproduced in both traversals.")
