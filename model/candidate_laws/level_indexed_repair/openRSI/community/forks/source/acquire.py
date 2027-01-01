"""Continue the original release without disconnecting the feeder."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
from continuation import reserve, advance_reserved  # noqa: E402


def trials(reverse, traversal, original):
    a, ids = A["setup"](True, reverse)
    parent = A["Settlement"](a).advance(reverse=traversal)
    assert parent.settled and original["sites"] == ids
    words = [parent.words(u).tobytes() for u in ids]
    assert original["words"] == [x.hex() for x in words[:-4]]
    assert original["feeder"] == [sha256(x).hexdigest() for x in words[-4:]]
    trials = []
    for left, right in ((1072, 1534), (3272, 547), (1071, 1534), (1072, 1533)):
        funds = {38: left, 33: right}
        child = reserve(parent, funds)
        advance_reserved(child, funds, reverse=traversal)
        assert child.settled and not child.remaining
        assert child.stock[a.sink] == 14000000 + left + right
        assert all(child.stock[u] == 1 for u in ids)
        suffix = []
        for u, old in zip(ids, words, strict=True):
            new = child.words(u).tobytes()
            assert new.startswith(old)
            suffix.append(new[len(old) :].hex())
        assert all(
            parent.words(u).tobytes() == x for u, x in zip(ids, words, strict=True)
        )
        trials.append([left, right, suffix])
    return [[x.hex() for x in words[-4:]], trials]


def collect():
    raw = decompress((HERE.parent / "doors.gz").read_bytes())
    assert sha256(raw).hexdigest() == run_path(str(HERE.parent / "read.py"))["DIGEST"]
    records = []
    for r in json.loads(raw):
        if not r["extended"]:
            continue
        bank = trials(r["reverse"], False, r)
        assert bank == trials(r["reverse"], True, r)
        records.append(bank)
        print("Priority", r["reverse"], "both traversals agree", flush=True)
    return json.dumps(records, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record for first capture only.")
    data = collect()
    path = HERE / "work.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(data, compresslevel=6, mtime=0))
    assert data == decompress(path.read_bytes())
    print(sha256(data).hexdigest())
