"""Fund the return network on matched copies. Keep the first two turns of its books."""
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SOURCE = run_path(str(HERE.parent / "acquire.py"))
R = run_path(str(HERE / "routes.py"))
A = SOURCE["A"]


def capture():
    data = {False: {}, True: {}}
    for mesh, reverse, key, base in SOURCE["openings"]():
        sites = R["targets"](key)
        group = sites | {int(v) for u in sites for v in mesh.near[u]}
        assert all(0 <= i < mesh.sink for i in group)
        for u in sites:
            assert R["ROSTER"][u] == [mesh.near[u].tolist(), mesh.priority[u].tolist()]
        grants = dict.fromkeys(group, 7)
        bank = A["reserve"](base, grants)
        A["advance_reserved"](bank, grants, reverse=reverse)
        assert bank.settled and not bank.remaining
        starts = base.credit+base.debit
        words = {str(u): bank.words(u)[starts[u]:starts[u]+12].tobytes().hex()
                 for u in sorted(sites)}
        data[reverse][key] = {
            "words": words,
            "payers": sorted(group),
            "hands": {str(u): int(base.hand[u]) for u in sorted(sites)},
            "totals": [int(sum(bank.debit-base.debit)), int(sum(bank.credit-base.credit))],
            "settled": bank.fingerprint(),
        }
        print(key, reverse, data[reverse][key]["totals"], flush=True)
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
