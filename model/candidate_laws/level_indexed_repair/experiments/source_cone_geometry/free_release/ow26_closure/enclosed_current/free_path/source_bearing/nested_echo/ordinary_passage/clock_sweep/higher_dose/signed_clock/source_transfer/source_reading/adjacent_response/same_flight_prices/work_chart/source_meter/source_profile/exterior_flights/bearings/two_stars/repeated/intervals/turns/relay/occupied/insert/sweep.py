"""Check new budgets on both registered placements without adding another timer."""
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
BUDGETS = [0, 1, 2, 3, 5, 7, 13, 19, 31, 38, 39, 46, 47]


def fingerprint(words):
    return sha256(json.dumps(words, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def capture(budgets):
    panels = {False: {}, True: {}}
    for idx, reverse, name, src in A["peer_sources"]():
        if name == "4,1,1,0,0":
            continue
        data = {}
        for k in budgets:
            row = {}
            for arm in ("early", "late"):
                b, _ = A["run"](src, idx, reverse, arm == "early", k)
                cut = src.credit + src.debit
                words = {str(int(idx[u])): b.words(u)[cut[u]:].tobytes().hex()
                         for u in (b.credit+b.debit > cut).nonzero()[0]}
                marks = b.front[1, src.credit[7]:b.credit[7]].tolist()
                direct = [x for x, code in zip(marks, (op for op in bytes.fromhex(words["7"])
                          if op >= 3), strict=True) if code == 4]
                row[arm] = dict(words=fingerprint(words), direct=direct, marks=fingerprint(marks),
                                loss=int(b.stock[-1]-src.stock[-1]))
            data[str(k)] = row
            pairs = list(zip(row["early"]["direct"], row["late"]["direct"], strict=True))
            print(name, reverse, k, sum(a != b for a, b in pairs),
                  next((a for a, b in pairs if a == b), None), flush=True)
        panels[reverse][name] = data
    assert panels[False] == panels[True]
    return json.dumps(panels[False], sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--bids"], ["--bids", "--record"]):
        raise SystemExit("Enable assertions. Select --bids for the second set, --record to save.")
    bids = "--bids" in sys.argv
    raw = capture(sorted(set(range(39))-set(BUDGETS)) if bids else BUDGETS)
    path = HERE / ("bids.json.gz" if bids else "sweep.json.gz")
    if "--record" in sys.argv and not path.exists():
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print(sha256(raw).hexdigest())
