"""Two native releases and the subsequent bids on each single-grant start."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
LAB = A["LIB"]
PLAN = "1a17ac2b013eaa1428950ff725cc5959215f2df62abdce1f409cbd8cf9af5999"


def trial(parent, prep, completion, reverse):
    bank = LAB["reserve"](parent, prep + [0, 1] * 192)

    def spend(b, worker):
        start = A["cut"](b)
        LAB["advance_reserved"](b, [worker], reverse=reverse)
        assert b.settled
        return A["since"](b, start)

    setup = [spend(bank, v) for v in prep]

    def release():
        before = A["cut"](bank)
        zero = int(bank.credit[0])
        LAB["advance_reserved"](bank, {1: 96}, limit=0, reverse=reverse)
        while int(bank.credit[0]) - zero < 2:
            assert not bank.settled
            LAB["advance_reserved"](bank, limit=1, reverse=reverse)
        cut = A["cut"](bank)
        log = {
            "0": [int(bank.credit[0]) - zero]
            + [cut[i] - before[i] for i in (0, 32, 33)]
        }
        LAB["advance_reserved"](bank, {0: 96}, reverse=reverse)
        assert bank.settled and all(bank.stock[:38] == 1)
        return [log, A["since"](bank, before)]

    first = release()
    assert first == release() and not bank.remaining
    reports = []
    for bids in [
        [],
        *([v] for v in range(38)),
        *([completion] if len(completion) > 1 else []),
    ]:
        child = LAB["reserve"](bank, bids + [26])
        reports.append([bids, [spend(child, v) for v in [*bids, 26]]])
    return [prep, setup, first, reports]


def capture():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    reader = run_path(str(HERE / "read.py"))
    X = reader["X"]
    rows = []
    for flip in (False, True):
        parent = LAB["Settlement"](
            LAB["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        panel = []
        for prep in [[], *([v] for v in range(38))]:
            hand = parent.hand[:38].tolist()
            if prep:
                hand = X["replay"](hand, X["SLOTS"], prep)[0]
            bids = reader["complete"](hand)
            record = trial(parent, prep, bids, False)
            assert trial(parent, prep, bids, True) == record
            panel.append(record)
        rows.append([flip, A["since"](parent, [0] * 38), panel])
        print("priority", flip, len(panel), flush=True)
    return json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent archive.")
    raw = capture()
    path = HERE / "records.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())
    print(sha256(raw).hexdigest(), len(raw))
