"""Confirm matched late records and the later job at 26 on native copies."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
A = LAB["A"]
K = LAB["LAB"]


def record(cold, p, n, bid, reverse):
    blocks = (
        [[v] for v in p] + [[0, 1] * n] + ([[bid]] if bid is not None else []) + [[26]]
    )
    bank = K["reserve"](cold, sum(blocks, []))
    records = []
    for i, block in enumerate(blocks):
        start = A["cut"](bank)
        if i == 2:
            snaps = []
            for j in range(15):
                K["advance_reserved"](
                    bank, () if j else block, limit=1 if j else 82, reverse=reverse
                )
                snaps.append(
                    [
                        bank.credit[:38].tolist(),
                        bank.debit[:38].tolist(),
                        bank.known[:38].tolist(),
                    ]
                )
            block = ()
        K["advance_reserved"](bank, block, reverse=reverse)
        assert bank.settled and bank.stock[:38].tolist() == [1] * 38
        records.append(A["read"](bank, start))
    assert not bank.remaining
    return [records, snaps]


def capture():
    menu = run_path(str(HERE / "read.py"))["menu"]
    data = []
    for flip in (False, True):
        cold = K["Settlement"](
            K["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        panel = []
        for p, n, bid in menu():
            row = record(cold, p, n, bid, False)
            assert row == record(cold, p, n, bid, True)
            panel.append([p, n, bid, *row])
        data.append([flip, A["read"](cold, [0] * 38), panel])
    return json.dumps(data, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent archive.")
    path = HERE / "books.json.gz"
    raw = capture()
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())
    print(sha256(raw).hexdigest())
