"""Acquire the nine grants as one batch. Keep all signed pages through the last cut."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parents[1] / "acquire.py"))
LAB = A["LIB"]


def trial(lab, x, reverse):
    funds = dict.fromkeys((0, 10, 12, 14, 16, 17, 22, 24, x), 2199)
    bank = LAB["reserve"](lab, funds)
    LAB["advance_reserved"](bank, funds, limit=1466, reverse=reverse)
    assert bank.progress[0] - lab.progress[0] == 1466
    assert not bank.remaining and not bank.settled
    assert bank.stock.sum() - lab.stock.sum() == 9 * 2199
    pages = A["since"](bank, A["cut"](lab))
    assert len(pages) == 38
    return pages


def acquire():
    rows = []
    for flip in (False, True):
        opening = LAB["prepare"](
            0, placement=1, seed=1744, stock=4, reverse_priority=flip
        )
        lab = LAB["Settlement"](opening).advance()
        assert lab.settled and all(lab.stock[:38] == 1)
        panel = []
        for x in (15, 35, 28, 31):
            pages = trial(lab, x, False)
            assert pages == trial(lab, x, True)
            panel.append([x, pages])
        rows.append([flip, A["since"](lab, [0] * 38), panel])
    return json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record only creates an absent archive.")
    raw = acquire()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as output:
            output.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
    print("Both traversals match in both priorities.", sha256(raw).hexdigest())
