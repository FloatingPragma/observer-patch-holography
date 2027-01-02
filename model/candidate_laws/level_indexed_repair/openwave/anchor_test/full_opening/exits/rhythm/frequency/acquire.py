"""Native observer 18 reads every direct report while the loaded stocks discharge."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
LAB = A["LIB"]
PLAN = "72e0c059bfa2f0d3208d97dfb7f0ad5caa91ebbf6a2601bc6f32fe82709e8d3e"


def cases():
    for p in ([], [34], [37], [34, 37], [37, 34], [34, 34], [37, 37]):
        for one, zero in ((240, 240), (402, 240), (240, 402)):
            yield p, one, zero
    for u in range(38):
        if u not in (34, 37):
            for ext in ([], [34], [37]):
                yield [u] + ext, 240, 240


def trial(lab, job, flip, watch):
    prep, one, zero = job
    bank = LAB["reserve"](lab, prep + [1] * one + [0] * zero + [26])

    def pay(money=(), n=-1):
        LAB["advance_reserved"](bank, money, limit=n, reverse=not watch)
        if n < 0:
            assert bank.settled and all(bank.stock[:38] == 1)

    def single(v):
        before = A["cut"](bank)
        pay([v])
        return A["since"](bank, before)

    setup = [single(u) for u in prep]
    before = A["cut"](bank)
    c0 = int(bank.credit[0])
    c11 = int(bank.credit[11])
    d18 = int(bank.debit[18])
    reports = []
    last = before[18]
    loaded = False
    pay({1: one}, 0)
    while not bank.settled and (not loaded or watch):
        pay((), 1)
        if watch:
            pos = int(bank.debit[18] + bank.credit[18])
            if pos > last and (253 if flip else 251) in bank.words(18)[last:pos]:
                reports.append(
                    [int(bank.debit[18]) - d18, int(bank.known[18, 1]) - c11]
                )
            last = pos
        if not loaded and int(bank.credit[0]) - c0 >= 2:
            loaded = int(bank.credit[0]) - c0
            pay({0: zero}, 0)
    assert loaded
    if not bank.settled:
        pay()
    book = A["since"](bank, before)
    probe = single(26)
    assert not bank.remaining
    return [setup, loaded, book, probe], reports


def acquire():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    rows = []
    for flip in (False, True):
        lab = LAB["Settlement"](
            LAB["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        panel = []
        for job in cases():
            a, reports = trial(lab, job, flip, True)
            b, _ = trial(lab, job, flip, False)
            assert a == b
            panel.append([job, a, reports])
        print("priority", flip, len(panel), flush=True)
        rows.append([flip, A["since"](lab, [0] * 38), panel])
    return json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent archive.")
    raw = acquire()
    path = HERE / "records.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, compresslevel=6, mtime=0))
    assert raw == decompress(path.read_bytes())
    print(sha256(raw).hexdigest(), len(raw))
