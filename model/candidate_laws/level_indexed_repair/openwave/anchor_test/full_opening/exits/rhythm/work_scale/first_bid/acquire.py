"""Compare all 38 first bids against equal-funding releases. Retrospective."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parents[1] / "frequency/acquire.py"))
A, LAB = F["A"], F["LAB"]


def case(lab, prep, bid, flip, reverse, batches=((26,), (13,), (16,))):
    probes = [u for batch in batches for u in batch]
    bank = LAB["reserve"](lab, prep + [1, 0] * 240 + bid + probes)

    def pay(money=(), n=-1):
        LAB["advance_reserved"](bank, money, limit=n, reverse=reverse)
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
    pay({1: 240}, 0)
    while not bank.settled:
        pay((), 1)
        pos = int(bank.debit[18] + bank.credit[18])
        if pos > last and (253 if flip else 251) in bank.words(18)[last:pos]:
            reports.append([int(bank.debit[18]) - d18, int(bank.known[18, 1]) - c11])
        last = pos
        if not loaded and int(bank.credit[0]) - c0 >= 2:
            loaded = int(bank.credit[0]) - c0
            pay({0: 240}, 0)
    assert loaded
    book = A["since"](bank, before)
    bids = [single(u) for u in bid]
    lane = int(bank.progress[0] % 2)
    sample = []
    for batch in batches:
        cut = A["cut"](bank)
        pay(batch)
        sample.append(A["since"](bank, cut))
    assert not bank.remaining
    return [prep, setup, loaded, book, reports, bid, bids, lane, sample]


def acquire():
    out = []
    for flip in (False, True):
        lab = LAB["Settlement"](
            LAB["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        panel = []
        for u in range(38):
            twin = ([18], [36]) if u == 18 else ([36, u], [])
            for prep, bid in (([36], [u]), twin):
                row = case(lab, prep, bid, flip, False)
                assert row == case(lab, prep, bid, flip, True)
                panel.append(row)
        controls = []
        for batches in ([[11, 18]], [[11], [18]], [[18], [11]]):
            for prep, bid in (([36], [33]), ([36, 33], [])):
                row = case(lab, prep, bid, flip, False, batches)
                assert row == case(lab, prep, bid, flip, True, batches)
                assert row[:-1] == panel[66 + int(not bid)][:-1]
                controls.append(row[-1])
        out.append([flip, A["since"](lab, [0] * 38), panel, controls])
        print("priority", flip, "releases", len(panel), flush=True)
    return json.dumps(out, sort_keys=True, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent archive.")
    raw = acquire()
    path = HERE / "paths.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(compress(raw, compresslevel=6, mtime=0))
    assert raw == decompress(path.read_bytes())
    print(sha256(raw).hexdigest(), len(raw))
