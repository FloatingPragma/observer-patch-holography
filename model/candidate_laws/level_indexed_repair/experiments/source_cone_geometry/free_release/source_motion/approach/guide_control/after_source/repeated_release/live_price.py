"""Buy, read and report C's current work price during a continuing exterior release train."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE / "acquire.py"))
pay, retire = RIG["POWER"], RIG["withdraw"]


def measure(pre, c, loc, reg, words):
    from continuation import advance_reserved, reserve

    observer = 2
    cslot, eslot = loc(c), loc(observer)
    bank = reserve(pre, {eslot: 8, cslot: 6})
    before = pre.stock.copy()
    turns = []

    def job(h):
        payment = pay(bank, loc(h))
        if payment is None:
            return None
        dest = reg(h)["doors"][payment[2] % 8]
        return dest

    def issue_c():
        recipient = job(c)
        if recipient is not None:
            retire(bank, loc(recipient))
        return recipient is not None

    for _ in range(2):
        advance_reserved(bank, {eslot: 4}, limit=0)
        for _ in range(3):
            dest = job(observer)
            assert dest is not None
            if dest == c:
                turns.append(issue_c())
            else:
                retire(bank, loc(dest))
        retire(bank, eslot)
    assert len(turns) == 2 and turns[1]
    # Complete C's first full turn at equal funding and return its original stock.
    advance_reserved(bank, {cslot: 2}, limit=0)
    for _ in range(3 - sum(turns)):
        assert issue_c()
    retire(bank, cslot)
    first = words(pre, bank)
    # A four-grant budget powers a whole three-door turn even at vacancy.
    report = reserve(bank, [])
    if turns[0]:
        report.mask[cslot] |= 16
    advance_reserved(report, {cslot: 4}, limit=0)
    for _ in range(3):
        sent = pay(report, cslot)
        assert sent
        retire(report, loc(reg(c)["doors"][sent[2] % 8]))
    retire(report, cslot)
    report.advance()
    assert report.settled
    assert (before[: bank.a.sink] == report.stock[: bank.a.sink]).all()
    assert (pre.hand == report.hand).all()
    return report, dict(assay=first, report=words(bank, report))


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    out = {}
    for width in (14, 18):
        box = RIG["run"](width, True, False, price_test=measure)
        out[str(width)] = box
    raw = json.dumps(out, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "live.json.gz"
    if "--record" in sys.argv:
        with path.open("xb") as dest:
            dest.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("All source-price assays and subsequent release histories reproduced.")
