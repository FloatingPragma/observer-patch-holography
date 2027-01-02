"""Reply to payment B at 18. See PULSE_RETURN.md."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RHYTHM = HERE.parents[2] / "openwave/anchor_test/full_opening/exits/rhythm"


def trial(lab, base, prep, turn, load, bid, reverse):
    bank = lab["reserve"](base, list(prep) + [1] * load + [0] * 264 + [18] * abs(bid))

    def advance(batch=(), limit=-1):
        lab["advance_reserved"](bank, batch, limit=limit, reverse=reverse)

    for u in prep:
        advance([u])
        assert bank.settled
    c, d = bank.credit.copy(), bank.debit.copy()
    assert bank.a.bea == 11
    slot = list(bank.a.priority[18]).index(11)
    reports = []
    loaded = given = False
    advance({1: load}, 0)
    while bank.debit[18] - d[18] < 136 + 12 * turn:
        assert not bank.settled
        old = int(bank.credit[18])
        advance(limit=1)
        if bank.credit[18] > old:
            start = int(bank.debit[18]) + old
            if 251 + slot in bank.words(18)[start:]:
                reports.append(
                    [int(bank.debit[18] - d[18]), int(bank.known[18, 1] - c[11])]
                )
                k = 51 + 5 * turn
                if len(reports) == k:
                    assert reports[-1][1] - reports[-2][1] == 5
                if len(reports) == k + int(bid < 0):
                    given = True
                    if bid:
                        cut = int(bank.debit[18] + bank.credit[18])
                        advance({18: abs(bid)}, 0)
                        assert bank.funding_log[18, cut] == (abs(bid),)
        if not loaded and bank.credit[0] - c[0] >= 2:
            loaded = True
            advance({0: 264}, 0)
    assert loaded and given and not bank.remaining
    pages = {str(v): bank.words(v)[c[v] + d[v] :].tobytes().hex() for v in range(38)}
    # 0's own credit and the reported credit of 11 on each direct receipt.
    incoming = 251 + list(bank.a.priority[0]).index(11)
    at_zero = []
    credit = 0
    for op in bytes.fromhex(pages["0"]):
        if op >= 251:
            credit += 1
            if op == incoming:
                at_zero.append([credit, int(bank.front[0, c[0] + credit - 1] - c[11])])
    return [pages, reports, at_zero]


def capture():
    lab = run_path(str(RHYTHM / "frequency/exchange/acquire.py"))["LAB"]
    starts = ((37,), (33, 37), (37, 33), (34, 37), (37, 34))
    for flip in (False, True):
        op = lab["prepare"](0, placement=1, stock=4, seed=1744, reverse_priority=flip)
        bases = [lab["Settlement"](op).advance(reverse=r) for r in (False, True)]
        cold = [{str(v): b.words(v).tobytes().hex() for v in range(38)} for b in bases]
        assert cold[0] == cold[1]
        cases = []
        for args in product(starts, (0, 6), (264, 426), (0, 1, 2, -2)):
            result = trial(lab, bases[0], *args, False)
            assert result == trial(lab, bases[1], *args, True)
            cases.append([*args, result])
        yield [flip, cold[0], cases]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record writes an absent archive.")
    raw = json.dumps(list(capture()), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = HERE / "pulse_return.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert raw == decompress(path.read_bytes())
