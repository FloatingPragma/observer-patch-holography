"""Read both launches and every subsequent registration on the native bank."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
PLAN = json.loads((HERE / "PREREG.json").read_bytes())


def observe(lab, layout, arm, early, marks, rev):
    ids = lab["IDS"]
    native = lab["N"]
    stock = layout.stock.copy()
    stock[ids] = 1
    hand = layout.hand.copy()
    hand[ids] = PLAN["hands"]
    mask = layout.mask.copy()
    mask[:] = 0
    if marks:
        mask[19], mask[40] = 1, 2
    opening = replace(
        layout, stock=stock, hand=hand, mask=mask, sources=[19, 40] if marks else []
    )
    base = native["Settlement"](opening)
    base.advance(reverse=rev)
    assert base.settled and not any(base.debit)
    bank = native["reserve"](base, list(PLAN[arm]) + [19, 40, 40, 40])

    def read():
        return [bank.words(u).tobytes().hex() for u in ids]

    def pay(funds, limit=-1):
        native["advance_reserved"](bank, funds, limit=limit, reverse=rev)

    prefix = []
    for u in PLAN[arm]:
        pay([u])
        assert bank.settled
        prefix.append(read())
    offer = [19]
    sent = 0
    starts = [int(bank.debit[u]) for u in (19, 40)]
    trace = []
    for _ in range(80):
        pay(offer, 1)
        issue = [int(bank.debit[u]) - k for u, k in zip((19, 40), starts, strict=True)]
        trace.append([offer, read()])
        offer = []
        if sent < 3 and issue[0] >= 1 and issue[1] == sent:
            offer = [40] * (3 if early else 1)
            sent += len(offer)
        if bank.settled and not offer:
            break
    assert bank.settled and not bank.remaining and sent == 3
    return [prefix, trace]


def capture():
    for n, h in PLAN["sha256"].items():
        assert sha256((LAW / n).read_bytes()).hexdigest() == h
    lab = run_path(
        str(run_path(str(LAW / "openwave/clock_crossing/acquire.py"))["SETUP"])
    )
    for pr in (False, True):
        layout = lab["apparatus"](pr)
        for early in (False, True):
            for marks in (False, True):
                for arm in ("A", "B"):
                    args = (lab, layout, arm, early, marks)
                    data = observe(*args, False)
                    assert data == observe(*args, True)
                    yield [pr, early, marks, arm, *data]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates an absent file only.")
    data = json.dumps(list(capture()), separators=(",", ":")).encode()
    print(len(data), sha256(data).hexdigest())
    target = HERE / "records.json.gz"
    if sys.argv[1:]:
        with target.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert decompress(target.read_bytes()) == data
