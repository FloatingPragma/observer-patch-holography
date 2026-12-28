"""Reacquire both new positive-receipt queries on the four calibrated Level 202 donors."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE
sys.path.insert(0, str(PREVIOUS))
from calibration import (
    Settlement,
    advance_reserved,
    arm,
    prepare,
    release,
    reserve,
    version,
)

DONORS = (5, 25, 27, 128)
SETTINGS = ((12, 3), (0, 5))


def capture(first, final, donor):
    ready = release(donor, first)
    assert ready.settled
    assert final in list(ready.a.near[0]) and ready.stock[final] == 1
    dose = [final] * 3
    bank = reserve(ready, dose)
    advance_reserved(bank, dose)
    assert bank.settled
    books = arm(ready, bank, [0])
    row = books["0"]
    words = bytes.fromhex(row["words"])
    # The last released donor has all three ready doors available. No other
    # sender is eligible until the first delivery, so 0 hears from that donor.
    pos, word = next((i, w) for i, w in enumerate(words) if (w & 7) >= 3)
    payer = row["priority"][(word & 7) - 3]
    assert payer == final
    side = list(ready.a.near[final]).index(0)
    before = row["received"][(word & 7) - 3]
    assert before == ready.sent[final, side]
    ordinal = before + 1
    first_receipt = dict(
        payer=payer,
        side=side,
        ordinal=ordinal,
        entry=version(ready, 0) + pos + 1,
        credit=row["credit"] + 1,
        retained5=row["retainedBeaCredit"][0],
        word=word,
    )
    return dict(first=first_receipt, books=books)


def experiment():
    registry = PREVIOUS / "patch-books.json.gz"
    archive = json.loads(gzip.decompress(registry.read_bytes()))["1478"]
    bank = Settlement(prepare(202, seed=1478)).advance()
    assert bank.fingerprint() == archive["cold"]
    rows = {}
    for i in DONORS:
        donor = release(bank, i)
        assert arm(bank, donor, [0, 12]) == archive["branches"][str(i)]["source"]
        rows[i] = {f"{u}+3@{v}": capture(u, v, donor) for u, v in SETTINGS}
    return dict(
        cold=archive["cold"],
        parentSHA256=sha256(registry.read_bytes()).hexdigest(),
        level=202,
        seed=1478,
        donors=DONORS,
        branches=rows,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--record", action="store_true")
    args = ap.parse_args()
    data = experiment()
    raw = json.dumps(data, separators=(",", ":")).encode()
    p = HERE / "held-books.json.gz"
    if args.record:
        p.write_bytes(gzip.compress(raw, mtime=0))
    else:
        assert gzip.decompress(p.read_bytes()) == raw
    for donor, settings in data["branches"].items():
        print(donor, [r["first"] for r in settings.values()])
