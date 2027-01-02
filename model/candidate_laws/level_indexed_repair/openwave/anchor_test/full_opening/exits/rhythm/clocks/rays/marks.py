"""Witness held marks after every native half-service, separately from signed books.

The two origins are the credits at 0 and 11 just before launch. Subtract each
origin and clip at zero. Feed SHA-256 one compact JSON array of 38 [Ada, Bea]
pairs in worker order after each half-service, including the first and last.
There are no separators between arrays. The second digest selects only halves
in which 0 pays. These samples cannot resolve the order within one intake.
"""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parents[1] / "acquire.py"))
L = A["LIB"]


def marks(lab, pair, k, m, setup, pages, reverse, *, dose=3000, stop=960):
    receivers = (3, 5, 11)
    launch = dict.fromkeys((0, 2, 4, 10), dose)
    if not m:
        launch.update(dict.fromkeys(receivers, dose))
    budget = launch.copy()
    if k:
        budget.update(dict.fromkeys(receivers, stop * k // m))
    if pair:
        budget.update({34: 1, 37: 1})
    bank = L["reserve"](lab, budget)
    for v, entry in zip((34, 37) if pair else (), setup, strict=True):
        cut = A["cut"](bank)
        L["advance_reserved"](bank, [v], reverse=reverse)
        assert bank.settled and A["since"](bank, cut) == entry
    assert bank.a.bea == 11
    base = bank.credit[[0, 11]].copy()
    start = A["cut"](bank)
    assert (bank.known[:38] <= base).all()
    L["advance_reserved"](bank, launch, limit=0, reverse=reverse)
    all_halves, arrivals = sha256(), sha256()
    n = halves = 0
    while n < stop:
        payer = int(bank.progress[0]) % 2
        L["advance_reserved"](bank, limit=1, reverse=reverse)
        assert not bank.settled
        halves += 1
        relative = np.maximum(bank.known[:38] - base, 0).tolist()
        sample = json.dumps(relative, separators=(",", ":")).encode()
        all_halves.update(sample)
        if payer == 0:
            arrivals.update(sample)
            n += 1
            if m and n * k % m < k:
                L["advance_reserved"](
                    bank, dict.fromkeys(receivers, 1), limit=0, reverse=reverse
                )
    assert not bank.remaining and A["since"](bank, start) == pages
    return [halves, all_halves.hexdigest(), arrivals.hexdigest()]


def acquire():
    records = json.loads(decompress((HERE / "records.json.gz").read_bytes()))
    output = []
    for flip, cold, group in records:
        lab = L["Settlement"](
            L["prepare"](0, placement=1, seed=1744, stock=4, reverse_priority=flip)
        ).advance()
        assert A["since"](lab, [0] * 38) == cold
        for pair, k, m, (setup, pages) in group:
            expected = marks(lab, pair, k, m, setup, pages, False)
            assert marks(lab, pair, k, m, setup, pages, True) == expected
            output.append([flip, pair, k, m, *expected])
    return json.dumps(output, separators=(",", ":")).encode() + b"\n"


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record only creates an absent archive.")
    raw = acquire()
    path = HERE / "marks.json"
    if sys.argv[1:]:
        with path.open("xb") as output:
            output.write(raw)
    assert path.read_bytes() == raw
    print("All held mark digests agree in both traversals.", sha256(raw).hexdigest())
