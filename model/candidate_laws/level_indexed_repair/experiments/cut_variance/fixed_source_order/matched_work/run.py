"""Compare native source histories at equal unfinished and previously admitted stock."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from fixed_source_order.measure import (  # noqa: E402
    SEEDS,
    Settlement,
    advance_reserved,
    np,
    paid_words,
    prepare,
    query,
    replace,
    reserve,
    settle,
)


def remaining_homes(prep, baseline):
    """First cut with exactly one available unit at each possible waiting home."""
    bank = reserve(prep, [])
    result = {}
    steps = 0
    while not bank.settled:
        if bank.stock[-1] == baseline.stock[-1] + 1:
            (h,) = np.flatnonzero(bank.a.active & (bank.stock > 1))
            result.setdefault(int(h), steps)
        steps += 1
        advance_reserved(bank, limit=1)
    return result


def study(seed, earlier):
    setup = prepare(202, seed=seed, stock=4, reverse_priority=True)
    cold = Settlement(replace(setup, mask=setup.mask & np.uint8(3))).advance()
    common = settle(cold, [0, 2])
    starts, visits = {}, {}
    for first, last in ((4, 6), (6, 4)):
        prep = reserve(common, [first, last])
        advance_reserved(prep, [first], limit=1)
        while prep.credit[1] == common.credit[1] and not prep.settled:
            advance_reserved(prep, limit=1)
        eligible = bool(prep.credit[1] > common.credit[1])
        advance_reserved(prep, [last], limit=0)
        arm = earlier["arms"][str(first)]
        assert eligible == arm["eligible"]
        assert arm["atAdmission"] == paid_words(common, prep)
        starts[first] = prep
        visits[first] = remaining_homes(prep, common) if eligible else {}
    candidates = set(visits[4]).intersection(visits[6]).difference((45, 66))
    priority = (1, 2, 4, 6)
    ordered = sorted(
        candidates, key=lambda h: (priority.index(h) if h in priority else 4, h)
    )
    out = dict(
        encountered={k: sorted(v) for k, v in visits.items()}, enrolled=ordered, arms={}
    )
    if not ordered:
        return out
    holder = ordered[0]
    for first in (4, 6):
        bank = starts[first]
        advance_reserved(bank, limit=visits[first][holder])
        assert bank.stock[holder] == 2 and bank.stock[-1] == common.stock[-1] + 1
        unmarked = settle(bank, [45])
        out["arms"][first] = dict(
            source=paid_words(common, bank),
            echoes={d: query(bank, d) for d in (0, 3)},
            unmarked=paid_words(bank, unmarked),
        )
    print(seed, len(ordered), holder, flush=True)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    base = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    record = {seed: study(seed, base[str(seed)]) for seed in SEEDS}
    dest = HERE / "books.json.gz"
    packed = json.dumps(record, sort_keys=True, separators=(",", ":")).encode()
    if args.record:
        dest.write_bytes(gzip.compress(packed, mtime=0))
    else:
        assert gzip.decompress(dest.read_bytes()) == packed
