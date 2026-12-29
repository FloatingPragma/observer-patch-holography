"""Continue the exact two-inlet optical trials using the receiver's own admissions."""

from collections import Counter
from contextlib import contextmanager
from pathlib import Path
from runpy import run_path
import argparse
import gzip
import json

import numpy as np


HERE = Path(__file__).resolve().parent
SPEED = run_path(str(HERE.parent / "acquire.py"))
LAB = SPEED["LAB"]
J, X, R = SPEED["J"], SPEED["X"], SPEED["RECEIVER"]
TAG = 16
BUDGET = 12


@contextmanager
def capture_continuation():
    """Expose the very bank advanced by the original exposure, without changing it."""
    reserve = LAB["reserve"]
    calls = []

    def capture(*args, **kwargs):
        bank = reserve(*args, **kwargs)
        calls.append(bank)
        return bank

    LAB["reserve"] = capture
    try:
        yield calls
    finally:
        LAB["reserve"] = reserve


def words_after(bank, old, ids):
    now = bank.credit + bank.debit
    by_index = {i: h for h, i in ids.items()}
    return {
        str(by_index[i]): bank.words(i)[old[i] :].tobytes().hex()
        for i in np.flatnonzero(now != old)
    }


def follow(parent, ids, qualified, charts, marked):
    r, j = ids[R], ids[J]
    bank = LAB["reserve"](parent, [r] * BUDGET)
    assert not bank.mask.any()
    if qualified and marked:
        bank.mask[r] |= TAG
    start = [int(bank.credit[k]) for k in (j, r)]
    inspector = {i: h for h, i in ids.items()}
    stages = []
    for n in range(BUDGET + 1):
        old = bank.credit + bank.debit
        before_loss = int(bank.stock[bank.a.sink])
        if n == 0:
            bank.advance()
        else:
            LAB["admit"](bank, [r])
        assert bank.settled
        changed = words_after(bank, old, ids)
        for key in changed:
            i = ids[int(key)]
            near = [inspector.get(int(v)) for v in bank.a.near[i]]
            inbound = [inspector.get(int(v)) for v in bank.priority[i]]
            charts[key] = [near, inbound]
        stages.append([changed, int(bank.stock[bank.a.sink]) - before_loss])
        if bank.credit[j] > start[0]:
            break
    return stages


def stripped(stages):
    return [
        [
            {h: bytes(w % 8 for w in bytes.fromhex(s)).hex() for h, s in words.items()},
            loss,
        ]
        for words, loss in stages
    ]


def take(width):
    original = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    rows = {}
    for name, sourcebook in original.items():
        sense, arm, reverse, source, ref = name.split("/")
        sense, reverse, ref = int(sense), int(reverse), int(ref)
        if width >= 12 and (sense != 1 or reverse != 0):
            continue
        _, ids, _ = SPEED["mount"](width, sense, "flight", "V-first")
        with capture_continuation() as banks:
            row = SPEED["exposure"](width, sense, arm, reverse, source, ref)
        assert json.loads(json.dumps(row)) == sourcebook
        (bank,) = banks
        intake = bank.words(ids[R]).tobytes()
        assert all(3 <= w < 6 for w in intake)
        parents = [int(bank.priority[ids[R], w - 3]) for w in intake]
        joined = Counter(parents) == Counter(
            (ids[SPEED["SCIENCE"][-2]], ids[SPEED["CLOCKS"][arm][-2]])
        )
        chart = {}
        raw = follow(bank, ids, joined, chart, False)
        tagged = follow(bank, ids, joined, chart, True)
        assert stripped(tagged) == raw
        rows[name] = {
            "start": [int(bank.credit[ids[h]]) for h in (J, R)],
            "qualified": joined,
            "stages": tagged,
            "charts": chart,
        }
        print(width, name, len(tagged) - 1, flush=True)
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("width", type=int, choices=(8, 9, 12, 18))
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = take(args.width)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / f"collar-{args.width}.json.gz"
    if args.record:
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(f"All {len(data)} original races matched at width {args.width}.")
