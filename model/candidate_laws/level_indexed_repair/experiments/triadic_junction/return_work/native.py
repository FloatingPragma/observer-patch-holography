"""Reacquire the work and clock comparisons with the reference service kernel."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire import Settlement, advance_reserved, books, prepare, reserve  # noqa: E402
from layout import CHART, DATA, SITES  # noqa: E402
from repair import setups  # noqa: E402

RIM = tuple(range(32, 38))


def release(parent, grants, reverse):
    child = reserve(parent, grants)
    advance_reserved(child, grants, reverse=reverse)
    assert child.settled
    return child, books(child, parent.credit + parent.debit)


def trial(a, target, bit, reverse):
    hands = dict(setups())["16"]
    hand, stock, mask = a.hand.copy(), a.stock.copy(), a.mask * 0
    for u in SITES:
        hand[u] = hands.get(u, next(k for k, v in enumerate(CHART[u]) if v is not None))
    hand[27] = CHART[27].index(target)
    mask[3] = bit
    stock[[7, 19]] = 0
    calibration = stock.copy()
    calibration[[9, 27]] = 3
    calibration[24] = 2
    calibration[[4, 6, 16, 33, 36]] = 0
    scout = Settlement(replace(a, stock=calibration, hand=hand, mask=mask))
    zero = scout.credit + scout.debit
    scout.advance(reverse=reverse)
    out = {"pilot": books(scout, zero)}
    restored, out["calibrated"] = release(scout, (3, 5), reverse)
    stock[[3, 5]] += 1
    cut = Settlement(replace(a, stock=stock, hand=hand, mask=mask)).advance(
        reverse=reverse
    )
    out["miss"] = books(cut, zero)
    assert out["miss"] == out["calibrated"]
    first, out["first"] = release(cut, [16], reverse)
    end, out["second"] = release(first, [16], reverse)
    count = int((first.debit - cut.debit).sum())
    out["cuts"] = []
    # One grant travels as one payment per active half after the first idle half.
    for k in range(count + 1):
        child = reserve(cut, [16, 16])
        advance_reserved(child, [16], limit=k + 1 if k else 0, reverse=reverse)
        assert int((child.debit - cut.debit).sum()) == k
        prefix = books(child, cut.credit + cut.debit)
        before = child.credit + child.debit
        advance_reserved(child, [16], reverse=reverse)
        assert child.settled
        out["cuts"].append([prefix, books(child, before)])
        if k == 0:
            together = child

    # Trigger strictly from 5's incoming record. The external controller
    # supplies permission to fund a station at the indicated committed cut.
    child = reserve(cut, [16, 5])
    advance_reserved(child, [16], limit=0)
    slot = a.priority[5].tolist().index(8)
    for _ in range(count + 1):
        advance_reserved(child, limit=1, reverse=reverse)
        if child.credit[5] > cut.credit[5] and int(child.words(5)[-1]) % 8 == 3 + slot:
            break
    else:
        raise AssertionError("No arrival at 5 from 8")
    before = child.credit + child.debit
    prefix = books(child, cut.credit + cut.debit)
    advance_reserved(child, [5], reverse=reverse)
    assert child.settled
    out["local"] = [prefix, books(child, before)]
    out["witness"] = []
    for bank in (together, end):
        _, witness = release(bank, [19], reverse)
        out["witness"].append(witness)
    # Predict from 27's own pilot and test on the same continuing preparation.
    for bank, tag in [(restored, "pilotSerial"), (restored, "pilotTogether")]:
        batches = [(16,), (16,)] if tag == "pilotSerial" else [(16, 16)]
        out[tag] = []
        for grant in batches:
            bank, page = release(bank, grant, reverse)
            out[tag].append(page)
    if target == 24:
        return out

    if target == 16:
        matched, out["complete"] = release(first, [27], reverse)
        alternate, out["alternate"] = release(cut, [16, 27], reverse)
        side, inward = release(cut, [27], reverse)
        swapped, outward = release(side, [16], reverse)
        out["swap"] = [inward, outward]
    else:
        matched = end
    out["next"] = {str(u): release(matched, [u], reverse)[1] for u in SITES}
    # All six collection links are separately observable at their paying ends.
    out["cycles"] = {}
    for tag, bank in (("matched", matched), ("serial", end), ("together", together)):
        out["cycles"][tag] = []
        for _ in range(2):
            bank, page = release(bank, RIM, reverse)
            out["cycles"][tag].append(page)
    return out


def acquire(reverse, priority):
    a = prepare(
        0, placement=1, seed=1879, stock=1, reverse_priority=priority == "reversed"
    )
    assert a.priority[:38].tolist() == DATA[priority]["priority"]
    return {str(t): [trial(a, t, bit, reverse) for bit in (0, 1)] for t in (16, 36, 24)}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    data = {}
    for p in ("ordinary", "reversed"):
        data[p] = acquire(False, p)
        assert acquire(True, p) == data[p]
        print(p, "both traversals agree", flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
