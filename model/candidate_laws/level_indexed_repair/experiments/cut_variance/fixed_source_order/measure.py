"""Trigger equal-inventory source orders on a local receipt and run an exterior echo."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parent
sys.path[:0] = [str(CUT / "shared_echo"), str(CUT)]
from echo import events  # noqa: E402
from acquire import (  # noqa: E402
    Settlement,
    advance_reserved,
    np,
    paid_words,
    prepare,
    reserve,
    settle,
)

SEEDS = (1500, 1501, 1502, 1503)
OBS = (26, 43, 45, 66, 68, 95)
Q, B = 8, 16


def sites(bank):
    return {
        str(h): dict(
            near=bank.near[h].tolist(),
            priority=bank.priority[h].tolist(),
            hand=int(bank.hand[h]),
            credit=int(bank.credit[h]),
            debit=int(bank.debit[h]),
            sent=bank.sent[h].tolist(),
        )
        for h in map(int, np.flatnonzero(bank.a.active))
    }


def query(parent, dose):
    bank = reserve(parent, [45] * 3 + [66] * dose)
    assert not np.any(bank.mask & (Q | B))
    bank.mask[45] |= Q
    side = list(parent.near[45]).index(66)
    number = int(parent.sent[45, side]) + 1
    advance_reserved(bank, [45] * 3, limit=1)
    while bank.sent[45, side] < number:
        assert not bank.settled
        advance_reserved(bank, limit=1)
    received = [
        e
        for e in events(bank, parent, 66)
        if e[2:5] == ["receive", 45, [45, side, number]]
    ]
    assert len(received) == 1 and received[0][5] & Q and not received[0][5] & B
    bank.mask[66] |= B
    advance_reserved(bank, [66] * dose)
    assert bank.settled and not bank.remaining
    return {
        str(h): bank.words(h)[int(parent.credit[h] + parent.debit[h]) :].tobytes().hex()
        for h in OBS
    }


def study(seed):
    setup = prepare(202, seed=seed, stock=4, reverse_priority=True)
    cold = Settlement(replace(setup, mask=setup.mask & np.uint8(3))).advance()
    common = settle(cold, [0, 2])
    out = dict(sites=sites(common), sink=common.a.sink, arms={})
    ends = []
    for first, second in ((4, 6), (6, 4)):
        prep = reserve(common, [first, second])
        advance_reserved(prep, [first], limit=1)
        while prep.credit[1] == common.credit[1] and not prep.settled:
            advance_reserved(prep, limit=1)
        eligible = bool(prep.credit[1] > common.credit[1])
        if eligible:
            lead = [e for e in events(prep, common, 1) if e[2] == "receive"]
            assert len(lead) == 1
            assert prep.stock[1] == 2
        advance_reserved(prep, [second], limit=0)
        arm = out["arms"][str(first)] = dict(
            eligible=eligible, atAdmission=paid_words(common, prep)
        )
        arm["early"] = {str(d): query(prep, d) for d in (0, 3)} if eligible else {}
        if eligible:
            reporter = reserve(prep, [])
            reporter.mask[1] |= {4: 4, 6: 8}.get(lead[0][3], 16)
            advance_reserved(reporter)
            answer = next(
                e for e in events(reporter, common, 1) if e[2] == "send" and e[5] & 28
            )
            peer = answer[3]
            assert peer != common.a.sink
            arm["report"] = {
                str(h): reporter.words(h)[int(common.credit[h] + common.debit[h]) :]
                .tobytes()
                .hex()
                for h in (1, peer)
            }
        advance_reserved(prep)
        assert prep.settled and not prep.remaining
        ends.append(prep)
        arm["source"] = paid_words(common, prep)
        if eligible:
            tagged = paid_words(common, reporter)
            assert tagged.keys() == arm["source"].keys() and all(
                [b & 7 for b in bytes.fromhex(tagged[h])]
                == [b & 7 for b in bytes.fromhex(words)]
                for h, words in arm["source"].items()
            )
        arm["late"] = {str(d): query(prep, d) for d in (0, 3)}
        flight = settle(prep, [45])
        arm["flight"] = paid_words(prep, flight)
    left, right = ends
    for field in ("stock", "hand", "sent", "credit", "debit"):
        assert np.array_equal(getattr(left, field), getattr(right, field)), field
    for k in ("flight", "late"):
        assert out["arms"]["4"][k] == out["arms"]["6"][k]
    print(seed, [(h, a["eligible"]) for h, a in out["arms"].items()], flush=True)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    data = json.dumps(
        {s: study(s) for s in SEEDS}, sort_keys=True, separators=(",", ":")
    ).encode()
    dest = HERE / "books.json.gz"
    if args.record:
        dest.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert gzip.decompress(dest.read_bytes()) == data
