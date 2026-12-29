"""Check the sender's actual record prefix against both outside clocks."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
release = runpy.run_path(str(HERE / "release.py"))
tickets = release["tickets"]
FLAGS = (False, True)
CASES = release["CASES"] + list(product((11308, 11309), FLAGS, (4, 5), FLAGS, FLAGS))


def read(journal, address):
    """0 knows which neighbouring reader is reporting. No exterior history."""
    kinds = tuple(w["kind"] for w in journal[1:])
    if kinds != ("credit",) * 3 + ("debit",) * 3 + ("credit",) * 2 + ("debit",) * 2:
        return None
    stamps = [w["latestForeignCredit"] for w in journal[1:]
              if w["kind"] == "credit" and w["peer"] == address]
    start, end = stamps
    assert start == 1 and end in (3, 5)
    return 1 + int(end >= 4)


def score():
    raw = gzip.decompress((HERE / "stamps.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "85cc5f33705faad21e2ee62f7d005b543b9fea37e3449c923d851eacd894f780"
    original = {}
    totals = Counter()
    seen = {case: sites for case, sites in release["records"]()}
    for case, (config, body, readings) in zip(CASES, json.loads(raw), strict=True):
        assert tuple(config) == case
        seed, reverse, turns, left, right = case
        assert [peer for peer, *_ in readings] == [11, 3, 5]
        for _, digest, _, prefix in readings:
            assert len(bytes.fromhex(digest)) == 32
            assert [w["version"] for w in prefix] == list(range(11))
            debits = [w["peer"] for w in prefix if w["kind"] == "debit"]
            three, five = readings[1][2], readings[2][2]
            expected = [five, three, readings[0][2], five, three]
            if left == right:
                assert debits == expected
            else:
                # The intervening issue is visible by version eight. An
                # extra receipt can push the fifth issue past version ten.
                assert debits in (expected[:4], expected)
                assert prefix[8]["kind"] == "debit" and prefix[8]["peer"] == five
        answer = [read(prefix, address) for _, _, address, prefix in readings[1:]]
        sites = {int(h): site for h, site in body.items()}
        if case in seen:
            assert sites == seen[case]
        at_three, = tickets["predict"](sites, 3, (1, 2))
        at_five = tickets["counts"](sites[5])[0]
        pulses = at_five[2][0] - at_five[1][0]
        if left != right:
            assert answer == [None, None] and (at_three, pulses) == (2, 1)
            issues = [peers for issue, peers in tickets["clock"]["groups"](sites[0]) if issue]
            assert issues[1] == (5,) and issues[2][0] == 3
            totals["refused"] += 1
            continue
        assert answer == [at_three, pulses] == [2 - left] * 2
        journal = readings[0][-1]
        # The default peer reports during the first intake only.
        assert [w["latestForeignCredit"] for w in journal[1:] if
                w["kind"] == "credit"][-1] == 1
        key = seed, reverse, turns
        if not left:
            original[key] = journal
        else:
            assert original[key] == journal, key
            totals["identical"] += 1
        totals["fresh" if case not in seen else "previous"] += len(answer)
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(score())
