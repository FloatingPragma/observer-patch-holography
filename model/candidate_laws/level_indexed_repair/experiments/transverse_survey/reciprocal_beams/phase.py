"""Check how moving one source grant changes the launch that reaches a distant end."""

from argparse import ArgumentParser
from itertools import product
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from read_beams import (
    AMP,
    CHAIN,
    CUT,
    HERE,
    N,
    after_source,
    book,
    load,
    one_column,
    stamp,
)


def pulse(contacts, hands, start):
    h = start
    indices = list(hands)
    while h in CHAIN:
        i = CHAIN.index(h)
        h = contacts[h][indices[i]]
        indices[i] = (indices[i] + 1) % 3
    return tuple(indices), h


def power(contacts, hands, start, times):
    for _ in range(times):
        hands, _ = pulse(contacts, hands, start)
    return hands


def chamber(contacts):
    # Enumerate every local door position. Identify the recurrent set by
    # walking a full period; require both end drivers give the identical set.
    allhands = set(product(range(3), repeat=len(CHAIN)))
    recurrent = None
    for end in (30, 2):
        reached = {power(contacts, h, end, N) for h in allhands}
        assert len(reached) == N
        assert all(power(contacts, h, end, N) == h for h in reached)
        origin = min(reached)
        assert {power(contacts, origin, end, k) for k in range(N)} == reached
        assert recurrent in (None, reached)
        recurrent = reached
    # In the recurrent orbit, three pulses at one home equal one at each
    # interior neighbour, since one full turn restores that home's doors.
    # Verify both orders and the relation on every setting before using it.
    for h in recurrent:
        for start in CHAIN:
            peers = [v for v in contacts[start] if v in CHAIN]
            split = h
            for peer in peers:
                split = pulse(contacts, split, peer)[0]
            assert power(contacts, h, start, 3) == split
            if len(peers) == 2:
                reverse = pulse(contacts, pulse(contacts, h, peers[1])[0], peers[0])[0]
                assert split == reverse
        change = pulse(contacts, h, 1)[0]
        assert change == power(contacts, h, 30, 21) == power(contacts, h, 2, 3)
    return recurrent


def read():
    native = load(HERE / "books.json.gz")
    summary = {}
    for seed in (1501, 1502):
        src = load(
            CUT / "nested_sources/books-202-1501.json.gz"
            if seed == 1501
            else AMP / "parity_report/recovery/held/books.json.gz"
        )
        base = {int(h): r for h, r in src["sites"].items()}
        contacts = {h: base[h]["near"] for h in CHAIN}
        recurrent = chamber(contacts)
        states = [
            after_source(base, book(src["modes"]["location"]["runs"][str(m)]["words"]))
            for m in range(16)
        ]
        hands = [tuple(s[h]["hand"] for h in CHAIN) for s in states]
        assert all(h in recurrent for h in hands)
        assert all(pulse(contacts, hands[m], 1)[0] == hands[m + 8] for m in range(8))
        result = {}
        for emitter, catcher, shift, credit in ((47, 9, 21, 8), (9, 47, 3, 1)):
            readings = []
            words = []
            for m, state in enumerate(states):
                paths, dates = one_column(
                    state, native[f"{seed}/{m}"][f"open/{emitter}"], emitter, False
                )
                (k,) = [i for i, p in enumerate(paths) if p[-1] == catcher]
                datum = stamp(dates[k], k)
                datum["issueCreditFromMount"] = (
                    datum["issue"][2] - state[emitter]["credit"]
                )
                datum["captureCreditFromMount"] = (
                    datum["receipt"][2] - state[catcher]["credit"]
                )
                readings.append(datum)
                words.append(paths)
            for m in range(8):
                assert words[m + 8] == words[m][shift:] + words[m][:shift]
                a, b = readings[m], readings[m + 8]
                assert a["shot"] - b["shot"] == shift
                assert a["issueCreditFromMount"] - b["issueCreditFromMount"] == credit
                assert a["captureCreditFromMount"] == b["captureCreditFromMount"] == 1
            result[f"{emitter}-{catcher}"] = dict(
                earlierLaunch=shift,
                earlierLocalCredit=credit,
                closures=8,
                readings=readings,
            )
        summary[str(seed)] = result
    return summary


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(read(), sort_keys=True, separators=(",", ":")) + "\n"
    path = HERE / "phase-readings.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    print(
        "Every one of 243 hand settings checked; two end drivers, 32 matched directional comparisons."
    )
