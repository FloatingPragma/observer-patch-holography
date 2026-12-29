"""Acquire matched source mixtures and two shell comparisons on ordinary annular banks."""

from argparse import ArgumentParser
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def acquire(survey):
    mount = run_path(str(survey / "acquire.py"))
    rig = mount["rig"]
    _, sites, cuts, gates, *_ = next(
        c for c in rig["cases"]() if c[0] == "1500/10/annulus"
    )
    region = cuts[8][0]
    one = sorted(cuts[1][0] - cuts[0][0])
    two = sorted(cuts[2][0] - cuts[1][0])
    result = {}
    for arm, m, parent, _, _, _, _, _ in mount["prefix"]["prepared_frames"]():
        if arm != "annulus" or m not in (10, 11):
            continue
        initial = {
            h: [int(parent.credit[h]), int(parent.credit[h] + parent.debit[h])]
            for h in gates
        }
        examples = {}
        for label, doses, steps in (
            ("mixedBlocked", {4: 48, 43: 48}, [{4: 48, 43: 48}]),
            ("mixedAlternating", {4: 48, 43: 48}, [{4: 1, 43: 1}] * 48),
            ("threeCentral", {0: 3}, [{0: 3}]),
            ("threeAcrossFirst", dict.fromkeys(one, 1), [dict.fromkeys(one, 1)]),
            ("sixCentral", {0: 6}, [{0: 6}]),
            ("sixAcrossSecond", dict.fromkeys(two, 1), [dict.fromkeys(two, 1)]),
        ):
            assert all(h in region for h in doses) and 95 in gates
            funding = Counter(doses)
            funding[95] += 3
            cut = mount["radial"]["reserve"](parent, funding)
            zero = rig["point"](cut)
            rig["take"](cut, {**doses, 95: 1}, limit=0)
            assert cut.funding_log[95, int(zero[95])][-1] == 1
            for step in steps:
                mount["move"](cut, step, ring=region)
            stop = rig["point"](cut)
            rig["take"](cut, {95: 2}, limit=0)
            assert cut.funding_log[95, int(stop[95])][-1] == 2
            words = rig["since"](cut, zero)
            ends = {}
            for h in gates:
                tape = bytes.fromhex(words.get(str(h), ""))
                assert all(
                    b & 7 in (3, 4, 5) and sites[h]["priority"][(b & 7) - 3] in region
                    for b in tape
                )
                if tape:
                    ends[h] = tape.hex()
            assert sum(len(w) // 2 for w in ends.values()) == sum(doses.values())
            examples[label] = dict(
                terminalWords=ends,
                receiver95Marks=[
                    [initial[95][0], int(zero[95]), 1],
                    [int(cut.credit[95]), int(stop[95]), 2],
                ],
                doses=doses,
            )
        result[m] = dict(arms=examples, opening=initial)
        if len(result) == 2:
            break
    return result


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--survey", type=Path)
    p.add_argument("--record", action="store_true")
    opt = p.parse_args()
    if not __debug__:
        p.error("Enable assertions")
    raw = json.dumps(
        acquire(opt.survey or HERE.parents[2]), sort_keys=True, separators=(",", ":")
    ).encode()
    target = HERE / "books.json.gz"
    if opt.record:
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
