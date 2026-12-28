"""Count distinct joint observer records in the finite-stock identity.

See prop:finite-record-bound in recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex.
"""

import argparse
from collections import defaultdict
from fractions import Fraction
from math import lcm, prod
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
AREA = HERE.parents[2]
sys.path.insert(0, str(AREA / "regional_algebra"))
from replay import (  # noqa: E402
    CUT,
    MASKS,
    MATERIAL,
    after_source,
    book,
    incidence,
    load,
    read_region,
)

ANONYMOUS = AREA / "volume_matching/paid_cut/source_resolution"
CLOSE = (45, 0, 646)
# Three private receipts enrolled by the source-resolution experiment.
PRIVATE = ((99, (128, 0, 661)), (1112, (1013, 1, 692)), (1112, (1009, 1, 685)))
ERASE = bytes(i & 7 for i in range(256))


def stock(inside, outside, exposure):
    """How many distinct outside readings complete each inside reading?"""
    assert inside.keys() == outside.keys() == exposure.keys()
    assert all(p > 0 for p in exposure.values()) and sum(exposure.values()) == 1
    settings = defaultdict(list)
    for m, reading in inside.items():
        settings[reading].append(m)
    groups = sorted(sorted(ms) for ms in settings.values())
    counts = [len({outside[m] for m in ms}) for ms in groups]
    total = sum(counts)
    weights = [sum(exposure[m] for m in ms) for ms in groups]
    reference = [Fraction(d, total) for d in counts]
    # Exact exp(L * relative entropy) with integer exponents.
    L = lcm(*(p.denominator for p in weights))
    ratio = prod((p / q) ** int(L * p) for p, q in zip(weights, reference, strict=True))
    assert ratio >= 1 and (ratio == 1) == (weights == reference)
    return dict(
        sets=groups,
        completions=counts,
        totalJoint=total,
        reference=list(map(str, reference)),
        exposure=list(map(str, weights)),
        slack=dict(multiplier=L, exponential=str(ratio)),
    )


def funding(sites, source, pairs):
    """The net issue measured separately by each member of a funding pair."""
    receipts = []
    for pair in pairs:
        for h in pair:
            words = source.get(h, b"")
            issued = sum((w & 7) < 3 for w in words)
            received = len(words) - issued
            start = sites[h]["credit"]
            receipts.append(
                dict(
                    observer=h,
                    initialCredit=start,
                    finalCredit=start + received,
                    issues=issued,
                    receipts=received,
                    netIssue=issued - received,
                )
            )
        assert {r["netIssue"] for r in receipts[-2:]} == {0, 1}
    return receipts


def anonymous_trials(state, runs, placement):
    outcomes = {45: {}, 66: {}}
    outside, dates, mechanical = {}, None, None
    for setting in range(8):
        words = book(runs[f"{placement}/{setting}"])
        plain = {h: w.translate(ERASE) for h, w in words.items()}
        if mechanical is None:
            mechanical = plain
        assert mechanical == plain
        ev, _, _, sent, got, _, _ = incidence(state, words)
        marks = [ev[got[t]] for _, t in PRIVATE]
        local = [(r[0], r[1], r[2]) for r in marks]
        assert [h for h, _ in PRIVATE] == [r[0] for r in marks]
        assert local == [(99, 3890, 1944), (1112, 4110, 2054), (1112, 4114, 2056)]
        dates = local
        outside[setting] = tuple(r[5] for r in marks)
        assert outside[setting] == tuple((setting >> i) & 1 for i in range(3))
        for observer, node in ((45, sent[CLOSE]), (66, got[CLOSE])):
            end = ev[node][1]
            outcomes[observer][setting] = tuple(
                r[5] for r in ev if r[0] == observer and r[1] <= end and r[3] >= 3
            )
    report = {}
    for menu in ([0, 1, 2, 4], list(range(8))):
        uniform = {m: Fraction(1, len(menu)) for m in menu}
        chosen = {m: outside[m] for m in menu}
        endpoint = None
        for obs in (45, 66):
            inside = {m: outcomes[obs][m] for m in menu}
            now = stock(inside, chosen, uniform)
            assert all(any(inside[m]) == (m != 0) for m in menu)
            assert (
                now["completions"] == [1, len(menu) - 1]
                and now["slack"]["exponential"] == "1"
            )
            if endpoint is None:
                endpoint = now
            assert endpoint == now
        n = now["totalJoint"]
        # Move to equal frequencies for the two recorded answers, keeping
        # every individual native reading fixed. Each "some" row is weighted
        # equally. With d_j completions, exp(n*(ln2-H_ref)) = prod((2d_j/n)^d_j).
        equal_answers = {
            m: Fraction(1, 2 * (n - 1)) if m else Fraction(1, 2) for m in menu
        }
        balanced = stock(inside, chosen, equal_answers)
        assert balanced["exposure"] == ["1/2", "1/2"]
        gain = prod(Fraction(2 * d, n) ** d for d in now["completions"])
        assert gain == {4: Fraction(27, 16), 8: Fraction(7**7, 4**8)}[n] > 1
        assert balanced["slack"] == dict(
            multiplier=2, exponential=str(Fraction(n * n, 4 * (n - 1)))
        )
        report[str(n)] = dict(
            **now,
            equalAnswerWeights=balanced["exposure"],
            equalAnswerStockSlack=balanced["slack"],
            entropyGain=dict(multiplier=n, exponential=str(gain)),
        )
    # The two bits still admit four distinct receiver words after "some".
    shorter = stock(outcomes[45], {m: v[:2] for m, v in outside.items()}, uniform)
    assert shorter["completions"] == [1, 4] and shorter["totalJoint"] == 5
    return dict(
        menus=report, shorterOutside=shorter, receipts=dates, privateWords=outside
    )


def run():
    archive = load(CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): row for h, row in archive["sites"].items()}
    probes = load(MATERIAL / "paired-1501.json.gz")
    cuts = load(AREA.parent / "intervals.json.gz")["arms"]
    runs = load(ANONYMOUS / "books.json.gz")
    full, members, left, right, traces, controls = {}, {}, {}, {}, {}, {}
    assert archive["sourcePairs"] == [[0, 3], [2, 9], [4, 13], [6, 1]]
    for m in MASKS:
        source = book(archive["modes"]["location"]["runs"][str(m)]["words"])
        observed = funding(sites, source, archive["sourcePairs"])
        traces[m] = observed
        left[m] = tuple(1 - r["netIssue"] for r in observed[::2])
        right[m] = tuple(r["netIssue"] for r in observed[1::2])
        assert (
            left[m] == right[m] and sum(bit << i for i, bit in enumerate(left[m])) == m
        )
        state = after_source(sites, source)
        parts = incidence(state, book(probes[str(m)]["11+10"]))
        region = read_region(parts, cuts[f"1501/{m}"]["intervals"]["8"])
        full[m], members[m] = region["records"], region["members"]
        if m in (10, 11):
            controls[m] = anonymous_trials(state, runs, m)
    uniform = {m: Fraction(1, 8) for m in MASKS}
    biased = {m: Fraction(3 if (m & 13).bit_count() % 2 == 0 else 1, 16) for m in MASKS}

    def compare(inside, weights):
        a = stock(inside, left, weights)
        assert a == stock(inside, right, weights)
        return a

    measured = compare(full, biased)
    assert measured["sets"] == [[2, 3], [6], [7], [10], [11], [14], [15]]
    assert measured["completions"] == [2, 1, 1, 1, 1, 1, 1]
    assert measured["slack"] == dict(
        multiplier=16, exponential=str(Fraction(3**9, 2**12))
    )
    fixed = compare(members, biased)
    assert fixed["completions"] == [2, 2, 2, 2] and fixed["slack"]["exponential"] == "1"
    for m in (10, 11):
        assert controls[m] == controls[10]
    return dict(
        funding=traces,
        fullAtParityBias=measured,
        memberSetAtParityBias=fixed,
        fullAtUniform=compare(full, uniform),
        anonymousSource=controls,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    data = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    path = HERE / "stock.json"
    if args.record:
        path.write_text(data)
    assert path.read_text() == data
