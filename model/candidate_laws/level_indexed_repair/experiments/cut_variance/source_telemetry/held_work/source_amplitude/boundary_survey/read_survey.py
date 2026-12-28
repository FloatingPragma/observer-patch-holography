"""Read first-exit paths and aperture and interior counts from bilateral journals."""

import argparse
from collections import Counter, defaultdict
from itertools import combinations
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from disjoint_cuts import A, B, CUT, boundary
from cut_variance.source_telemetry.held_work.verify import (
    after_source,
    book,
    incidence,
    load,
)

REGIONS = {
    "A": A,
    "B": B,
    "union": A | B,
    "tree": A | B | {5, 12},
    "loop": A | B | {41, 64},
}


def check_forest(region, state):
    # Just before the next issue, the preceding side is the last-used side.
    for origin in region:
        h, seen = origin, set()
        while h in region:
            assert h not in seen
            seen.add(h)
            row = state[h]
            side = (row["hand"] - 1) % 3
            assert row["sent"][side] > 0
            h = row["near"][side]


def analyze(region, state, raw):
    doors = boundary(region, state)
    check_forest(region, state)
    records, _, _, issued, received, _, _ = incidence(state, book(raw))
    inward, outward, internal = {}, {}, set()
    exterior = {v for (h, j), (v, k) in doors}
    funded = Counter({v: 3 for v in exterior})
    balances = Counter(funded)
    for ticket, i in issued.items():
        h, side, ordinal = ticket
        p = state[h]["near"][side]
        balances[h] -= 1
        balances[p] += 1
        if h in region:
            internal.add(ticket)
            if p not in region:
                assert (h, p) not in outward
                outward[h, p] = ticket
        elif p in region:
            assert (h, p) not in inward
            inward[h, p] = ticket
    assert set(k[0] for k in issued) == region | exterior
    assert all(v >= 0 for v in balances.values())
    assert all(balances[h] == 0 for h in region)
    assert all(sum(h == v for h, side, ordinal in issued) == 3 for v in exterior)
    expected = {(h, v) for (h, j), (v, k) in doors}
    assert set(outward) == expected and set(inward) == {(v, h) for h, v in expected}
    assert all(
        sum(t[:2] == (h, side) for t in internal) == 1
        for h in region
        for side in range(3)
    )
    # The receipt immediately preceding an interior issue identifies the beam.
    # Reconstruct it from the two ends of every ticket, without using the driver.
    paths, seen = {}, set()
    for entrance, t in sorted(inward.items()):
        path = [t]
        while True:
            rec = records[received[t]]
            h = rec[0]
            if h not in region:
                break
            out = records[received[t] + 1]
            assert out[0] == h and out[1] == rec[1] + 1 and out[3] < 3
            t = out[4]
            assert t not in seen
            seen.add(t)
            path.append(t)
        last = (path[-1][0], h)
        assert outward[last] == path[-1]
        paths[entrance] = (last, len(path) - 1, path[0], path[-1])
    assert seen == internal
    assert len(paths) == len(doors) and sum(z[1] for z in paths.values()) == 3 * len(
        region
    )
    return paths, records, issued, received


def summarize():
    source_reads = json.loads((HERE.parent / "disjoint.json").read_text())
    archives = load(HERE / "books.json.gz")
    assert set(archives) == {
        f"{seed}/{m}" for seed in (1499, 1500, 1501) for m in range(16)
    }
    beams = {}
    dates = {}
    for seed in (1499, 1500, 1501):
        archive = (
            CUT
            / ("nested_sources" if seed == 1501 else "")
            / f"books-202-{seed}.json.gz"
        )
        src = load(archive)
        sites = {int(k): v for k, v in src["sites"].items()}
        for m in range(16):
            arm = archives[f"{seed}/{m}"]
            assert set(arm) == set(REGIONS)
            state = after_source(
                sites, book(src["modes"]["location"]["runs"][str(m)]["words"])
            )
            grants = [
                pair[bool(m & 1 << i)] for i, pair in enumerate(src["sourcePairs"])
            ]
            net = source_reads[str(seed)]["rows"][m]["net"]
            assert [sum(h in R for h in grants) for R in REGIONS.values()] == net + [
                net[-1]
            ] * 2
            for name, region in REGIONS.items():
                paths, rs, sent, recv = analyze(region, state, arm[name])
                if name == "union":
                    beams[seed, m] = {e: v[0] for e, v in paths.items()}
                    for e, (out, length, start, last) in paths.items():
                        dates[seed, m, e] = dict(
                            exit=list(out),
                            internalIssues=length,
                            entranceTicket=list(start),
                            exitTicket=list(last),
                            sourceIssue=list(rs[sent[start]][:3]),
                            firstReceipt=list(rs[recv[start]][:3]),
                            lastIssue=list(rs[sent[last]][:3]),
                            outsideReceipt=list(rs[recv[last]][:3]),
                        )
    # Discovery on 1499 only: use the largest absolute parity coefficient,
    # breaking ties in address order. Transfer both addresses without selection.
    options = []
    for e in sorted(beams[1499, 0]):
        for out in sorted({beams[1499, m][e] for m in range(16)}):
            slope = sum(
                (-1) ** m.bit_count() for m in range(16) if beams[1499, m][e] == out
            )
            options.append((-abs(slope), e, out))
    best, e, out = min(options)
    data = {}
    for seed in (1499, 1500, 1501):
        hit = [m for m in range(16) if beams[seed, m][e] == out]
        slope = sum((-1) ** m.bit_count() for m in hit)
        data[str(seed)] = dict(
            hitMasks=hit,
            slope=str(Fraction(slope, 16)),
            firstMask=dates[seed, 0, e],
            successfulMask=dates[seed, min(hit), e] if hit else None,
            distinctFullExitMaps=len(
                {tuple(sorted(beams[seed, m].items())) for m in range(16)}
            ),
        )

    # Which smallest beam set lets a cohort infer the source parity?
    # Explore seed 1500; transfer the chosen beam set and decoder unchanged.
    def split(seed, ports):
        groups = defaultdict(set)
        for mask in range(16):
            reading = tuple(beams[seed, mask][port] for port in ports)
            groups[reading].add(mask.bit_count() % 2)
        return groups

    ports = tuple(sorted(beams[1500, 0]))
    selected = None
    for size in range(1, len(ports) + 1):
        for subset in combinations(ports, size):
            if all(len(y) == 1 for y in split(1500, subset).values()):
                selected = subset
                break
        if selected is not None:
            break
    assert selected is not None
    decoder = {code: next(iter(y)) for code, y in split(1500, selected).items()}
    transfers = {}
    for seed in (1499, 1500, 1501):
        scores = Counter()
        for mask in range(16):
            code = tuple(beams[seed, mask][port] for port in selected)
            label = decoder.get(code)
            scores[
                "unseen"
                if label is None
                else "correct"
                if label == mask.bit_count() % 2
                else "wrong"
            ] += 1
        transfers[str(seed)] = dict(scores)
    return dict(
        parityReadback=dict(
            enrolledOn=1500,
            minimumEntrances=[list(port) for port in selected],
            transfers=transfers,
            mask0vs1={str(m): [dates[1500, m, e] for e in selected] for m in (0, 1)},
        ),
        surveys=len(archives) * len(REGIONS),
        counts={
            n: dict(interiorIssues=3 * len(r), matchedExitDoors=len(boundary(r, sites)))
            for n, r in REGIONS.items()
        },
        enrolledEntrance=list(e),
        enrolledExit=list(out),
        beam=data,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    result = summarize()
    path = HERE / "readings.json"
    if args.record:
        path.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(path.read_bytes())
    print(
        "240 native surveys: all entrance/exit pairs, local dates and interior paths verified."
    )
