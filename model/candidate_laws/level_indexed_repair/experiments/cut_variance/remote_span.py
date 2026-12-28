"""Independent read of signed remote currents, their two-switch faces and receipt counts."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction
import gzip
from itertools import combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE_COUNT = 4
SETTINGS = range(1 << SOURCE_COUNT)


def read_trial(words, sites, sink):
    issues, receipts = defaultdict(list), defaultdict(list)
    clocks = Counter()
    for key, encoded in words.items():
        home = int(key)
        doors = sites[home]["near"]
        incoming = sites[home]["priority"]
        for word in bytes.fromhex(encoded):
            contact = word & 7
            if contact < 3:
                peer = doors[contact]
                if peer == sink:
                    continue
                issues[home, peer].append(word >> 3)
            else:
                assert contact < 6
                peer = incoming[contact - 3]
                assert peer in sites
                receipts[peer, home].append(word >> 3)
                clocks[home] += 1
    # Within each directed pair, appearance order is its payment ordinal.
    assert issues == receipts
    return {edge: len(payloads) for edge, payloads in issues.items()}, clocks


def additive_response(values):
    baseline = values[0]
    differences = [values[1 << j] - baseline for j in range(SOURCE_COUNT)]
    predicted = [baseline + sum(d for j, d in enumerate(differences) if mask & (1 << j))
                 for mask in SETTINGS]
    return differences, predicted


def two_source_faces(values):
    responding = additive = 0
    for j, k in combinations(range(SOURCE_COUNT), 2):
        left, right = 1 << j, 1 << k
        for base in SETTINGS:
            if base & (left | right):
                continue
            x = values[base | left] - values[base]
            y = values[base | right] - values[base]
            if x and y:
                responding += 1
                additive += values[base | left | right] == values[base] + x + y
                # The affine prediction has integer span |x|+|y| on these four corners.
                estimates = [0, x, y, x + y]
                assert max(estimates) - min(estimates) == abs(x) + abs(y) >= 2
    return responding, additive


def moments(values):
    mean = Fraction(sum(values), len(values))
    return sum((x - mean) ** 2 for x in values) / len(values)


def clock_checks(trial_clocks, homes):
    matches = []
    for home in sorted(homes):
        values = [clock[home] for clock in trial_clocks]
        slopes, predicted = additive_response(values)
        nonzero = [abs(x) for x in slopes if x]
        if len(nonzero) >= 2 and values == predicted:
            measured = moments(values)
            assert measured == sum(Fraction(x*x, 4) for x in nonzero)
            matches.append(dict(home=home, slopes=slopes, readings=values,
                                sameVariance=len(set(nonzero)) == 1, variance=str(measured)))
    return matches


def inspect(source):
    doc = json.loads(gzip.decompress(source.read_bytes()))
    sites = {int(h): values for h, values in doc["sites"].items()}
    sources = {h for pair in doc["sourcePairs"] for h in pair}
    assert len(sources) == 8
    remote = set(sites) - sources
    edges = sorted((i, j) for i in remote for j in sites[i]["near"] if j in remote and i < j)
    assert len(edges) == len(set(edges))
    assert all(sites[j]["near"].count(i) == 1 for i, j in edges)
    result, local = {}, {}
    for mode, group in doc["modes"].items():
        decoded = [read_trial(group["runs"][str(mask)]["words"], sites, doc["sink"])
                   for mask in SETTINGS]
        counts, clocks = zip(*decoded)
        spans, responsive_faces, additive_faces = Counter(), 0, 0
        variance_aliased = []
        for edge in edges:
            u, v = edge
            values = [c.get(edge, 0) - c.get((v,u), 0) for c in counts]
            span = max(values) - min(values)
            spans[span] += 1
            if span == 0:
                continue
            nr, na = two_source_faces(values)
            responsive_faces += nr
            additive_faces += na
            slopes, predicted = additive_response(values)
            observed = moments(values)
            predicted_variance = sum(Fraction(d*d, 4) for d in slopes)
            if values != predicted and observed == predicted_variance:
                variance_aliased.append(dict(edge=edge, values=values, slopes=slopes,
                                             variance=str(observed)))
            assert observed <= Fraction(span*span, 4)
        # Each full factorial table is read above, without imposing a one-ticket model.
        assert set(spans) <= {0, 1}
        assert additive_faces == 0
        local[mode] = clock_checks(clocks, remote)
        matches = local[mode]
        result[mode] = dict(remoteEdges=len(edges), constantEdges=spans[0],
                            oneTicketEdges=spans[1], twoSwitchFaces=24*len(edges),
                            twoLocallyResponsiveSwitches=responsive_faces,
                            affineAmongTwoResponsive=additive_faces,
                            momentsAgreeButPointwiseFails=variance_aliased,
                            remoteClocksWithMultipleAdditiveContributions=len(matches),
                            equalMagnitudeAmongThese=sum(r["sameVariance"] for r in matches),
                            additiveClocks=matches)
    return result, local


def score():
    out = {}
    local = {}
    for level in (0, 3, 202):
        for seed in (1499, 1500):
            filename = f"books-{level}-{seed}.json.gz"
            out[filename], local[level,seed] = inspect(HERE / filename)
    cross = {}
    for level in (0, 3, 202):
        for mode in ("location", "present"):
            before = local[level, 1499][mode]
            after = {row["home"]: row for row in local[level, 1500][mode]}
            matching = [row for row in before if row["home"] in after and
                        after[row["home"]]["slopes"] == row["slopes"]]
            first = before[0] if before else None
            selected = None
            if first:
                held = after.get(first["home"])
                selected = dict(home=first["home"], main=first["slopes"],
                                held=held["slopes"] if held else None,
                                transferred=bool(held and held["slopes"] == first["slopes"]))
            cross[f"{level}/{mode}"] = dict(sameMultiSourceClockSlopes=len(matching),
                                            firstByAddress=selected)
    return dict(books=out, receiptClockTransfer=cross)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    result = score()
    raw = json.dumps(result, indent=2) + "\n"
    path = HERE / "remote-span.json"
    if args.record:
        path.write_text(raw)
    else:
        assert path.read_text() == raw
    for name, modes in result["books"].items():
        print(name, {m: (r["oneTicketEdges"], r["twoLocallyResponsiveSwitches"],
                         r["remoteClocksWithMultipleAdditiveContributions"])
                     for m,r in modes.items()})
    print(result["receiptClockTransfer"])
