"""Compare independent cohorts of boundary endpoints on the archived cut experiment."""

import argparse
from collections import defaultdict
from fractions import Fraction
import gzip
from itertools import combinations, product
import json
from math import prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
SETTINGS = range(16)


def classes(readings):
    groups = defaultdict(list)
    for setting, reading in enumerate(readings):
        groups[reading].append(setting)
    return sorted(groups.values())


def common(left, right):
    """Close indistinguishability under alternating inside and outside comparisons."""
    labels = list(SETTINGS)
    for group in left + right:
        merge = {labels[i] for i in group}
        labels = [min(merge) if label in merge else label for label in labels]
    return classes(labels)


def refines(fine, coarse):
    return all(any(set(a) <= set(b) for b in coarse) for a in fine)


def parity_reading(groups):
    diffs = [sum((-1) ** i.bit_count() for i in group) for group in groups]
    # The uniform-reference entropy derivative in nats is log(ratio)/16.
    ratio = prod(Fraction(len(group)) ** -d for group, d in zip(groups, diffs))
    return dict(
        classes=groups,
        tvHalfBiases=str(Fraction(sum(map(abs, diffs)), 32)),
        entropySlopeRatio=str(ratio),
    )


def rims(sites, sink):
    interior = {0}
    layer = {0}
    while layer and all(sink not in sites[h]["near"] for h in layer):
        rim = sorted(
            (h, v) for h in layer for v in sites[h]["near"] if v not in interior
        )
        if not rim:
            break
        yield interior, rim
        layer = {v for _, v in rim}
        interior = interior | layer


def entries(blob, peer, contacts):
    outgoing, incoming, ordered = bytearray(), bytearray(), bytearray()
    for w in blob:
        side = w & 7
        assert side < 6
        if contacts[side] == peer:
            (outgoing if side < 3 else incoming).append(w >> 3)
            ordered.append(2 * (w >> 3) + int(side >= 3))
    return bytes(outgoing), bytes(incoming), bytes(ordered)


def side_words(books, homes):
    return classes([tuple(book.get(h, b"") for h in homes) for book in books])


def measure(books, region, rim, ports, locations):
    inner = sorted({h for h, _ in rim})
    outer = sorted({v for _, v in rim})
    left, right = side_words(books, inner), side_words(books, outer)
    shared = common(left, right)
    transcripts, ordered, signed = [], [], []
    for book, grants in zip(books, locations):
        crossing, temporal = [], []
        for h, v in rim:
            out, into, order = entries(book.get(h, b""), v, ports[h])
            back, incoming, reverse = entries(book.get(v, b""), h, ports[v])
            assert (out, into) == (incoming, back)
            assert order == bytes(code ^ 1 for code in reverse)
            crossing.append((out, into))
            temporal.append(order)
        transcripts.append(tuple(crossing))
        ordered.append(tuple(temporal))
        signed.append(sum(len(out) - len(inc) for out, inc in crossing))
        assert signed[-1] == sum(h in region for h in grants)
    wire, net = classes(transcripts), classes(signed)
    assert refines(left, shared) and refines(right, shared)
    dated = classes(ordered)
    assert refines(shared, dated) and refines(dated, wire) and refines(wire, net)
    return dict(
        insideHomes=inner,
        outsideHomes=outer,
        allFundingInside=all(set(grants) <= region for grants in locations),
        insideClasses=left,
        outsideClasses=right,
        common=parity_reading(shared),
        orderedDoors=parity_reading(dated),
        crossing=parity_reading(wire),
        net=parity_reading(net),
    )


def run(level, seed):
    path = HERE.parent / f"books-{level}-{seed}.json.gz"
    doc = json.loads(gzip.decompress(path.read_bytes()))
    assert (doc["level"], doc["seed"]) == (level, seed)
    sites = {int(h): site for h, site in doc["sites"].items()}
    ports = {h: site["near"] + site["priority"] for h, site in sites.items()}
    out = {}
    for mode, menu in doc["modes"].items():
        books = [
            {int(h): bytes.fromhex(s) for h, s in menu["runs"][str(i)]["words"].items()}
            for i in SETTINGS
        ]
        locations = []
        for i in SETTINGS:
            pairs = doc["sourcePairs"]
            if mode == "location":
                locations.append([p[(i >> j) & 1] for j, p in enumerate(pairs)])
            else:
                locations.append([p[0] for j, p in enumerate(pairs) if i & (1 << j)])
        out[mode] = [
            measure(books, region, rim, ports, locations)
            for region, rim in rims(sites, doc["sink"])
        ]
    return out


def check_controls():
    assert common(
        classes([i & 1 for i in SETTINGS]), classes([i >> 1 & 1 for i in SETTINGS])
    ) == [list(SETTINGS)]
    for bits in combinations(range(4), 3):
        groups = classes([tuple(i >> b & 1 for b in bits) for i in SETTINGS])
        assert parity_reading(groups)["tvHalfBiases"] == "0"
    assert (
        parity_reading(classes([i.bit_count() % 2 for i in SETTINGS]))["tvHalfBiases"]
        == "1/2"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions.")
    check_controls()
    results = {
        f"{level}/{seed}": run(level, seed)
        for level, seed in product((0, 3, 202), (1499, 1500))
    }
    receipt = HERE / "readings.json"
    if args.record:
        receipt.write_text(json.dumps(results, separators=(",", ":")) + "\n")
    else:
        assert json.loads(receipt.read_bytes()) == results
    print(
        "Verified both endpoint books, partitions and contrasts on",
        sum(len(rows) for bank in results.values() for rows in bank.values()),
        "cuts.",
    )
