"""Compare measured currents across two or more nested working boundaries."""

import argparse
from fractions import Fraction
from functools import reduce
import gzip
from itertools import product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE.parent), str(HERE.parent / "shared")]
from measure import classes, common, entries, refines, rims, side_words  # noqa: E402
from shells import scan  # noqa: E402

SETTINGS = range(16)


def covariance(left, right, keep=SETTINGS):
    pairs = [(left[i], right[i]) for i in keep]
    n = len(pairs)
    return Fraction(n * sum(x * y for x, y in pairs)
                    - sum(x for x, _ in pairs) * sum(y for _, y in pairs), n * n)


def signed_matrix(rings, mode):
    matrix = []
    fixed = []
    for a in rings:
        row = []
        conditional = []
        for b in rings:
            dot = sum(x * y for x, y in zip(a["responses"], b["responses"]))
            actual = covariance(a["total"], b["total"])
            assert actual == Fraction(dot, 4)
            row.append(str(actual))
            if mode == "present":
                fixed_row = []
                for k in range(5):
                    chosen = [i for i in SETTINGS if i.bit_count() == k]
                    within = covariance(a["total"], b["total"], chosen)
                    expected = Fraction(k * (4 - k) *
                                        (4 * dot - sum(a["responses"]) * sum(b["responses"])), 48)
                    assert within == expected
                    fixed_row.append(str(within))
                conditional.append(fixed_row[2])
        matrix.append(row)
        if conditional:
            fixed.append(conditional)
    result = dict(covariance=matrix, sourceCoefficients=[r["responses"] for r in rings])
    if fixed:
        result["conditionalCovarianceTwoGrants"] = fixed
    return result


def opening_books(doc, mode):
    return [{int(h): bytes.fromhex(s) for h, s in
             doc["modes"][mode]["runs"][str(i)]["words"].items()} for i in SETTINGS]


def local_total(book, homes):
    """Fresh issues less fresh receipts at all eight grant-capable homes."""
    return sum(1 if (byte & 7) < 3 else -1 for h in homes for byte in book.get(h, b""))


def station_log(book, sites, home, peers):
    site = sites[home]
    credit = site["credit"]
    entry = credit + site["debit"]
    out = []
    for byte in book.get(home, b""):
        entry += 1
        side = byte & 7
        incoming = side >= 3
        credit += int(incoming)
        peer = (site["near"] + site["priority"])[side]
        if peer in peers:
            out.append(dict(entry=entry, credit=credit, peer=peer,
                            direction="in" if incoming else "out", label=byte >> 3))
    return out


def read_outer(doc, mode, rings):
    sites = {int(h): site for h, site in doc["sites"].items()}
    ports = {h: site["near"] + site["priority"] for h, site in sites.items()}
    boundaries = list(rims(sites, doc["sink"]))
    left, right = 7, 8
    assert (49, 72) in boundaries[left][1] and (72, 103) in boundaries[right][1]
    homes = {h for pair in doc["sourcePairs"] for h in pair}
    assert len(homes) == 8
    assert all(homes <= boundaries[k][0] for k in (left, right))
    books = opening_books(doc, mode)
    left_counts, right_counts, nets = [], [], []
    for i, book in enumerate(books):
        total = local_total(book, homes)
        assert total == (4 if mode == "location" else i.bit_count())
        assert rings[left]["total"][i] == rings[right]["total"][i] == total
        currents = []
        for h, v in ((49, 72), (72, 103)):
            tx, rx, order = entries(book.get(h, b""), v, ports[h])
            backward, forward, reverse_order = entries(book.get(v, b""), h, ports[v])
            assert tx == forward and rx == backward
            assert order == bytes(code ^ 1 for code in reverse_order)
            currents.append((len(tx), len(rx)))
        left_counts.append(currents[0][0])
        right_counts.append(currents[1][0])
        nets.append([tx - rx for tx, rx in currents])

    cohorts = []
    for k in (left, right):
        _, rim = boundaries[k]
        for endpoints in zip(*rim):
            cohorts.append(side_words(books, sorted(set(endpoints))))
    each = reduce(common, cohorts)
    both = [left_counts, right_counts]
    summed = [x + y for x, y in zip(*both)]
    predicted = [2 - ((i >> 1) & 1) for i in SETTINGS]
    return dict(
        budget=[local_total(b, homes) for b in books],
        outwardCounts=both, doorNets=nets,
        covariance=str(covariance(*both)),
        varianceOfSum=str(covariance(summed, summed)),
        sumOfVariances=str(sum(covariance(s, s) for s in both)),
        equalCountsOn=sum(x == y for x, y in zip(*both)),
        bothMatchArchiveDecoderOn=sum(x == y == p for x, y, p in zip(*both, predicted)),
        endpointClassCounts=[len(p) for p in cohorts], commonClasses=each,
        mask2Home72=station_log(books[2], sites, 72, {49, 103}),
    )


def run():
    all_signed = {}
    outer = {}
    for level, seed in [*product((0, 3, 202), (1499, 1500)), (202, 1501)]:
        path = (HERE if seed == 1501 else HERE.parent) / f"books-{level}-{seed}.json.gz"
        doc = json.loads(gzip.decompress(path.read_bytes()))
        assert (doc["level"], doc["seed"]) == (level, seed)
        for mode in ("present", "location"):
            label = f"{level}/{seed}/{mode}"
            rings = scan(doc, mode)
            all_signed[label] = signed_matrix(rings, mode)
            if level != 202:
                continue
            assert len(rings) == 9
            if mode == "present":
                # Non-identical shells, followed by three complete-source shells.
                q = [ring["total"] for ring in rings]
                assert covariance(q[0], q[4]) == Fraction(1, 4)
                assert covariance(q[4], q[4]) == Fraction(3, 4)
                summed = [sum(xs) for xs in zip(*q[6:9])]
                assert covariance(summed, summed) == 9
                assert sum(covariance(x, x) for x in q[6:9]) == 3
            s = read_outer(doc, mode, rings)
            outer[label] = s
            if seed in (1499, 1500) and mode == "location":
                assert s["bothMatchArchiveDecoderOn"] == 16
                assert s["covariance"] == "1/4"
                assert len({tuple(pair) for pair in s["doorNets"]}) == 1
    held = outer["202/1501/location"]
    assert held["outwardCounts"] == [[0] * 16, [1] * 16]
    assert held["endpointClassCounts"] == [4, 1, 1, 1]
    keys = [f"202/{seed}/location" for seed in (1499, 1500, 1501)]
    initial = common(outer[keys[0]]["commonClasses"], outer[keys[1]]["commonClasses"])
    expected = [[0, 1, 4, 5], [2, 3, 6, 7, 10, 11, 14, 15], [8, 9, 12, 13]]
    assert initial == expected
    constraints = [[((i >> b) & 1) - ((group[0] >> b) & 1) for b in range(4)]
                   for group in initial for i in group]
    assert all(v[1] == 0 for v in constraints)
    for b in (0, 2, 3):
        assert [int(j == b) for j in range(4)] in constraints
    all_openings = common(initial, outer[keys[2]]["commonClasses"])
    assert refines(initial, all_openings)
    return dict(signedBoundaries=all_signed, bounded202=outer,
                commonLocationClasses1499and1500=initial,
                commonLocationClassesAllThree=all_openings)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    out = run()
    destination = HERE / "readings.json"
    if args.record:
        destination.write_text(json.dumps(out, separators=(",", ":")) + "\n")
    else:
        assert json.loads(destination.read_bytes()) == out
    print("Verified 224 preparations, the signed covariance matrices, and the held two-door comparison.")
