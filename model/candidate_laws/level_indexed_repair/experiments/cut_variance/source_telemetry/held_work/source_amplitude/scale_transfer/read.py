"""Test exact covariance, radial transfer and finite distinguishability on settled journals."""

import argparse
from collections import defaultdict
from fractions import Fraction
import gzip
from itertools import combinations, product
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[3]
sys.path.insert(0, str(HERE.parent))
from disjoint_cuts import A, B, boundary, book, incidence

sys.path.insert(0, str(CUT.parent))
from cut_variance.shared.measure import rims
from cut_variance.verify import counts


def variance(xs):
    n = len(xs)
    return Fraction(n * sum(x * x for x in xs) - sum(xs) ** 2, n * n)


def matrix_minor(rows, r, s, a, b):
    return rows[r][a] * rows[s][b] - rows[r][b] * rows[s][a]


def summarize(rows):
    radii = sorted(rows)
    groups = sorted(rows[radii[0]])
    singleton = (1, 2, 4, 8)
    variances = {
        r: {g: variance([v[0] for v in rows[r][g]]) for g in groups} for r in radii
    }
    classes = {r: {g: len({v[1] for v in rows[r][g]}) for g in groups} for r in radii}
    assert all(variances[r][0] == 0 and classes[r][0] == 1 for r in radii)
    missed = []
    positive = []
    for r in radii:
        for g in groups:
            if g.bit_count() < 2:
                continue
            predicted = sum(variances[r][i] for i in singleton if i & g)
            actual = variances[r][g]
            if actual != predicted:
                missed.append([r, g, str(predicted), str(actual)])
            elif actual:
                positive.append([r, g, str(actual)])
    failures = []
    total = 0
    for r, s in combinations(radii, 2):
        for a, b in combinations(groups[1:], 2):
            total += 1
            minor = matrix_minor(variances, r, s, a, b)
            if minor != 0:
                failures.append([r, s, a, b, str(minor)])
    # Exactly the same single source and pair of sources on all openings.
    focal = {r: [str(variances[r][4]), str(variances[r][6])] for r in (7, 8)}
    focal_minor = matrix_minor(variances, 7, 8, 4, 6)
    assert focal_minor != 0
    return {
        "source4AndSources2Plus4": dict(
            varianceByRadius=focal, determinant=str(focal_minor)
        ),
        "contactRadii": radii,
        "cutVarianceByActiveMask": {
            r: [str(variances[r][g]) for g in groups] for r in radii
        },
        "pooledCompactWordClassesByActiveMask": {
            r: [classes[r][g] for g in groups] for r in radii
        },
        "quadrature": {
            "tested": len(radii) * 11,
            "missed": len(missed),
            "firstMiss": missed[:1],
            "nonzeroPass": positive[:1],
        },
        "radialFactor": {
            "testedMinors": total,
            "failedMinors": len(failures),
            "firstMiss": failures[:1],
        },
    }


def read():
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    out = {}
    for seed in (1499, 1500, 1501):
        source = (
            CUT
            / ("nested_sources" if seed == 1501 else "")
            / f"books-202-{seed}.json.gz"
        )
        native = json.loads(gzip.decompress(source.read_bytes()))
        sites = {int(s): v for s, v in native["sites"].items()}
        pairs = native["sourcePairs"]
        homes = {h for pair in pairs for h in pair}
        cuts = {
            r: rim
            for r, (interior, rim) in enumerate(rims(sites, native["sink"]))
            if homes <= interior
        }
        endpoints = {
            r: sorted({h for edge in rim for h in edge}) for r, rim in cuts.items()
        }
        rows = {r: defaultdict(list) for r in cuts}
        inner_cut = boundary(A | B, sites)
        assert {p[0] for p in pairs} <= (A | B) and not {p[1] for p in pairs} & (A | B)
        assert len(inner_cut) == 25
        inner_rows = defaultdict(list)
        examples = {}
        books = archive[str(seed)]
        assert len(books) == 81 and len(homes) == 8
        for pattern in product(range(3), repeat=4):
            mask = sum(1 << i for i, n in enumerate(pattern) if n)
            places = [p[n - 1] for n, p in zip(pattern, pairs, strict=True) if n]
            raw = books["".join(map(str, pattern))]
            paid = counts({"words": raw}, sites, places, native["sink"])

            def flux(i, j):
                return paid.get((i, sites[i]["near"].index(j)), 0)

            measured = []
            for h in sorted(homes):
                word = bytes.fromhex(raw.get(str(h), ""))
                measured.append(sum(1 if byte & 7 < 3 else -1 for byte in word))
            assert measured == [places.count(h) for h in sorted(homes)]
            inner = sum(paid.get(out, 0) - paid.get(inc, 0) for out, inc in inner_cut)
            assert inner == sum(
                value
                for h, value in zip(sorted(homes), measured, strict=True)
                if h in A | B
            )
            inner_rows[mask].append(inner)
            for r, rim in cuts.items():
                issue = sum(flux(h, j) for h, j in rim)
                incoming = sum(flux(j, h) for h, j in rim)
                assert issue - incoming == sum(measured)
                signature = tuple(raw.get(str(h), "") for h in endpoints[r])
                rows[r][mask].append((issue, signature))
                code = "".join(map(str, pattern))
                if seed == 1501 and r == 8 and code in ("0010", "0020", "1111", "2222"):
                    assert (150, 193) in rim
                    events, _, _, sends, hits, _, _ = incidence(sites, book(raw))
                    witness = [
                        dict(
                            ticket=ticket,
                            issue=events[i][:3],
                            receipt=events[hits[ticket]][:3],
                        )
                        for ticket, i in sends.items()
                        if ticket[0] == 150 and sites[150]["near"][ticket[1]] == 193
                    ]
                    examples[code] = dict(
                        outward=issue, inward=incoming, tickets150to193=witness
                    )
        assert all(
            len(settings) == 2 ** mask.bit_count()
            for groups in rows.values()
            for mask, settings in groups.items()
        )
        result = summarize(rows)
        inner_variances = [variance(inner_rows[mask]) for mask in range(16)]
        assert inner_variances == [Fraction(mask.bit_count(), 4) for mask in range(16)]
        result["netAt25DoorPositiveControl"] = list(map(str, inner_variances))
        result["pooledHomeCount"] = {r: len(h) for r, h in endpoints.items()}
        if examples:
            assert [len(examples[s]["tickets150to193"]) for s in ("0010", "0020")] == [
                1,
                0,
            ]
            assert result["cutVarianceByActiveMask"][8][4] == "169/4"
            assert result["pooledCompactWordClassesByActiveMask"][8][15] == 1
            result["outerRingExamples"] = examples
        result["doors"] = {r: len(rim) for r, rim in cuts.items()}
        out[str(seed)] = result
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    target = HERE / "readings.json"
    raw = json.dumps(read(), indent=2) + "\n"
    if args.record:
        target.write_text(raw)
    assert target.read_text() == raw
    print(
        "All 243 grant inventories, bilateral journals and nested-cut variance checks passed."
    )
