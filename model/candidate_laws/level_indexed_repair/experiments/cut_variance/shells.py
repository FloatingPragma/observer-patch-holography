"""Cumulative flux through both parts of a closed contact boundary."""

import argparse
from fractions import Fraction
import gzip
from itertools import product
import json
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from verify import HERE, SINGLES, counts  # noqa: E402


def variance(values):
    n = len(values)
    return Fraction(n * sum(x * x for x in values) - sum(values) ** 2, n * n)


def scan(doc, mode):
    sites = {int(h): r for h, r in doc["sites"].items()}
    pairs = doc["sourcePairs"]
    sink = doc["sink"]
    by_mask, sources = [], []
    for mask in range(16):
        funded = (
            [p[0] for i, p in enumerate(pairs) if mask & (1 << i)]
            if mode == "present"
            else [p[bool(mask & (1 << i))] for i, p in enumerate(pairs)]
        )
        sources.append(funded)
        by_mask.append(
            counts(doc["modes"][mode]["runs"][str(mask)], sites, funded, sink)
        )
    centre = pairs[0][0]
    region, front = {centre}, {centre}
    rings = []
    while front and all(sink not in sites[h]["near"] for h in front):
        rim = sorted(
            (h, k, v, sites[v]["near"].index(h))
            for h in sorted(front)
            for k, v in enumerate(sites[h]["near"])
            if v not in region
        )
        if not rim:
            break
        first, second, total = [], [], []
        for mask, paid in enumerate(by_mask):
            flux = [paid.get((h, k), 0) - paid.get((v, j), 0) for h, k, v, j in rim]
            split = len(rim) // 2
            first.append(sum(flux[:split]))
            second.append(sum(flux[split:]))
            total.append(sum(flux))
            assert total[-1] == sum(h in region for h in sources[mask])
        base = total[0]
        b = [total[k] - base for k in SINGLES]
        assert all(
            x == base + sum(b[j] for j in range(4) if mask & (1 << j))
            for mask, x in enumerate(total)
        )
        cov = (variance(total) - variance(first) - variance(second)) / 2
        assert variance(total) == Fraction(sum(x * x for x in b), 4)
        rings.append(
            dict(
                k=len(rings),
                stations=len(region),
                doors=len(rim),
                enclosedAtZero=base,
                responses=b,
                varTotal=str(variance(total)),
                sectorVariances=[str(variance(first)), str(variance(second))],
                sectorCovariance=str(cov),
                firstSector=first,
                total=total,
            )
        )
        front = {v for _, _, v, _ in rim}
        region.update(front)
    return rings


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        parser.error("Verification requires assertions")
    args = parser.parse_args()
    out = {}
    for level, seed in product((0, 3, 202), (1499, 1500)):
        d = json.loads(
            gzip.decompress((HERE / f"books-{level}-{seed}.json.gz").read_bytes())
        )
        for mode in d["modes"]:
            out[f"{level}/{seed}/{mode}"] = scan(d, mode)
    f = HERE / "shells.json"
    if args.record:
        f.write_text(json.dumps(out, indent=2) + "\n")
    else:
        assert json.loads(f.read_bytes()) == out
    print(
        "Verified",
        sum(map(len, out.values())),
        "closed, absorber-free contact boundaries.",
    )
