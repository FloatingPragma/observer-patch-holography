"""Compare the support of local charge sums with a product of the same positional marginals."""

import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from math import prod
from pathlib import Path
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from replay import PIN, RELEASE, RUN, check, inputs, record, require  # noqa: E402


def analyse(lines):
    census = json.loads((HERE.parent / "information/readings.json").read_text())
    primary = next(row for row in census["rows"] if row["id"] == "primary")
    local = next(row for row in census["rows"] if row["id"] == "settled_charge")
    require(census["manifest_sha256"] == PIN, "Wrong charge census")
    groups = [{} for _ in range(4)]
    for line in lines:
        n, i, j, k, count, *owners = map(int, line.split())
        q = tuple((-3, 0, 1)[c] for c in (i, j, k)[:n])
        require(q not in groups[n] and count > 0, "Duplicate or empty entry")
        groups[n][q] = (count, owners[:n])
    results = []
    for n in (1, 2, 3):
        group = groups[n]
        total = sum(m for m, _ in group.values())
        marginals = [Counter() for _ in range(n)]
        sums = Counter()
        rows = []
        for q, (m, owners) in group.items():
            sums[sum(q)] += m
            for j, v in enumerate(q):
                marginals[j][v] += m
            rows.append(dict(q=q, owners=owners, count=m))
        if n == 1:
            require(
                total == local["n"]
                and [sums[int(v)] for v in local["labels"]] == local["counts"],
                "Owner marginal",
            )
        if n == 2:
            require(total == primary["n"], "Pair count")
        require(all(sum(h.values()) == total for h in marginals), "Role counts")
        null = Counter()
        for q in product(*marginals):
            null[sum(q)] += prod(m[v] for m, v in zip(marginals, q, strict=True))
        den = total**n
        require(sum(null.values()) == den, "Control normalization")
        values = sorted(null.keys() | sums.keys())
        tv = (
            sum(abs(Fraction(sums[v], total) - Fraction(null[v], den)) for v in values)
            / 2
        )
        results.append(
            dict(
                owners=n,
                n=total,
                configurations=len(rows),
                readings=len(sums),
                same_support=(set(null) == set(sums)),
                total_variation=round(float(tv), 12),
                by_sum=[
                    dict(q=v, count=sums[v], product_share=round(null[v] / den, 12))
                    for v in values
                ],
                tuples=rows,
            )
        )
    return dict(
        schema="oph.observer-census.charge-groups.v1",
        release=RELEASE,
        run=RUN,
        manifest_sha256=PIN,
        unit="e/3",
        groups=results,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    inputs(parser)
    args = parser.parse_args()
    folder = args.material or args.archive / RUN / "material"
    info = check(args.archive, folder)
    require(sys.byteorder == "little", "Native array encoding")
    with tempfile.TemporaryDirectory(dir=args.scratch) as tmp:
        exe = Path(tmp) / "groups"
        subprocess.run(
            ["c++", "-O3", "-std=c++17", HERE / "groups.cpp", "-o", exe], check=True
        )
        lines = subprocess.check_output(
            [exe, folder, str(info["owners"])], text=True
        ).splitlines()
    result = analyse(lines)
    record(HERE / "readings.json", result, args.verify)
    for g in result["groups"]:
        print(g["n"], g["readings"], g["same_support"], g["total_variation"])


if __name__ == "__main__":
    main()
