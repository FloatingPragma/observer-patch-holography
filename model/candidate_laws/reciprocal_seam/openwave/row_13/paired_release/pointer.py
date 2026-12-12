"""Construct the complete six-tip coherent projection out of returned stock permutations."""

import argparse
import json
from fractions import Fraction as F
from itertools import pairwise, permutations, product
from pathlib import Path

import numpy as np

from ..released_field.complete_sphere import enrollment, require
from .equal_current import exchange_paths
from .measure import HERE


def run(archive):
    graph = enrollment(archive)
    source = json.loads((HERE / "readings.json").read_bytes())
    eps = np.zeros((3, 3, 3), dtype=int)
    for i, j, k in permutations(range(3)):
        eps[i, j, k] = 1 if (j - i) % 3 == 1 else -1
    signal = np.einsum("abc,ade,bfg,chi->defghi", eps, eps, eps, eps).ravel()
    group = []
    addresses = np.arange(729).reshape((3,) * 6)
    matrix = np.zeros((729, 729), dtype=int)
    for order in permutations(range(3)):
        for flips in product((0, 1), repeat=3):
            swap = [2 * i + (j ^ flips[i]) for i in order for j in range(2)]
            sign = int(eps[order]) * (-1) ** sum(flips)
            group.append((sign, swap))
            matrix[np.arange(729), addresses.transpose(swap).ravel()] += sign
    require(np.array_equal(matrix, np.outer(signal, signal)), "Full signed pointer")
    require(np.count_nonzero(signal) == 48 and signal @ signal == 48, "Unit projection")
    routes = {}
    for name, case in source["cases"].items():
        t = case["writes"]
        tips = [i for pair in t["pairs"] for i in pair]
        stocks = t["initial_stocks"].copy()
        for c, b in zip(t["centres"], t["thirds"], strict=True):
            stocks[c], stocks[b] = 4, 5
        zero = {(i, j): F(0) for i in graph for j in graph[i]}
        # Full exchange amplitudes and increments do not depend on the
        # prior field. The same terminal tours work for all eight branches.
        records = []
        for sign, perm in group:
            paths = exchange_paths(
                graph, stocks, zero, tips, [tips[i] for i in np.argsort(perm)]
            )["paths"]
            labels = list(range(len(graph)))
            for path in paths:
                steps = list(pairwise(path))
                for i, j in steps + steps[:-1][::-1]:
                    labels[i], labels[j] = labels[j], labels[i]
            require(
                all(labels[tips[i]] == tips[j] for i, j in enumerate(perm)),
                "Exact ordering",
            )
            require(
                all(labels[i] == i for i in graph if i not in tips),
                "Other labels restored",
            )
            records.append(paths)
        routes[name] = records
    return {
        "release": source["release"],
        "level1_manifest_sha256": source["level1_manifest_sha256"],
        "basis_words": 729,
        "signed_permutations": group,
        "returned_paths_by_permutation": routes,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = json.loads(json.dumps(run(args.archive)))
    dest = HERE / "pointer.json"
    if args.write:
        dest.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    else:
        require(result == json.loads(dest.read_bytes()), "Coherent detector changed")
    print("48 signed permutations over all 729 columns")
