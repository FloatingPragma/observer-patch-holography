"""One complete sphere and the 79 single-omission tests with the same receiver."""

import argparse
import json
from collections import Counter
from fractions import Fraction
from hashlib import file_digest
from heapq import heappop, heappush
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RECEIPTS = HERE.parents[3] / "cloud" / "receipts"
DEFAULT = Path(
    "/Volumes/My Passport/OPH Universes/Reciprocal Seam v5/20261216-v5-r13952-02/observations"
)
INDEX = "444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b"


def checked(path, sha):
    with path.open("rb") as fh:
        if file_digest(fh, "sha256").hexdigest() != sha:
            raise ValueError(path.name)
    return path


def data(root):
    link = json.loads(checked(RECEIPTS / "campaign.json", INDEX).read_bytes())["runs"][
        "level1"
    ]
    report = json.loads(
        checked(RECEIPTS / link["manifest"], link["sha256"]).read_bytes()
    )
    assert (report["job"], report["seed"], report["shot"]) == (
        "20261216-v5-r13952-02",
        2026120113,
        0,
    )
    key = "level1/level1-seed2026120113.npz"
    sha = report["files"][key]["sha256"]
    with np.load(checked(root / key, sha)) as book:
        electric = book["electric"]
        peers = book["neighbors"]
        direct = book["first_receipts"][0]
    assert len(direct) == 80 and np.all(direct != 65535)
    truth = {x: (int(v >> 4), int(v & 3)) for x, v in enumerate(direct)}
    graph = {
        i: {int(y): s for s, y in enumerate(row) if electric[i, s] != -128}
        for i, row in enumerate(peers)
    }
    for i, row in graph.items():
        for y, s in row.items():
            assert electric[i, s] == -electric[y, graph[y][i]]
    return {"manifest_sha256": link["sha256"], "table_sha256": sha}, graph, truth


def solve(graph, keep, seed):
    heap = []
    for x, (n, p) in seed.items():
        heappush(heap, (n, p, x))
    answer = {}
    while heap:
        d, p, x = heappop(heap)
        if x in answer:
            continue
        assert x in keep
        answer[x] = (d, p)
        for y, s in graph[x].items():
            if y in keep:
                heappush(heap, (d + 1, s if d == 0 else p, y))
    return answer


def needs(graph, keep, truth):
    dips, slots = {0}, {0}
    for x in keep - {0}:
        d, p = truth[x]
        via = [
            graph[0][x] if y == 0 else truth[y][1]
            for y in graph[x].keys() & keep
            if truth[y][0] + 1 == d
        ]
        if not via:
            dips.add(x)
        if p not in via:
            slots.add(x)
    return dips, slots


def check(root):
    info, graph, truth = data(root)
    home = {0: (0, 3)}
    points = set(graph)
    assert solve(graph, points, home) == truth
    stats = Counter()
    examples = {}
    for deleted in sorted(points - {0}):
        keep = points - {deleted}
        exits = graph[deleted].keys() & keep
        target = {x: truth[x] for x in keep}
        dips, slots = needs(graph, keep, target)
        assert dips <= slots <= exits | {0}
        imports = {x: truth[x] for x in slots}
        assert solve(graph, keep, home | {x: truth[x] for x in exits}) == target
        assert solve(graph, keep, imports) == target
        dates = solve(graph, keep, {x: truth[x] for x in dips})
        assert all(dates[x][0] == truth[x][0] for x in keep)
        for x in slots - {0}:
            drop = solve(graph, keep, {i: v for i, v in imports.items() if i != x})
            assert drop.get(x) != target[x]
        shifted = solve(
            graph,
            keep,
            {
                x: (d + (Fraction(1, 1000) if x not in dips else 0), p)
                for x, (d, p) in imports.items()
            },
        )
        assert all(target[x][0] == shifted[x][0] for x in keep)
        errors = {x for x in keep if target[x][1] != shifted[x][1]}
        assert slots - dips <= errors
        stats["cuts"] += 1
        stats["rim_imports_excluding_home"] += len(exits - {0})
        stats["positive_minima"] += len(dips - {0})
        stats["slot_only"] += len(slots - dips)
        stats["cuts_requiring_slot_only"] += int(bool(slots - dips))
        stats["shifted_slot_errors"] += len(errors)
        if slots - dips and "tie" not in examples:
            x = min(slots - dips)
            examples["tie"] = {
                "deleted": deleted,
                "origin": x,
                "port": target[x][1],
                "shifted_port": shifted[x][1],
                "stamp": target[x][0],
            }
    return {
        "campaign_sha256": INDEX,
        **info,
        "receiver": 0,
        "counts": dict(stats),
        "examples": examples,
    }


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path, default=DEFAULT)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    out = check(args.root)
    if args.write:
        (HERE / "small.json").write_text(json.dumps(out, indent=2) + "\n")
    elif out != json.loads((HERE / "small.json").read_text()):
        raise ValueError("changed receipt")
    print(out)
