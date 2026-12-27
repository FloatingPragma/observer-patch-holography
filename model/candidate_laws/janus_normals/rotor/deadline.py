"""Audit how many extra trips the already recorded direct circuits would need."""
from hashlib import sha256
import json
from multiprocessing import Pool
from pathlib import Path
import sys

from . import arrival, early, loops, measure, relay, request, request_kernel


def recount(root, pool, level):
    direct = request.records()[2+level]
    first, count = direct["first"], direct["count"]
    origins = {i for i, *_ in relay.records()[2*level]["hits"]}
    rings = early.circuits(early.links(arrival.records()[level]["flags"]))
    circuits = [[ring, len(origins.intersection(ring)), 0] for ring in rings]
    lines = measure.verified(root, pool, level, first, count,
                             request_kernel.install, request_kernel.independent)
    digest = sha256()
    for line, book in lines:
        digest.update(line+b"\n")
        for record in circuits:
            axes = [loops.signed(book[h][0]) for h in record[0]]
            if all(abs(loops.dot(p, axes[t-1])) < 1 for t, p in enumerate(axes)):
                record[2] += 1
    if digest.hexdigest() != direct["digest"] or sum(r[2] for r in circuits) != direct["circuits"][2]:
        raise ValueError("Different direct panel")
    return dict(first=first, digest=digest.hexdigest(), circuits=circuits)


def required(row, ratio, forward=3):
    """Lower bound on the mean fraction turning early with no direct hold."""
    total, n = 0, 0
    for ring, extra, weight in row["circuits"]:
        if len(ring) != 5:
            raise ValueError("Expected five homes")
        delay = 2*extra*ratio
        total += weight*121*delay/(121*forward+73*delay)
        n += 5*weight
    return total/n


def records():
    path = Path(__file__).with_name("deadline.jsonl")
    return [json.loads(row) for row in path.read_text().splitlines()]


if __name__ == "__main__":
    with Pool(6) as pool:
        for index in (0, 1):
            print(json.dumps(recount(sys.argv[1], pool, index), separators=(",", ":")), flush=True)
