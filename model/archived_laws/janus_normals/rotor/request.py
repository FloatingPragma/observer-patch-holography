"""Recover the sign from ordinary pages. Keep the paired control outside the reader."""
from collections import Counter
from hashlib import sha256
import json
from math import log, sqrt
from multiprocessing import Pool
from pathlib import Path
import sys

from . import arrival, challenge, challenge_kernel, early, loops, measure, request_kernel
from ...janus import network
from ...janus.split_reader.turn import dot


def classify(a, b):
    return 3 if a == b else 0 if a == network.opp[b] else int(dot(a, b) > 0)+1


def observe(book, hits, counts):
    signs = {}
    for (i, j), tally in hits.items():
        v = loops.signed(book[i][0])
        r = loops.signed(book[j][1])
        q = book[j][2][0]
        z = signs[j] = 1 if dot(v, q) > 0 else -1
        a, b = classify(r, v), classify(r, q)
        counts[a, b, classify(v, q)] += 1
        if a in (0, 3):
            tally[0] += 1
            tally[1] += int(r != network.pole(v, z))
    return signs


def compare(book, signs, old, launches):
    if signs != {j: z for i, j, z, heard in launches if z == heard}:
        raise ValueError("Different recovered signs")
    changes = 0
    for j, (new, before) in enumerate(zip(book, old, strict=True)):
        if new[:2] != before[:2]:
            raise ValueError("An early reply changed")
        if new[2] != before[2]:
            q, w, x, y = before[2]
            if j not in signs or new[2] != [network.opp[q], -w, x, -y]:
                raise ValueError("Third comparison changed beyond orientation")
            changes += 1
    return changes


def trial(root, pool, level, fresh, *, count=None):
    control = challenge.records()[level]
    first = control["first"]+200000*int(fresh)
    if count is None:
        count = control["count"]
    links = early.links(arrival.records()[level]["flags"])
    rings = early.circuits(links)
    hits = {key: [0, 0] for key in links}
    before, after = [0]*5, [0]*5
    status, counts = [0]*3, Counter()
    digest, original = sha256(), sha256()
    changed = None if fresh else 0
    sequence = measure.verified(root, pool, level, first, count,
                                request_kernel.install, request_kernel.independent)
    if not fresh:
        baseline = measure.verified(root, pool, level, first, count,
                                    challenge_kernel.install, challenge_kernel.independent)
    for seed, (line, book) in zip(range(first, first+count), sequence, strict=True):
        if json.loads(line)[0] != seed or any(home[0][3] != 1 for home in book):
            raise ValueError("Different opening")
        digest.update(line+b"\n")
        signs = observe(book, hits, counts)
        for ring in rings:
            status[loops.observe(book, ring, before, after, signs)] += 1
        if not fresh:
            earlier, old = next(baseline)
            original.update(earlier+b"\n")
            changed += compare(book, signs, old, json.loads(earlier)[3])
    if not fresh:
        if next(baseline, None) is not None:
            raise ValueError("Extra control")
        if count == control["count"] and (original.hexdigest() != control["digest"] or
                                         before != control["early"] or after != control["late"]):
            raise ValueError("Control or phase mismatch")
    return dict(level=level, first=first, count=count, digest=digest.hexdigest(),
                changed=changed, circuits=status, early=before, late=after,
                hits=[[i, j, *v] for (i, j), v in hits.items()],
                counts=[[*key, value] for key, value in sorted(counts.items())])


def estimate(row):
    values = (-1, -1/sqrt(5), 1/sqrt(5), 1)
    raw = question = transverse = 0.
    n = oblique = 0
    for a, b, c, count in row["counts"]:
        n += count
        raw += count*values[a]
        question += count*values[b]
        if c in (1, 2):
            oblique += count
            transverse += count*((2*c-3)*values[a]-values[b]/sqrt(5))

    def interval(x, size, bound=1):
        radius = bound*sqrt(2*log(400)/size)
        return x, x-radius, x+radius

    phases = [interval(loops.estimate(h)[0], sum(h), 3*sqrt(5)/2)
              for h in (row["early"], row["late"])]
    return [interval(raw/n, n), interval(question/n, n),
            interval(transverse/oblique, oblique), *phases]


def records():
    path = Path(__file__).with_name("request.jsonl")
    return [json.loads(row) for row in path.read_text().splitlines()]


if __name__ == "__main__":
    if len(sys.argv) > 1:
        with Pool(6) as pool:
            for fresh in (False, True):
                for level in (0, 1):
                    result = trial(sys.argv[1], pool, level, fresh)
                    print(json.dumps(result, separators=(",", ":")), flush=True)
    else:
        for record in records():
            print(record["first"], record["changed"], estimate(record))
