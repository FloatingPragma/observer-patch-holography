"""Identify the third home from receipts, then read the orientation test on public pages."""
from functools import partial
from hashlib import sha256
import json
from math import log, sqrt
from multiprocessing import Pool
from pathlib import Path
import sys

from . import arrival, early, loops, measure, relay_kernel, request, request_kernel
from .. import return_net
from ...janus import network


def chart(seals):
    # At settlement home 0 has all seals. Match incoming prefixes across
    # openings. Require a unique author even for the short prefixes.
    n = len(seals[0])
    answers = {}
    for h in range(n):
        for size in range(1, 4):
            words = tuple(release[h][0][:size] for release in seals)
            if words in answers:
                raise ValueError("Ambiguous author")
            answers[words] = h
    near = []
    for h in range(n):
        row = []
        for slot in range(3):
            prefix = tuple(release[h][1][slot] for release in seals)
            row.append(answers[prefix])
        if h in row or len(set(row)) != 3:
            raise ValueError("Invalid receipt")
        near.append(row)
    if any(near[j][len(seals[0][i][1][k])-1] != i
           for i, row in enumerate(near) for k, j in enumerate(row)):
        raise ValueError("Inconsistent prefix length")
    return near


def calibration(level, first, n=12):
    seals, hashes = [], []
    for seed in range(first, first+n):
        asks = request_kernel.Requests(level, seed)
        pages, books, _ = return_net.settle(level, seed, 1, seed % 3, prepare=asks.prepare,
                                           service=arrival.respond, challenge=asks)
        seals.append(books[0][-1])
        hashes.append(network.digest(pages, books))
    return chart(seals), hashes


def contacts(near, links):
    recovered = [(i, j) for j, (_, _, i) in enumerate(near) if near[i][0] == j]
    if recovered != links:
        raise ValueError("Receipt chart disagrees with early detector")
    paths = [(i, near[i][1], j) for i, j in links if near[near[i][1]][2] == i]
    chosen, used = [], set()
    for path in paths:
        if used.isdisjoint(path):
            chosen.append(path)
            used.update(path)
    return paths, chosen


def read(book, path):
    i, k, j = path
    v = loops.signed(book[i][0])
    a, b, q = book[k][2][0], book[i][1][0], book[j][2][0]
    s = network.side(a, b)
    # Discard all three orientations for the prediction given s.
    a, b, q = (min(u, network.opp[u]) for u in (a, b, q))
    h = network.side(v, a)*network.side(a, b)*network.side(b, q)*network.side(q, v)
    matched = a in (v, network.opp[v])
    return s, h, v, matched


def effects(book, twin, path):
    i, k, j = path
    if book[k][2][0] != twin[k][2][0]:
        raise ValueError("The first request changed")
    for h, slot in ((i, 1), (j, 2)):
        if book[h][slot][0] != network.opp[twin[h][slot][0]]:
            raise ValueError("Missing intervention")
    changed = []
    for home, (a, b) in enumerate(zip(book, twin, strict=True)):
        for t, (x, y) in enumerate(zip(a, b, strict=True)):
            if loops.signed(x) != loops.signed(y):
                if home != j or t == 0:
                    raise ValueError("A different signed direction changed")
                changed.append(t)
    _, _, v, _ = read(book, path)
    hit = int(loops.signed(book[j][1]) in (v, network.opp[v]))
    return hit, int(1 in changed), int(2 in changed)


def panel(root, pool, level, direct, paths, chosen, hashes, *, count=None, pairs=None):
    control = request.records()[2+level]
    if count is None:
        count = control["count"]
    if pairs is None:
        pairs = (256, 512)[level]
    first = control["first"] + (0 if direct else 200000)
    kernel = request_kernel if direct else relay_kernel
    lines = measure.verified(root, pool, level, first, count, kernel.install, kernel.independent)
    reference = paths[0]
    if reference[2] != 0:
        raise ValueError("No route to zero")
    if not direct:
        switch = reference[1]
        twins = measure.verified(root, pool, level, first, pairs,
                                 partial(kernel.install, reverse=switch),
                                 partial(kernel.independent, reverse=switch))
    rings = early.circuits(early.links(arrival.records()[level]["flags"]))
    digest, flips = sha256(), sha256()
    hits = {key: [0]*4 for key in paths}
    scores = [[0]*4 for _ in range(2)]
    negative = 0
    before, after = [0]*5, [0]*5
    status, paired = [0]*3, [[0]*4 for _ in range(2)]
    for index, (line, book) in enumerate(lines):
        seed, checksum, _ = json.loads(line)
        if seed != first+index or any(rows[0][3] != 1 for rows in book):
            raise ValueError("Unexpected opening")
        if direct and index < len(hashes) and checksum != hashes[index]:
            raise ValueError("Different calibration journal")
        digest.update(line+b"\n")
        for path, bins in hits.items():
            i, k, j = path
            s, h, v, aligned = read(book, path)
            r = loops.signed(book[j][1])
            if r in (v, network.opp[v]):
                error = int(r != network.pole(v, s*h))
                bins[2*int(h < 0)+error] += 1
            if path in chosen:
                negative += int(h < 0)
                scores[int(aligned)][request.classify(r, network.pole(v, s))] += 1
        signs = {j: network.side(loops.signed(book[i][0]), book[j][2][0])
                 for ring in rings for i, j in zip(ring[-1:]+ring[:-1], ring, strict=True)}
        for ring in rings:
            status[loops.observe(book, ring, before, after, signs)] += 1
        if not direct and index < pairs:
            line2, twin = next(twins)
            if json.loads(line2)[0] != seed:
                raise ValueError("Different replica")
            flips.update(line2+b"\n")
            hit, a, b = effects(book, twin, reference)
            paired[hit][2*a+b] += 1
    if not direct and next(twins, None) is not None:
        raise ValueError("Unexpected replica")
    if direct and count == control["count"] and digest.hexdigest() != control["digest"]:
        raise ValueError("Direct control changed")
    return dict(level=level, first=first, count=count, digest=digest.hexdigest(),
                hits=[[*path, *bins] for path, bins in hits.items()], chosen=chosen,
                scores=scores, negative=negative, circuits=status, early=before, late=after,
                paired=None if direct else paired, reverse=None if direct else flips.hexdigest())


def estimate(row):
    def interval(x, size, bound):
        radius = bound*sqrt(2*log(400)/size)
        return x, x-radius, x+radius

    n = row["count"]*len(row["chosen"])
    scores = [interval(early.limits(h)[0], sum(h), 1) for h in row["scores"]]
    phases = [interval(loops.estimate(h)[0], sum(h), 3*sqrt(5)/2)
              for h in (row["early"], row["late"])]
    return [*scores, interval(row["negative"]/n, n, .5), *phases]


def records():
    path = Path(__file__).with_name("relay.jsonl")
    return [json.loads(row) for row in path.read_text().splitlines()]


if __name__ == "__main__":
    if len(sys.argv) > 1:
        with Pool(6) as pool:
            for size in (0, 1):
                near, hashes = calibration(size, 52200000+100000*size)
                paths, chosen = contacts(near, early.links(arrival.records()[size]["flags"]))
                for direct in (True, False):
                    row = panel(sys.argv[1], pool, size, direct, paths, chosen, hashes)
                    print(json.dumps(row, separators=(",", ":")), flush=True)
    else:
        for record in records():
            print(record["first"], estimate(record))
