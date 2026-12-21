"""Deduce undirected contacts from unweighted sets of visits on returns to 5."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys


OUT = Path(__file__).with_suffix(".json")
DATA = OUT.with_name("flags.json.gz")
HOME, SIZE, CAP = 5, 20, 3


def force(reports):
    """Every reported vertex needs at least one neighbour in the report."""
    links = [set() for _ in range(SIZE)]
    proof = []
    ordered = sorted(reports, key=lambda item: (len(item[1]), item[0]))
    while True:
        before = len(proof)
        for num, seen in ordered:
            for j in sorted(seen):
                if links[j] & seen:
                    continue
                possible = [i for i in seen if i != j and len(links[i]) < CAP]
                if not possible or len(links[j]) == CAP:
                    raise ValueError("Contradictory visit flags")
                if len(possible) == 1:
                    i = possible[0]
                    links[i].add(j)
                    links[j].add(i)
                    proof.append([num, j, i])
        if len(proof) == before or 2 * len(proof) == SIZE * CAP:
            return links, proof


def admits(links, seen):
    """A walk must reach every flagged home without passing through 5 again."""
    inside = seen - {HOME}
    first = links[HOME] & inside
    if not first:
        return False
    reached = {min(first)}
    while True:
        more = inside & set().union(*(links[i] for i in reached))
        if more <= reached:
            return reached == inside
        reached.update(more)


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    data = gzip.decompress(DATA.read_bytes())
    reports = []
    for n, (mask, _) in enumerate(json.loads(data), 1):
        assert 0 < mask < 1 << SIZE and not (mask >> HOME) & 1
        reports.append((n, {HOME} | {i for i in range(SIZE) if mask >> i & 1}))
    assert len(reports) == 8192
    # Closure is monotone on consistent reports. Find the first full closure.
    lo, hi = 0, len(reports)
    while hi > lo + 1:
        mid = (lo + hi) // 2
        if len(force(reports[:mid])[1]) * 2 == SIZE * CAP:
            hi = mid
        else:
            lo = mid
    links, proof = force(reports[:hi])
    assert all(len(s) == CAP for s in links)
    assert all(admits(links, seen) for _, seen in reports)
    # Recheck only the witnesses. Each entry names one report and one new edge.
    selected = {n for n, _, _ in proof}
    assert force([reports[n - 1] for n in sorted(selected)])[0] == links
    prior = len(force(reports[:lo])[1])
    assert prior < len(proof)
    counts = []
    for start in range(0, len(reports), 1024):
        recovered, rows = force(reports[start : start + 1024])
        assert all(a <= b for a, b in zip(recovered, links, strict=True))
        counts.append(len(rows))
    assert counts.count(len(proof)) == 7

    # Controls after decoding. Another cubic graph can explain a shorter prefix.
    rival = [s.copy() for s in links]
    for i, j in ((8, 17), (11, 10)):
        rival[i].remove(j)
        rival[j].remove(i)
    for i, j in ((8, 11), (17, 10)):
        rival[i].add(j)
        rival[j].add(i)
    assert all(len(s) == CAP for s in rival) and admits(rival, set(range(SIZE)))
    first_failure = next(n for n, s in reports if not admits(rival, s))
    assert first_failure == 137
    assert reports[8][1] == {1, 2, 5} and reports[5][1] == {5, 15}
    assert not admits(links, reports[8][1] - {1})
    assert not admits(links, reports[5][1] | {0})
    return dict(
        uncompressed_sha256=sha256(data).hexdigest(),
        reports=len(reports),
        first_full_closure=hi,
        edges_one_report_earlier=prior,
        distinct_witnesses=len(selected),
        report_vertex_neighbour=proof,
        neighbours=[sorted(s) for s in links],
        forced_per_1024=counts,
        rival_first_failure=first_failure,
    )


def verify():
    result = collect()
    if result != json.loads(OUT.read_text()):
        raise ValueError("Visit certificate changed")
    return result


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
