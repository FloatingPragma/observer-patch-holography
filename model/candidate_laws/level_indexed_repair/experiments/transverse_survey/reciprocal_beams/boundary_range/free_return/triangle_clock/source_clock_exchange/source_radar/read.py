"""Identify consecutive receipts at 0 joined by one freely travelling unit."""

from argparse import ArgumentParser
from collections import Counter
from itertools import pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FREE = HERE.parents[2]
lab = run_path(str(FREE / "read.py"))
FACE = {13, 47, 51}


def lobes(hits):
    """An arc from v back to v can pay for one out-and-back side bound.

    The last arc closes at the same source position. Only the spatial
    triangle inequality is used across that join.
    """
    best = None
    for v in sorted(FACE):
        u, w = sorted(FACE - {v})
        pivots = [i for i, home in enumerate(hits) if home == v]
        doubled = hits + hits
        choices = Counter()
        for start, end in pairwise(pivots + [pivots[0] + len(hits)]):
            between = set(doubled[start + 1 : end])
            choices[(u in between, w in between)] += 1
        flexible = choices[True, True]
        for take in range(flexible + 1):
            nu = choices[True, False] + take
            nw = choices[False, True] + flexible - take
            if nu and nw and (best is None or nu * nw > best["product"]):
                best = dict(pivot=v, tips=[u, w], excursions=[nu, nw], product=nu * nw)
    return best


def scan():
    counts, hits = {}, []
    adjacent = {}
    for filename in ("books.json.gz", "held-books.json.gz"):
        for case, run in sorted(lab["load"](FREE / filename).items()):
            seed, mask = map(int, case.split("/"))
            reader = lab["Reader"](lab["site_books"](seed, mask))
            summary = Counter(grants=len(run["flights"]))
            for grant, raw in enumerate(run["flights"], 1):
                path, legs = reader.read(raw, 47)
                assert path[0] == 47 and path[-1] not in reader.sites
                visits = [i for i, h in enumerate(path) if h == 0]
                for left, right in pairwise(visits):
                    first, sent, last = legs[left - 1], legs[left], legs[right - 1]
                    a, b = first[2], last[2]
                    assert a[0] == b[0] == sent[1][0] == 0
                    assert sent[1][2] == a[2] and b[2] == a[2] + 1
                    assert a[1] + 1 == sent[1][1] == b[1] - 1
                    summary["echoes"] += 1
                    if (seed, mask, grant, a[2]) == (1503, 11, 36, 1932):
                        adjacent = dict(
                            credits=[a[2], b[2]],
                            path=path[left : right + 1],
                            tickets=[first[0], sent[0], last[0]],
                        )
                    visits_face = [i for i in range(left + 1, right) if path[i] in FACE]
                    sequence = [path[i] for i in visits_face]
                    if set(sequence) != FACE:
                        continue
                    summary["wholeFace"] += 1
                    two = lobes(sequence)
                    summary["twoLobes"] += int(two is not None)
                    hits.append(
                        dict(
                            seed=seed,
                            placement=mask,
                            grant=grant,
                            sourceCredits=[a[2], b[2]],
                            hops=right - left,
                            sourceTickets=[first[0], sent[0], last[0]],
                            faceReceipts=[
                                [path[i], legs[i - 1][2][2], legs[i - 1][0]]
                                for i in visits_face
                            ],
                            lobes=two,
                        )
                    )
            counts[case] = dict(summary)
    assert adjacent["path"] == [0, 7, 0] and adjacent["credits"] == [1932, 1933]
    return dict(cases=counts, encounters=hits, previousGap=adjacent)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Use the interpreter with assertions enabled")
    result = scan()
    target = HERE / "readings.json"
    text = json.dumps(result, indent=2, sort_keys=True) + "\n"
    if args.record:
        target.write_text(text)
    assert target.read_text() == text
    total = sum((Counter(x) for x in result["cases"].values()), Counter())
    held = [
        x for x in result["encounters"] if (x["seed"], x["placement"]) == (1503, 11)
    ]
    assert len(held) == 1 and held[0]["grant"] == 36
    assert held[0]["sourceCredits"] == [1933, 1934] and held[0]["hops"] == 674
    assert [h for h, _, _ in held[0]["faceReceipts"]] == [51, 47, 13, 13, 13, 47]
    assert held[0]["lobes"] == dict(
        pivot=47, tips=[13, 51], excursions=[1, 1], product=1
    )
    print(dict(total), held[0]["sourceTickets"])
