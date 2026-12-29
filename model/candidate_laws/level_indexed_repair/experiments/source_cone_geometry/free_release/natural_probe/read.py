"""Unforced last-surplus flights, including controls for direction and station memory."""

import argparse
from collections import defaultdict
from hashlib import sha256
import gzip
from itertools import combinations
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
SOURCE = LAW / "experiments/particle_identification/joint/pair_line/return_scan/natural"
PLAN = "d3da40ccef7bdaa5d563c93a721bd9108c4c899a6486065d171862fee0df6290"
LEVELS = (0, 1, 2, 3, 202)


def remount(level, walk):
    """Verify that the entire walk is a compatible suffix of the native local pages."""
    sys.path.insert(0, str(LAW))
    from engine import Settlement
    from opening import prepare

    bank = Settlement(prepare(level)).advance()
    assert bank.settled
    names = {
        str(2 * int(name) + lane): 2 * i + lane
        for i, name in enumerate(bank.a.names)
        for lane in range(2)
    }
    pages = defaultdict(list)
    for u, v, send, receive, debit, credit in walk:
        j = names[u]
        assert int(bank.near[j, send & 7]) == (bank.a.sink if v is None else names[v])
        pages[j].append((send, debit))
        if v is not None:
            k = names[v]
            assert int(bank.priority[k, (receive & 7) - 3]) == j
            pages[k].append((receive, credit))
    for j, suffix in pages.items():
        book = bank.words(j)
        assert bytes(w for w, _ in suffix) == book[-len(suffix) :].tobytes()
        c, d = int(bank.credit[j]), int(bank.debit[j])
        for w, ordinal in reversed(suffix):
            if (w & 7) < 3:
                assert d == ordinal
                d -= 1
            else:
                assert c == ordinal
                c -= 1
        assert int(bank.a.stock[j]) + c - d == 1 + (j == names[walk[0][0]])
    # Stations not represented in the cut retain their final holdings. Separate
    # sinks include the domain collector and the bounded opening's absorbers.
    assert all(int(bank.stock[j]) == 1 for j in range(bank.a.sink) if bank.a.active[j])
    print(
        f"verified native local suffixes on Level {level}", file=sys.stderr, flush=True
    )


def read(row):
    walk = row["lastWalk"]
    doors, visits = {}, defaultdict(list)
    edges = set()
    repeats = 0
    for i, (u, v, w, r, debit, credit) in enumerate(walk):
        assert w & 7 < 3 and debit > 0
        if v is None:
            assert i == len(walk) - 1 and r is None and credit is None
            continue
        assert 3 <= (r & 7) < 6 and w >> 3 == r >> 3 and credit > 0
        assert walk[i + 1][0] == v
        repeats += (u, v) in edges
        edges.add((u, v))
        door = (u, w & 7)
        assert doors.setdefault(door, v) == v
        if i:
            visits[u].append(i)
    groups = []
    examples = []
    for n in range(3):
        by = defaultdict(list)
        for u, indices in visits.items():
            for i in indices:
                if i >= n:
                    previous = tuple(s[0] for s in walk[i - n : i])
                    key = (u, previous, walk[i - 1][2] >> 3, walk[i][2] >> 3)
                    by[key].append(i)
        groups.append(len(by))
        triples = []
        for indices in by.values():
            for ijk in combinations(indices, 3):
                if len({walk[i][1] for i in ijk}) == 3:
                    triples.append(ijk)
                    break
        # Every enrolled station had at most three departures in the tail.
        # Thus there is at most one triple per group and the minimum is exact.
        assert all(len(indices) <= 3 for indices in by.values())
        examples.append(
            sorted(triples, key=lambda t: (walk[t[2]][4] - walk[t[0]][4], t))
        )
    negative = sum(
        len({(walk[i][2] & 7) % 2 for i in indices}) == 3 for indices in visits.values()
    )
    assert not negative

    correct = 0
    for indices in visits.values():
        for a, b in zip(indices, indices[1:]):
            wa, wb = walk[a], walk[b]
            assert wb[4] == wa[4] + 1
            assert (wb[2] & 7) == ((wa[2] & 7) + 1) % 3
            correct += 1
    # Read only the first two receiver identities to define the two allowed
    # passive successors. Then expose the third ticket, without selecting on it.
    choices = []
    for indices in visits.values():
        if len(indices) >= 3:
            a, b, c = indices[:3]
            if walk[a][1] != walk[b][1]:
                choices.append((walk[a][1], walk[b][1], walk[c][1]))
    assert len(choices) == len(examples[0])
    assert all(third not in (first, second) for first, second, third in choices)
    motifs, continuations = [], []
    path = [t[0] for t in walk] + [None]
    for i in range(len(walk) - 3):
        if path[i] == path[i + 2] == path[i + 4] and path[i + 1] != path[i + 3]:
            motifs.append(i)
            if (
                i + 4 < len(walk)
                and path[i + 5] is not None
                and len({path[i + 1], path[i + 3], path[i + 5]}) == 3
            ):
                continuations.append(i)
    assert len(motifs) == row["counts"]["globalOne"]
    assert motifs == continuations
    return {
        "workingTickets": len(walk) - 1,
        "repeatedDirectedEdges": repeats,
        "groupsByIngressDepth": groups,
        "threeExitGroups": [len(t) for t in examples],
        "twoBinTriples": negative,
        "firstToLaterDoorForecasts": correct,
        "fourthVisits": sum(len(x) >= 4 for x in visits.values()),
        "distinctSuccessorsAfterDoubleReturn": [len(continuations), len(motifs)],
        "exampleDoubleAndThird": walk[motifs[0] : motifs[0] + 5] if motifs else [],
        "shortestStationTriple": [walk[i] for i in examples[0][0]]
        if examples[0]
        else [],
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--native",
        action="store_true",
        help="replay the five unaltered standard settlements",
    )
    p.add_argument("--record", action="store_true", help="create a missing result file")
    a = p.parse_args()
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    books = json.loads(gzip.decompress((SOURCE / "books.json.gz").read_bytes()))
    out = {}
    for level in LEVELS:
        row = books[str(level)]
        if a.native:
            remount(level, row["lastWalk"])
        out[str(level)] = v = read(row)
        print(
            level,
            v["threeExitGroups"],
            v["distinctSuccessorsAfterDoubleReturn"],
            v["repeatedDirectedEdges"],
            v["firstToLaterDoorForecasts"],
        )
    expected = HERE / "results.json"
    if a.record:
        with expected.open("x") as f:
            json.dump(out, f, indent=2)
            f.write("\n")
    assert out == json.loads(expected.read_text())


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
