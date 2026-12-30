"""Identify the deposited residue from one run and certify the fixed panel size."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
reader = run_path(str(HERE / "pair_read.py"))
q, offsets, near = reader["q"], reader["shifts"], reader["geom"]["near"]


def local_count(books):
    """Only the 36 nonzero registers. Discard addresses of the counterparties."""
    return sum(weight * (1 if op % 8 < 3 else -1)
               for u, weight in q.items()
               for op in bytes.fromhex(books.get(str(u), ""))) % 3


def endpoints(books):
    """Only first and last issue at each reporter. An idle reporter adds zero."""
    for u in offsets:
        doors = [op % 8 for op in bytes.fromhex(books.get(str(u), "")) if op % 8 < 3]
        if doors:
            yield u, doors[0], doors[-1]


def local_turns(books):
    return sum(offsets[u][(last + 1) % 3] - offsets[u][first]
               for u, first, last in endpoints(books)) % 3


def disjoint_edges(omit):
    """Construct a certificate leaving out one specified zero-weight relay."""
    paired = {}

    def add(u, seen):
        for v in near(u):
            if v == omit or v not in offsets or v in seen:
                continue
            seen.add(v)
            if v not in paired or add(paired[v], seen):
                paired[v] = u
                return True
        return False

    for u in sorted(q):
        assert add(u, set())
    assert len(paired) == 36 and set(paired.values()) == q.keys()
    assert set(paired).isdisjoint(q) and omit not in paired
    assert all(v in near(u) and u in near(v) for v, u in paired.items())
    return paired


def read(name):
    with gzip.open(HERE.parent / (name + ".json.gz"), "rt") as f:
        return json.load(f)


def score(step):
    books = step["books"]
    counted, turned = local_count(books), local_turns(books)
    assert counted == turned == sum(q.get(u, 0) for u in step["grants"]) % 3
    return counted


def audit():
    assert len(offsets) == 85 and len(q) == 36 and q.keys() <= offsets.keys()
    for relay in offsets.keys() - q.keys():
        disjoint_edges(relay)
    region = read("transfer/junction_region")
    singles = [row for rows in region["edges"].values() for row in rows]
    triples = [row for rows in region["triples"].values() for row in rows]
    assert len(singles) == 420 and len(triples) == 198
    for rows in region["triples"].values():
        # Include the addresses of all active issuers in this weaker report.
        last_only = {tuple((u, j) for u, _, j in endpoints(row["issue"]["books"]))
                     for row in rows}
        assert len(last_only) == 1
        assert {local_count(row["issue"]["books"]) for row in rows} == {0, 1, 2}
    for row in singles + triples:
        score(row["issue"])
    # The same two readers on older matched releases, including marked issues.
    totals = Counter()
    for name in ("books", "held", "shifted", "doses", "more"):
        archive = read(name)
        assert set(offsets) <= set(archive["parked"])
        for case in archive["cases"].values():
            for step in (*case["stages"], case["task"], case["noise"], case["probe"]):
                if step:
                    totals[score(step)] += 1
    assert totals == {0: 1244, 1: 100, 2: 100}
    return totals


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    print(audit())
