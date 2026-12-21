"""Predict the other observers from two raw local face sums at settlement."""

from itertools import combinations, product
import json
from pathlib import Path
import sys

import numpy as np

from model.candidate_laws.duet.openwave.calorimeter.release import setup
from model.candidate_laws.duet.receipts import same
from . import start

OUT = Path(__file__).with_suffix(".json")


def candidates():
    (_, D, _), _, C, _ = setup()
    identity = np.eye(12, dtype=int)
    A = 5 * identity - C.T @ C
    K = 25 * identity + 6 * A + A @ A
    B = K - K[0]
    assert np.array_equal((5 * identity - A) @ K, 120 * identity - 10)
    assert not (D @ C).any()
    bound = 2 * np.abs(B).sum(axis=1)
    for s, t in product((1, -1), repeat=2):
        sim = start.calibrated(s, t)
        assert np.array_equal(abs(C), abs(sim.cycles))
        assert tuple(sim.mesh.pair[18]) == (6, 15)
        # Reference with the required divergence. No hypothesis about
        # a detector meeting or which pairs actually cancelled.
        ref = sim.electric.copy()
        ref[18] += t
        assert np.array_equal(D @ ref, 1 - sim.initial)
        offset = B @ (C.T @ ref)
        ranges = [
            range(int((-b - a + 119) // 120), int((b - a) // 120) + 1)
            for a, b in zip(offset, bound, strict=True)
        ]
        assert tuple(ranges[0]) == (0,)
        moves = np.array(list(product(*ranges)))
        e = ref + moves @ C.T
        ok = np.abs(e @ C).max(axis=1) <= 2
        for field in e[ok]:
            yield dict(
                s=s,
                t=t,
                field=field.tolist(),
                cost=int(field @ field),
                sums=(sim.cycles.T @ field).tolist(),
            )


def sufficient(rows, size, full):
    for faces in combinations(range(12), size):
        seen = {}
        for i, row in enumerate(rows):
            key = tuple(row["sums"][f] for f in faces)
            label = i if full else row["s"] == row["t"]
            if seen.setdefault(key, label) != label:
                break
        else:
            yield list(faces)


def collect(stable, archive):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rows = list(candidates())
    sim = start.opening(1, 1)
    # Independent dynamical enumeration. Every algebraic possibility
    # actually occurs, and both enumerations agree on all 30 seams.
    graph = stable["terminals_for_both_starts"]
    assert len(rows) == len(graph) == 10
    for row in rows:
        matches = [
            r
            for r in graph
            if (r["s"], r["t"], r["contrasts"]) == (row["s"], row["t"], row["sums"])
        ]
        assert len(matches) == 1
        edges = [
            [a, b, z]
            for (a, b), z in zip(sim.mesh.pair.tolist(), row["field"], strict=True)
            if z
        ]
        assert sorted(edges) == sorted(matches[0]["edges"])
    assert not list(sufficient(rows, 1, False))
    relation = list(sufficient(rows, 2, False))
    full = list(sufficient(rows, 2, True))
    assert len(relation) == 16
    assert full == [[0, 4], [0, 5], [3, 4], [3, 5]]
    readers = []
    for a, b in full:
        readers.append(sorted(set(sim.face_homes[a]).intersection(sim.face_homes[b])))
    assert readers == [[], [0, 1], [10, 11], []]
    predicted = {}
    for reader, faces in (("1", (0, 5)), ("11", (3, 4))):
        table = {tuple(row["sums"][f] for f in faces): i for i, row in enumerate(rows)}
        assert len(table) == len(rows)
        hits = []
        for trial in archive["runs"]:
            reports = trial["reports"]
            measured = {q["face"]: q["contrast"] for q in reports[reader]}
            key = tuple(measured[f] for f in faces)
            chosen = table[key]
            hits.append(chosen)
            forecast = rows[chosen]
            assert [forecast["s"], forecast["t"]] == [trial["s"], trial["t"]]
            for home, pair in reports.items():
                if home == reader:
                    continue
                for q in pair:
                    f = q["face"]
                    assert forecast["sums"][f] == q["contrast"]
                    assert [forecast["field"][j] for j in sim.face_edges[f]] == q[
                        "electric"
                    ]
        predicted[reader] = hits
    assert predicted["1"] == predicted["11"]
    return dict(
        rows=rows, relation=relation, full=full, readers=readers, predicted=predicted
    )


def read(name):
    return (OUT.parent / name).read_text()


def verify(stable=None, archive=None):
    data = collect(
        stable or json.loads(read("settlement.json")),
        archive or json.loads(read("late.json")),
    )
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(
            json.dumps(
                collect(
                    json.loads(read("settlement.json")), json.loads(read("late.json"))
                ),
                indent=2,
            )
            + "\n"
        )
    print(verify()["predicted"])
