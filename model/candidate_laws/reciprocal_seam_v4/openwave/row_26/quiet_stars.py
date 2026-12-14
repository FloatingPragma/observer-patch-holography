"""Level 4 eligible junctions, using both the settled load and the sharp charge."""

from itertools import combinations
from pathlib import Path

import numpy as np

from ....reciprocal_seam.runs.replay import verify_electric_sphere
from ...research.free_records.box import cli
from ..rest_reference import step

OUT = Path(__file__).with_suffix(".json")
EDGES = ((0, 1), (0, 2), (0, 3), (1, 4), (1, 5))
TARGETS = ("LCCCVV", "CLVVCC")
CHARGE = {"V": 0, "U": 0, "C": 1, "D": -3, "L": -3}
GOALS = [[CHARGE[c] for c in target] for target in TARGETS]


def stocks(loads, charges):
    names = {(0, 0): "V", (1, 0): "U", (1, 1): "C", (1, -3): "L", (2, -3): "D"}
    return [names[k] for k in zip(loads, charges, strict=True)]


def balanced(q):
    """Supplied outward readings for a fresh copy, exterior set to zero."""
    assert sum(q) == 0
    return [q[0] + q[2] + q[3], *[-x for x in q[2:]]]


def read(mounted=False):
    step.wire(mounted)
    with np.load(step.s.RUNS / "level4-seed2026120113.npz") as data:
        digest = verify_electric_sphere(data)
        graph, raw, electric = (
            data[k] for k in ("neighbors", "primary_rows", "electric")
        )
        ports, _ = step.s.native_inputs(graph, data["reverse"], raw)
    initial = stocks(raw[:, 0], electric[:, 5])
    final = stocks(raw[:, 1], electric[:, 6])
    depths = np.ascontiguousarray(raw[:, 8:14]).view("<u2")
    links = [{j: int(depths[i, s]) for s, j in row} for i, row in enumerate(ports)]
    matches, lost, marked, rearranged = [], [], [], []
    summaries = [
        dict(
            contacts=0,
            six=0,
            initial=0,
            charges_only=0,
            stocks=0,
            inventory=0,
            middle=0,
            middle_charges=0,
            middle_stocks=0,
        )
        for _ in range(2)
    ]
    for i, row in enumerate(ports):
        for slot, j in row:
            if j < i:
                continue
            strict = int(raw[i, 4 + slot]) >> 4
            stats = summaries[strict]
            stats["contacts"] += 1
            if len(links[i]) != 3 or len(links[j]) != 3:
                continue
            a, b = (j, i) if strict and raw[i, 0] else (i, j)
            left = sorted(links[a], key=links[a].get)
            right = sorted(links[b], key=links[b].get)
            middle = left[1] == b and right[1] == a
            left.remove(b)
            right.remove(a)
            ids = [a, b, *left, *right]
            assert len(set(ids)) == 6
            assert sum(x in links[y] for x, y in combinations(ids, 2)) == 5
            stats["six"] += 1
            stats["middle"] += int(middle)
            before = "".join(initial[k] for k in ids)
            after = "".join(final[k] for k in ids)
            q = electric[ids, 6].tolist()
            info = dict(
                sites=ids,
                depths=[links[ids[x]][ids[y]] for x, y in EDGES],
                stocks=after,
                charges=q,
            )
            if strict:
                assert before[:2] == "VD" and after[:2] in ("LU", "UL")
                if middle:
                    marked.append(info)
            if before in TARGETS:
                stats["initial"] += 1
                if after not in TARGETS:
                    lost.append(dict(before=before, **info))
            if q in GOALS:
                stats["charges_only"] += 1
                stats["middle_charges"] += int(middle)
            if sorted(after) == sorted(TARGETS[0]):
                stats["inventory"] += 1
                if middle:
                    rearranged.append(info)
            if after in TARGETS:
                stats["stocks"] += 1
                stats["middle_stocks"] += int(middle)
                matches.append(dict(**info, zero_exterior_flux=balanced(q)))
    return dict(
        release=step.s.RELEASE,
        level=4,
        seed=step.s.SEED,
        manifest_sha256=step.PIN,
        archive_sha256=step.DIGEST,
        electric_sha256=digest,
        settled_charge_sum_thirds=int(electric[:, 6].sum()),
        edges=[list(x) for x in EDGES],
        strict=summaries[1],
        quiet=summaries[0],
        strict_middle=marked,
        middle_inventory=rearranged,
        lost=lost,
        matches=matches,
    )


if __name__ == "__main__":
    cli(read, __file__)
