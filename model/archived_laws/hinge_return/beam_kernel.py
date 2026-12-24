"""Test one fixed source score under matched changes off the direct route."""

from fractions import Fraction as Q
import json

import numpy as np

from .beam import Bench, SEED, survey
from .beam_reader import MIRROR, matchings, panel, rank

EXTRA = ((192, 256), (197, 199), (212, 215))


def scores(records):
    masks = list(records)
    change = np.array(
        [[Q(panel(p).get(m, 0), 8) for m in masks] for p in matchings()], dtype=object
    )
    chi = np.array([panel(MIRROR).get(m, 0) for m in masks], dtype=object)
    # The log reference decomposes into constant, chi and chi squared.
    assert not (change @ (chi * chi)).any()
    powers = np.stack([(records[m][:, 2:] ** 2).sum(axis=-1).ravel() for m in masks])
    return change @ powers, change @ chi


def solve(a, b):
    # Reduced rectangular system. Refuse a free variable or an inconsistent row.
    work = np.column_stack([a, b])
    for j in range(a.shape[1]):
        k = j + int(np.flatnonzero(work[j:, j])[0])
        work[[j, k]] = work[[k, j]]
        work[j] = work[j] / work[j, j]
        for i in range(len(work)):
            if i != j:
                work[i] -= work[i, j] * work[j]
    x = work[: a.shape[1], -1]
    assert np.array_equal(a @ x, b)
    return x


def fitted(records):
    data, target = scores(records)
    assert rank(data) == 5
    assert rank(data[:, :4] + data[:, 4:]) == 1
    assert not (
        data[list(matchings()).index(MIRROR), :4]
        + data[list(matchings()).index(MIRROR), 4:]
    ).any()
    w = solve(data[:, :4] - data[:, 4:], target)
    return np.concatenate([w, -w])


def trial(records):
    kernel = fitted(records)
    systems = []
    results = {}
    for extra in EXTRA:
        changed, raw = survey(Bench(extra=extra), False, SEED + 4)
        assert all(
            np.array_equal(changed[m][:, :2], records[m][:, :2]) for m in records
        )
        data, target = scores(changed)
        systems.append(np.column_stack([data, target]))
        gaps = data @ kernel - target
        worst = max(abs(gaps))
        results["-".join(map(str, extra))] = dict(
            records=raw,
            unchanged=sum(int(np.array_equal(changed[m], records[m])) for m in records),
            rank=rank(data),
            augmented=rank(systems[-1]),
            failures=int(np.count_nonzero(gaps)),
            worst=str(worst),
            mirror=str(gaps[list(matchings()).index(MIRROR)]),
        )
    all_rows = np.vstack(systems)
    return dict(
        kernel=list(map(str, kernel[:4])),
        changes=results,
        rank=rank(all_rows[:, :-1]),
        augmented=rank(all_rows),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    records, _ = survey(Bench(), False, SEED)
    return trial(records)


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
