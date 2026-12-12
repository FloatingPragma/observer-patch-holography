"""Do first receipts give equal central intervals on the committed journal?"""

import argparse
from fractions import Fraction as Q
import json
from math import log, pi
from pathlib import Path

import numpy as np
from sympy import Matrix, ones

from .. import read as vacuum
from .....late_query import collect

HERE = Path(__file__).resolve().parent
ref = vacuum.ref
VIEWS = (1, 2, 3, 6, 9, 10, 3000, 7000, 7099, 7100, 7904)


def load(root):
    with np.load(collect.RECEIPT, allow_pickle=False) as trial:
        counts = trial["arrivals"]
    collect.check(counts)
    meta = collect.metadata()
    witness = json.loads(collect.WITNESS.read_bytes())
    assert meta["files"][meta["journal"]]["sha256"] == witness["journal_sha256"]
    if root:
        actual, first = collect.read(root)
        assert np.array_equal(actual, counts) and first == witness
    return counts[1:, :3, :].reshape(-1, 9), witness


def comparison(table, i, j):
    x, y = table[i - 1], table[j - 1]
    r = min(Q(int(b), int(a)) for a, b in zip(x, y, strict=True) if a)
    assert r > 1 and np.all(r.denominator * y >= r.numerator * x)
    return dict(
        first=i,
        last=j,
        minimum_ratio=str(r),
        minimum_relative_error=str((r - 1) / (r + 1)),
    )


def certificate(table, i):
    counts = Matrix(table[i - 1 : i + 9].tolist())
    full = counts.row_join(ones(10, 1))
    # A linear combination killing all nine weights with coefficients summing to 1.
    left = full.inv()[-1, :]
    assert left * counts == Matrix.zeros(1, 9) and sum(left) == 1
    return dict(
        start=i,
        counts=[list(map(int, row)) for row in counts.tolist()],
        determinant=int(full.det()),
        coefficients=list(map(str, left)),
        minimum_relative_error=str(1 / sum(map(abs, left))),
    )


def summary(counts):
    by_load = counts.reshape(3, 3).sum(axis=0)
    n = int(by_load.sum())
    singles = int(by_load[1])
    return dict(
        inlet_load=counts.tolist(),
        new=n,
        singles=singles,
        code_bits=2 * n - singles,
        independent_log_gain=round(n * log(7) - singles * log(5), 10),
    )


def pulse(history):
    # Reuse the probes on the one branch which restores them to A.
    psi = ref.prepare()
    out = []
    for word in history:
        losses = []
        for symbol in word:
            h = pi / 4 if symbol == 1 else pi / 3
            for tag in ("j", "b"):
                retained, *other = ref.visit(psi, tag, h)
                losses.append(sum(ref.home(leaf).trace().real for leaf in other))
                psi = retained
        rho = ref.home(psi)
        gain = 3 * rho[0, 0].real
        np.testing.assert_allclose(
            3 * rho, np.diag([gain, gain, 1]), rtol=0, atol=2e-14
        )
        rates = ref.read_home(rho)
        assert rates["A"] == rates["B"] == rates["H"]
        out.append(
            dict(
                three_equal=rates["H"],
                active_survival=ref.rnd(gain),
                rejected=ref.rnd(sum(losses)),
            )
        )
    return out


def record(root=None):
    data, origin = load(root)
    parent = vacuum.HERE / "record.json"
    prior = json.loads(parent.read_bytes())
    assert prior["manifests"][collect.RUN] == collect.MANIFEST
    meta = collect.metadata()
    assert prior["release"] == meta["release"]
    history = [
        [load for i, n in enumerate(row) for load in [i % 3] * int(n)]
        for row in data[:3]
    ]
    outcomes = pulse(history)
    for i, read in enumerate(outcomes):
        bits = summary(data[: i + 1].sum(axis=0))["code_bits"]
        assert read["active_survival"] == ref.rnd(2**-bits)
        assert read["three_equal"]["to_reference"] == ref.rnd(16 / 75 * 2**-bits)
    return dict(
        release=prior["release"],
        run=collect.RUN,
        observer_0=prior["path"][0],
        manifest_sha256=collect.MANIFEST,
        journal_sha256=origin["journal_sha256"],
        arrival_sha256=collect.digest(collect.RECEIPT),
        parent_sha256=collect.digest(parent),
        home_excluded=1,
        new_remote=int(data.sum()),
        commit_count=len(data),
        selected={str(i): summary(data[i - 1]) for i in VIEWS},
        bounds=[comparison(data, i, j) for i, j in [(1, 6), (1, 7904), (7000, 7904)]],
        windows=[certificate(data, i) for i in (1, 7895)],
        code_first_three=outcomes,
        per_commit_controls=dict(single=pulse([[1]] * 3), double=pulse([[2]] * 3)),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    print(json.dumps(record(parser.parse_args().mounted), allow_nan=False, indent=2))
