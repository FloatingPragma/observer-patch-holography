"""What the second signer of a reunion reveals about the source."""

import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import gzip
from hashlib import sha256
import json
from math import exp, lcm, log, sqrt
from pathlib import Path

import numpy as np
from sympy import Matrix

from . import candidate, echo, flight, outside, rim_read, rim_report

SIDES = ((0, 1), (0, 6), (1, 2), (2, 3), (6, 15))
RING = frozenset(range(5, 10)) | frozenset(range(15, 20))
SENDERS = Path(__file__).with_name("cosigners.json")


def sign(pair):
    i, j = sorted(pair)
    if {i, j} <= RING:
        return 1 if j - i == 10 else -1
    return 0


def certificate():
    """An integer recurrence for every invisible change of launch weights."""
    edges = outside.links()
    pairs = outside.PAIRS
    address = {p: k for k, p in enumerate(pairs)}
    sites = outside.contacts()
    ids = [address[e] for e in edges]
    incidence = np.array([[int(h in e) for h in range(20)] for e in edges])
    step = np.zeros((190, 190), dtype=np.int64)
    for k, (i, j) in enumerate(pairs):
        for a, b in ((i, j), (j, i)):
            for h in sites[a]:
                if h != b:
                    step[k, address[tuple(sorted((b, h)))]] += 1
    assert np.array_equal(step, step.T)
    assert np.array_equal(step.sum(axis=1), [4 if e in edges else 6 for e in pairs])

    def lift(x):
        y = np.zeros((190, x.shape[1]), dtype=np.int64)
        y[ids] = x
        return y

    first = lift(incidence)
    block = [incidence]
    for _ in range(3):
        first = step @ first
        block.append(first[ids])
    assert not block[1].any()
    assert np.array_equal(
        block[2], 2 * incidence + incidence @ (incidence.T @ incidence)
    )
    # Exact rational rank. Clear denominators before passing back to integers.
    matrix = Matrix(np.column_stack(block))
    basis = matrix.T.nullspace()
    assert len(basis) == 5
    vectors = Matrix.hstack(*(v * lcm(*(int(t.q) for t in v)) for v in basis))
    w = np.array(vectors.tolist(), dtype=np.int64)
    assert np.max(abs(w)) <= 100
    assert np.array_equal(w.T @ np.column_stack(block), np.zeros((5, 80), dtype=int))
    assert vectors[[edges.index(e) for e in SIDES], :].rank() == 5
    tag = Matrix([sign(e) for e in edges])
    assert list(tag).count(1) == list(tag).count(-1) == 5
    assert (matrix.T * tag).is_zero_matrix

    powers = []
    x = lift(w)
    values = (1, 0, 2, -2, 14, -30)
    for c in values:
        assert np.array_equal(x[ids], c * w)
        powers.append(x)
        x = step @ x
    coeff = (8, -32, -16, 31, 13, -3)
    assert np.array_equal(x, sum(a * b for a, b in zip(coeff, powers, strict=True)))
    # Scalar Green function at six, calculated in the recurrence basis.
    companion = Matrix.zeros(6)
    for k in range(5):
        companion[k + 1, k] = 1
    companion[:, -1] = Matrix(coeff)
    ratio = (Matrix([values]) * (6 * Matrix.eye(6) - companion).inv())[0, 0]
    assert ratio == Fraction(1039, 5900)
    return w


def cosigner(job):
    """Use only the two reports of the closing payment, without ordering receipts."""
    folder, record, row = job
    assert record["law"] == row[0] and list(rim_read.launch(record)) == row[1]
    packet = echo.packet(folder, record)
    (end,) = [r for r in packet if r[0] == "reserve" and 8 in r[7]]
    assert end[6] == [7, 7] and sorted(end[7]) == [6, 8]
    assert row[2] == end[3][end[7].index(8)]
    return end[3][end[7].index(6)]


def jobs(base, panels):
    for k, digest in rim_read.OUTER.items():
        folder = base / k
        assert sha256((folder / "manifest.json").read_bytes()).hexdigest() == digest
        for record, row in zip(
            rim_read.cases(folder), panels[k]["records"], strict=True
        ):
            yield folder, record, row


def score(panels, senders):
    rows = (r for k in rim_read.OUTER for r in panels[k]["records"])
    products = {name: [] for name in flight.LAWS}
    for (name, pair, receiver, _), sender in zip(rows, senders, strict=True):
        assert type(sender) is int
        edge = tuple(sorted((receiver, sender)))
        assert edge in outside.links()
        if sign(pair):
            products[name].append(sign(pair) * sign(edge))
    out = {}
    for name, terms in products.items():
        z = 1 if name == candidate.NAME else exp(-1 / 32)
        n = len(terms)
        out[name] = dict(
            n=n,
            counts=[terms.count(k) for k in (-1, 0, 1)],
            mean=sum(terms) / n,
            se=float(np.std(terms, ddof=1) / sqrt(n)),
            radius=sqrt(2 * log(2 * 4 / 0.05) / n),
            prediction=1039 * z / (1911 + 1039 * z),
        )
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--adjacent", type=Path)
    p.add_argument("--save", type=Path)
    args = p.parse_args()
    if args.save and not args.adjacent:
        p.error("--save needs the original adjacent panels")
    panels, _ = rim_report.unpack(gzip.decompress(rim_report.PAGES.read_bytes()))
    if args.adjacent:
        with ProcessPoolExecutor(max_workers=5) as pool:
            labels = (
                flight.encode(
                    list(pool.map(cosigner, jobs(args.adjacent, panels), chunksize=12))
                )
                + b"\n"
            )
        if args.save:
            with args.save.open("xb") as f:
                f.write(labels)
        else:
            assert labels == SENDERS.read_bytes()
    else:
        labels = SENDERS.read_bytes()
    print(sha256(labels).hexdigest())
    print(json.dumps(score(panels, json.loads(labels)), indent=2))
    print("Invisible directions", certificate().shape[1])
