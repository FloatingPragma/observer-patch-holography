"""Check both source inversions, using integers for the rank decisions."""

from fractions import Fraction as F
import gzip
import json
from math import exp, factorial, log, sqrt
import numpy as np
from sympy import Matrix, Rational, eye

from . import (
    candidate,
    cosigners,
    face_trial,
    outside,
    residence,
    rim_field,
    rim_read,
    rim_report,
)

UNIT = 10**12
SCALE = 10**6


def system():
    """Unweighted integer Laplacian with one closing rate on each endpoint."""
    h, b = rim_field.system(1)
    g, c = h.astype(int), b.astype(int)
    assert np.array_equal(g, h) and np.array_equal(c, b)
    return g, c


def enclosure(shared):
    if shared:
        return UNIT
    # Terms through 7 and 8 bracket exp(-1/32).
    lo = sum(F(1, (-32) ** k * factorial(k)) for k in range(8))
    hi = lo + F(1, 32**8 * factorial(8))
    assert 19 * UNIT // 20 < int(UNIT * lo) == int(UNIT * hi)
    return int(UNIT * lo)


def certify(shared):
    """Rounded right inverse with a rigorous infinity norm residual below one."""
    h, b = system()
    adj = b.sum(axis=1)
    # Both transient solves have inverse row sums <=6, also after
    # deleting pairs containing the witness, by a positive supersolution.
    d = rim_field.distances()
    barrier = np.array([0, 20, 28, 33, 35, 36])[[d[i, j] for i, j in outside.PAIRS]]
    assert min(20 * (h @ barrier) - adj * barrier) >= 120
    z = enclosure(shared)
    op = (UNIT * h + (z - UNIT) * np.diag(adj)).astype(object)
    q, silent, ids = residence.response(1.0 if shared else exp(-1 / 32))
    keep = [k for k, e in enumerate(outside.PAIRS) if residence.HOME not in e]

    def check(y, indices):
        nums = np.rint(y * UNIT).astype(np.int64).astype(object)
        assert np.min(nums) >= 0 and np.max(nums) <= UNIT
        delta = (op @ nums - UNIT * z * b.astype(object))[indices]
        assert np.max(abs(delta)) <= 12 * UNIT
        return nums[ids]

    a = check(q, list(range(190)))
    assert not silent[[i for i in range(190) if i not in keep]].any()
    v = check(silent, keep)
    # Each solve has residual at most 15/UNIT, including rounding z.
    # The two joint blocks have entrywise errors at most 180/UNIT.
    joint = np.column_stack((a - v, v))
    pinv = np.linalg.pinv(np.asarray(joint, dtype=float) / UNIT)
    witness = np.rint(pinv * SCALE).astype(np.int64).astype(object)
    miss = joint @ witness - UNIT * SCALE * np.eye(30, dtype=object)
    bound = max(abs(miss).sum(axis=1)) + 180 * abs(witness).sum()
    assert 100 * bound < UNIT * SCALE
    return F(int(bound), UNIT * SCALE)


def edge_bound():
    """Sharp inverse norm for the full edge labels by rational elimination."""
    h, b = system()
    ids = np.flatnonzero(b.sum(axis=1)).tolist()
    rest = np.flatnonzero(~b.any(axis=1)).tolist()
    d = Matrix(h[np.ix_(rest, rest)])
    cross = Matrix(-h[np.ix_(ids, rest)])
    first = d.inv(method="DM") * cross.T
    assert d * first == cross.T
    s = 4 * eye(30) - cross * first
    assert s == s.T
    gap = Rational(3822, 1039) * eye(30) - s
    assert gap * Matrix(cosigners.certificate()) == Matrix.zeros(30, 5)
    # Symmetric elimination preserves the sign of the quadratic form.
    for _ in range(25):
        i = next(k for k in range(gap.rows) if gap[k, k] > 0)
        gap.row_swap(i, 0)
        gap.col_swap(i, 0)
        gap = gap[1:, 1:] - gap[1:, 0] * gap[0, 1:] / gap[0, 0]
    assert gap == Matrix.zeros(5)
    return s


def recover(s):
    """Estimate using only the closing edges. Use the preparation for scoring."""
    panels, _ = rim_report.unpack(gzip.decompress(rim_report.PAGES.read_bytes()))
    senders = iter(json.loads(cosigners.SENDERS.read_bytes()))
    edges = outside.links()
    batches = {}
    for k in rim_read.OUTER:
        for (law, arm, _), (name, _, receiver, _) in zip(
            face_trial.designs(k), panels[k]["records"], strict=True
        ):
            assert law == name
            edge = tuple(sorted((receiver, next(senders))))
            batches.setdefault((name, arm), []).append(edges.index(edge))
    assert not list(senders) and len(batches) == 4
    classes = ("caps", "ring", "spokes")
    masks = np.array(
        [[float(face_trial.group(e) == c) for e in edges] for c in classes]
    )
    out = {}
    for (name, arm), labels in batches.items():
        n = len(labels)
        assert n == 1536
        z = 1 if name == candidate.NAME else exp(-1 / 32)
        inverse = np.eye(30) + np.asarray(s, dtype=float) / (2 * z)
        estimate = inverse @ (np.bincount(labels, minlength=30) / n)
        # Compare with the known mixture only after estimating all thirty weights.
        a = face_trial.schedule(name)[0]
        weights = np.array([a, 1 - a, 0] if arm == "belts" else [0, 0, 1])
        target = weights @ masks / 10
        out[name + "/" + arm] = dict(
            estimate=(masks @ estimate).tolist(),
            target=weights.tolist(),
            radius=(
                np.ptp(masks @ inverse, axis=1) * sqrt(log(2 * 12 / 0.025) / (2 * n))
            ).tolist(),
            error=float(np.linalg.norm(estimate - target)),
            bound=(1 + 2 / z) * (sqrt(29 / 30) + sqrt(log(4 / 0.025))) / sqrt(n),
        )
    return out


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    print(json.dumps(recover(edge_bound()), indent=2))
    print("Maximum Schur eigenvalue 3822/1039")
    for shared in (False, True):
        print("Shared", shared, "right inverse residual bound", float(certify(shared)))
