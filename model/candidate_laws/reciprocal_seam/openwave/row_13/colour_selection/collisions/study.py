"""Can two disjoint contact reports witness the colour signal on fresh trials?"""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import argparse
import json

import numpy as np

from .. import study as base
from ..references import study as ref

HERE = Path(__file__).resolve().parent
C = ref.COLS
PAIRS = list(combinations(range(3), 2))


def operators(pairs=PAIRS):
    """Integer matrices for three times each collision count in Z, X, XZ, XZ²."""
    # Use cyclic missing-colour orientations. The readout uses a common conjugate
    # colour chart on the three odd outputs, which may reorder the chirps.
    out = np.zeros((4, 27, 27, 2), np.int64)
    for i, j in pairs:
        keep = 3 - i - j
        same = C[:, i] == C[:, j]
        out[0, :, :, 0] += 3 * np.diag(same.astype(int))
        total = (C[:, i] + C[:, j]) % 3
        square = C[:, i] ** 2 + C[:, j] ** 2
        live = (total[:, None] == total) & (C[:, None, keep] == C[:, keep])
        for k in range(3):
            out[k + 1] += (
                ref.OMEGA[(k * (square[:, None] - square)) % 3] * live[:, :, None]
            )
    assert not out.sum(0)[:, :, 1].any()
    eye = np.eye(27, dtype=int)
    swaps = sum(
        eye.reshape(3, 3, 3, 27).swapaxes(i, j).reshape(27, 27) for i, j in pairs
    )
    assert np.array_equal(out.sum(0)[:, :, 0], 3 * (len(pairs) * eye + swaps))
    return out


def spectral(count):
    """Three times the two-setting operator is integral and symmetric."""
    eye = np.eye(27, dtype=np.int64)
    assert np.array_equal(count, count.T)
    # Distinct roots 0, 1, 2, 4, 3 ± sqrt(3) before the scale factor.
    p = (count - 3 * eye) @ (count - 6 * eye) @ (count - 12 * eye)
    p = p @ ((count - 9 * eye) @ (count - 9 * eye) - 27 * eye)
    d = ref.target()
    assert not (p @ count).any()
    assert np.array_equal(p, -1944 * np.outer(d, d))
    # Trace moments with conjugate irrational roots at equal multiplicity.
    from math import comb

    mult = [1, 8, 12, 4, 1, 1]
    v = eye
    for k in range(6):
        irr = 2 * sum(
            comb(k, j) * 9 ** (k - j) * 27 ** (j // 2) for j in range(0, k + 1, 2)
        )
        assert (
            int(np.trace(v))
            == sum(m * b**k for m, b in zip(mult[:4], (0, 3, 6, 12), strict=True)) + irr
        )
        v = v @ count
    return dict(zip(["0", "1", "2", "4", "3-sqrt3", "3+sqrt3"], mult, strict=True))


def weights(op, v):
    x, y = v[:, :, 0], v[:, :, 1]
    a, b = op[:, :, 0], op[:, :, 1]
    # Twice the real part using integral Eisenstein coordinates.
    u = x @ a.T - y @ b.T
    w = x @ b.T + y @ (a - b).T
    return ((2 * x - y) * u + (2 * y - x) * w).sum(axis=1)


def census(ops):
    # ref.outcomes uses sorted pair order. Switch to cyclic order before
    # applying the conjugate colour chart, including non-permutation words.
    signs = np.prod(np.where(C == 1, -1, 1), axis=1)
    target = ref.target()
    hits = Counter()
    aliases = Counter()
    all_weights = Counter()
    for pairs in ref.PAIRS:
        v = ref.outcomes(pairs)
        n = ref.norm(v).sum(1)
        inner = ref.norm(np.einsum("j,ijk->ik", target, v))
        exact = (inner == 6 * n) & (n > 0)
        same = (
            (ref.norm(v[:, target == 0]).sum(1) == 0)
            & (n > 0)
            & (np.ptp(ref.norm(v[:, target != 0]), axis=1) == 0)
        )
        v = v * signs[None, :, None]
        w = np.stack([weights(o, v) for o in ops], axis=1)
        assert (w >= 0).all() and np.array_equal(
            (w[:, :2].sum(1) == 0) & (n > 0), exact
        )
        assert (w[:, :2].sum(1) >= 6 * n - inner).all() and (
            w.sum(1) >= 3 * (6 * n - inner)
        ).all()
        for i in np.flatnonzero(n):
            key = tuple(
                str(F(int(cost), int(6 * n[i]))) for cost in (sum(w[i, :2]), sum(w[i]))
            )
            hits[key] += 1
            all_weights[key] += int(n[i])
            if same[i] and not exact[i]:
                aliases[key] += 1
    assert sum(hits.values()) == 8964 and sum(aliases.values()) == 192
    assert sum(all_weights.values()) == 15 * 729 * 8
    return [
        {
            "two": k[0],
            "four": k[1],
            "labels": hits[k],
            "aliases": aliases[k],
            "weight": all_weights[k],
        }
        for k in sorted(hits)
    ]


def minimal():
    """Exact nullities over Q(omega) using the doubled rational representation."""
    from sympy.polys.matrices import DomainMatrix

    questions = np.concatenate([operators([pair]) for pair in PAIRS])

    def nullity(ids):
        m = questions[list(ids)].sum(0)
        a, b = m[:, :, 0], m[:, :, 1]
        rank = DomainMatrix.from_list_sympy(
            54, 54, np.block([[a, -b], [b, a - b]]).tolist()
        ).rank()
        assert rank % 2 == 0
        return 27 - rank // 2

    sizes = Counter(nullity(ids) for ids in combinations(range(12), 3))
    assert min(sizes) > 1 and nullity([0, 1, 4, 5]) == 1
    return {str(k): sizes[k] for k in sorted(sizes)}


def run():
    from . import native, calibration

    src = (base.HERE / "result.json").read_bytes()
    z = json.loads(src)
    ops = operators()
    return {
        **{k: z[k] for k in ("release", "manifest_sha256", "archive_sha256")},
        "source_sha256": sha256(src).hexdigest(),
        "contacts": z["selection"]["contacts"],
        "native": native.run(),
        "calibration": calibration.run(),
        "two": spectral(ops[:2].sum(0)[:, :, 0]),
        "four": {"0": 1, "3": 16, "6": 10},
        "three_questions": minimal(),
        "labels": census(ops),
        "settings": [
            {
                "count": b,
                "separable": str(b - 1),
                "biseparable": str(F(2 * (b - 1), 3)),
                "zero_trials": next(
                    k
                    for k in range(1, 100)
                    if (1 - F(2 * (b - 1), 9 * b)) ** k < F(1, 100)
                ),
            }
            for b in (2, 4)
        ],
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    p = HERE / "result.json"
    text = json.dumps(run(), indent=2, ensure_ascii=False) + "\n"
    if ap.parse_args().write:
        p.write_text(text)
    assert p.read_text() == text
    print("Pair counts, native inputs, calibration and reference outcomes agree.")
