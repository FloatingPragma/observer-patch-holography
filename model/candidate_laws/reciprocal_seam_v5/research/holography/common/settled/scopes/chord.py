"""A two-signal angular ruler, independent of first arrivals and their calibration."""

import json
from fractions import Fraction
from math import ceil, exp, sqrt

import numpy as np

from ..skyboost import double, filters
from ..skysource import boosted

SEED = 202612171309
Q = 0.5
RADII = (47 / 64, 48 / 64, 49 / 64)
OVERLAP = (5 / 8, 3 / 4, 7 / 8)
POLES = np.repeat(np.eye(3), 2, axis=0) * np.tile([[1], [-1]], (3, 1))
XY = list(filters.survey(True))[7]
MU = boosted.reciprocal(XY)
N = ceil((1 << 34) * 2 / MU)
GAIN = N * float(MU) * Q
LOG = 30


def bounds():
    # Each odd event has probability <= 2 q mu on product preparations.
    # Four independent cells, signed average with coefficients of modulus 1/4.
    entry = sqrt(LOG / GAIN) + LOG / (6 * GAIN)
    raw = 2 * sqrt(LOG / GAIN) + 2 * LOG / (3 * GAIN)
    return {
        "odd_rate": raw,
        "coefficient": entry,
        "all_unit_tangents": 3 * entry,
        "family_failure": 2 * 2 * 36 * 2 * 3 * exp(-LOG),
    }


def recover(odd):
    """Recover from signed settings and counts only, with no target matrix input."""
    y = np.asarray(odd, float).reshape(3, 2, 3, 2) / GAIN
    both = np.ones(2) / 2
    signed = np.array([1, -1]) / 2

    def transform(x, z):
        return np.einsum("i,aibj,j->ab", x, y, z)

    constant = transform(both, both)
    left = transform(signed, both)
    right = transform(both, signed)
    h = -transform(signed, signed)
    gram = (h + h.T) / 2
    diag = np.diag(gram)
    return {
        "constant": float(constant.mean()),
        "largest_constant_error": float(np.max(abs(constant - 1))),
        "largest_single_term": float(max(np.max(abs(left)), np.max(abs(right)))),
        "largest_skew": float(np.max(abs(h - gram))),
        "gram": gram.tolist(),
        "scale": float(diag.mean()),
        "eigenvalues": np.linalg.eigvalsh(gram).tolist(),
    }


def project():
    gamma, *w = map(float, XY.normal)
    return np.eye(3) + np.outer(w, w) / (1 + gamma)


def draw(rng, r, transform):
    # Each pole in the control is prepared from its known projected signs.
    # Every launched mean lies in the demonstrated signed-pole octahedron.
    poles = r * POLES @ transform.T
    assert abs(poles).sum(axis=1).max() <= 1
    records = []
    for u in poles:
        for v in poles:
            failed, lines, _ = boosted.observe(XY, Q, u, v)
            weights = np.r_[failed, lines]
            boosted.close(weights.sum(), 1)
            records.append(rng.multinomial(N, weights / weights.sum()).tolist())

    # Ready copies only enter the trials above. Count all pre-guard stock failures.
    spare = double.spare()
    misses = np.array(spare["misses"])
    failures = rng.negative_binomial(36 * N, spare["ready"])
    lost = rng.multinomial(failures, misses / misses.sum())
    odd = np.array(records, dtype=np.int64)[:, -3:-1].sum(axis=1)
    reconstructed = recover(odd)
    return {
        "setup_misses": lost.tolist(),
        "offered_including_setup": int(36 * N + sum(lost)),
        "records": records,
        "estimate": reconstructed,
    }


def overlap(r, plain, projected):
    """Test a transverse and a meridional unit tangent on the shared radii."""
    w = np.array(list(map(float, XY.normal[1:])))
    e = w / np.linalg.norm(w)
    z = np.array([0.0, 0.0, 1.0])
    side = np.cross(e, z)
    reports = []
    for y in OVERLAP:
        c = sqrt((y - r * r) / (r * r * (w @ w)))
        assert 0 < c < 1
        s = sqrt(1 - c * c)
        n = c * e + s * z
        boosted.close(np.linalg.norm(r * project() @ n) ** 2, y)
        t = np.stack([s * e - c * z, side])
        boosted.close(t @ n, 0)
        reports.append(
            {
                "y": y,
                "unprojected": (t @ plain @ t.T).tolist(),
                "projected": (t @ projected @ t.T).tolist(),
                "meridian_excess": float(t[0] @ (projected - plain) @ t[0]),
            }
        )
    return reports


def run():
    source = boosted.paired.entrance()
    preparation = boosted.preparation()
    rng = np.random.default_rng(SEED)
    rows = []
    for r in RADII:
        plain = draw(rng, r, np.eye(3))
        projected = draw(rng, r, project())
        g, h = [np.array(z["estimate"]["gram"]) for z in (plain, projected)]
        rows.append(
            {
                "R": str(Fraction(r)),
                "plain": plain,
                "projected": projected,
                "overlap": overlap(r, g, h),
            }
        )
    return {
        "source": source,
        "preparation": preparation,
        "seed": SEED,
        "q": Q,
        "mu": str(MU),
        "ready_per_pair": N,
        "normal": [str(x) for x in XY.normal],
        "word": XY.code,
        "axis_order": ["X+", "X-", "Y+", "Y-", "Z+", "Z-"],
        "bounds": bounds(),
        "surveys": rows,
    }


if __name__ == "__main__":
    print(json.dumps(run(), separators=(",", ":")))
