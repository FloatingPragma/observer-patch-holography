"""Trace-free angular response in four quarters of two sealed Shuttle deliveries."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigh
from scipy.stats import chi2

from ..circulation import larger, neighbor, replicate, smooth

HERE = Path(__file__).parent
BANDS = (3, 8, 15)
CUTOFF = 0.05
VAR = 97 / 300
ALPHA = 0.01 / 18
PINS = {
    larger.KEY: "b537b7c7930e04c5d92b740ccbe51511eab2c59e12231c3d64ddc5dd0d1831d2",
    replicate.KEY: "d30b4c6d358bd87cd6df896b75ad78e8cae77994a677c033920d5d2284e808e5",
}


def directions(U, m):
    """Left singular vectors of the map from angular matrices to corner weights."""
    n, r = U.shape
    outer = U[:, :, None] * U[:, None, :]
    outer -= np.eye(r)[None] * ((U**2).sum(1) / r)[:, None, None]
    W, s, _ = np.linalg.svd(outer.reshape(n, r * r) / m[:, None], full_matrices=False)
    return W[:, s >= CUTOFF * s[0]]


def independent(U, m):
    """Equivalent eigenspace by pairwise products, with no explicit coefficient SVD."""
    proj = U @ U.T
    diag = np.diag(proj)
    gram = (proj**2 - np.outer(diag, diag) / U.shape[1]) / np.outer(m, m)
    s, W = eigh(gram)
    return W[:, s >= CUTOFF**2 * s[-1]]


def statistic(quarter, counts, W):
    """Quarter contains the mean real slope k at each corner, before dividing by m."""
    sizes = np.sqrt(np.asarray(counts, dtype=float))
    z = sizes[:, None] * (quarter @ W) / np.sqrt(VAR)
    base = sizes / np.linalg.norm(sizes)
    z -= np.outer(base, base @ z)
    dimension = W.shape[1]
    if len(counts) != 4 or min(counts) <= 0 or dimension < 3:
        raise ValueError("need four populated quarters and at least three components")
    power = np.linalg.svd(z, compute_uv=False)[:3] ** 2
    tests = []
    for j in range(3):
        value = float(power[j:].sum())
        df = int((3 - j) * dimension)
        p = float(chi2.sf(value, df))
        if p == 0.0:
            # Report a positive ceiling, also checked by an analytic chi-square tail bound.
            exponent = (df - value + df * np.log(value / df)) / 2
            if value <= df or exponent > np.log(1e-300):
                raise ArithmeticError("unverified tail underflow")
            p = 1e-300
        tests.append(dict(rank=j, residual=value, df=df, upper=p, rejected=p < ALPHA))
    return dict(dimension=dimension, power=power.tolist(), tests=tests)


def compare(info, tape, other=False):
    if "seed" in info or info["stop_flags"] != [3] * info["passes"] + [0]:
        raise ValueError("expected an unseeded delivered survey through consent")
    rate = tape["rate"]
    N = info["passes"]
    if rate.shape != (N, 642, 4):
        raise ValueError("wrong instrument shape")
    split = [j * N // 4 for j in range(5)]
    counts = np.diff(split).tolist()
    if other:
        # Home 1279 checks both topology and coefficients from its own survey.
        faces = np.asarray(info["faces"])
        inc = np.zeros((1280, 642))
        inc[np.arange(len(faces))[:, None], faces] = 1
        m = inc.sum(0)
        L = (3 * np.diag(m) - inc.T @ inc) / 2
        _, basis = eigh(L, subset_by_index=(1, 15))
        k = (4 * rate[:, :, 0] + 9 * rate[:, :, 2]) / 30
        weights = independent
    else:
        _, m, basis = smooth.basis(info)
        k = rate[:, :, 0] * (2 / 15) + rate[:, :, 2] * (3 / 10)
        weights = directions
    quarter = np.array([k[a:b].mean(0) for a, b in zip(split, split[1:])])
    return dict(
        counts=counts,
        bands=[
            dict(modes=r, **statistic(quarter, counts, weights(basis[:, :r], m)))
            for r in BANDS
        ],
    )


def read(root, key, home):
    if key == larger.KEY:
        if home == 0:
            data = neighbor.delivered(root)
        else:
            from ..circulation import audit_l3

            data = audit_l3.delivered(root)
    else:
        data = replicate.open_inbox(root, home)
    return compare(*data[:2], other=home == 1279)


def checked(root, key, stored):
    if sha256((root / "manifest.json").read_bytes()).hexdigest() != PINS[key]:
        raise ValueError("changed manifest")
    receipt = (root / "receipts.json").read_bytes()
    if receipt != (larger.HERE / stored / "receipts.json").read_bytes():
        raise ValueError("changed receipts")
    pair = json.loads(receipt)[key]
    if [x["receiver"] for x in pair] != [0, 1279] or pair[0]["active_sha256"] != pair[
        1
    ]["active_sha256"]:
        raise ValueError("different active surveys")
    first = read(root, key, 0)
    other = read(root, key, 1279)
    assert first["counts"] == other["counts"]
    for x, y in zip(first["bands"], other["bands"], strict=True):
        assert x["dimension"] == y["dimension"] and x["modes"] == y["modes"]
        np.testing.assert_allclose(x["power"], y["power"], rtol=1e-8, atol=1e-8)
        assert [r["rejected"] for r in x["tests"]] == [
            r["rejected"] for r in y["tests"]
        ]
    return dict(
        manifest=PINS[key],
        active=pair[0]["active_sha256"],
        seals={str(x["receiver"]): x["seal"] for x in pair},
        **first,
    )


def run(first, second):
    return dict(
        alpha=ALPHA,
        cutoff=CUTOFF,
        variance=VAR,
        histories={
            larger.KEY: checked(first, larger.KEY, "level3"),
            replicate.KEY: checked(second, replicate.KEY, "level3_repeat"),
        },
    )


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
