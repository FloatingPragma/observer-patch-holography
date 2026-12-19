"""Independent 79 delivery and block covariance factorization on the 16 fresh starts."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import null_space
from scipy.stats import chi2, ncx2, norm

from .. import records
from .test_growth import oriented, transfers
from .test_volume import chords
from ..rest.test_rest import PIN as REST_PIN
from .replay import MANIFEST as QUIET_PIN

HERE = Path(__file__).parent
ROOT = HERE / "fresh"
PIN = "47a9af712d0b2a00d013a0a4df1891bbb4971887fdf8b1021b52b722f122e4fe"
ALPHA = 0.01 / (16 * 11)
TYPES = ("plus", "minus", "loss")


def origins():
    out = {}
    seed = 990000
    while len(out) < 16:
        seed += 1
        raw = np.random.default_rng(seed).integers(7, size=80)
        if 0 < (raw == 6).sum() == (raw == 0).sum():
            out[f"shuttle/L1-{seed}/quiet"] = np.select([raw == 0, raw == 6], [0, 2], 1)
    return out


def delivered(key, pin, root=ROOT):
    folder = root / key
    for name, digest in pin["files"].items():
        assert sha256((folder / name).read_bytes()).hexdigest() == digest
    log = json.loads((folder / "home.json").read_bytes())
    with np.load(folder / "pass.npz") as t, np.load(folder / "versions.npz") as b:
        info, tape, _, receipt = records.deliver(log, dict(t), dict(b), 79)
    assert receipt == json.loads((root / "receipts.json").read_bytes())[key][1]
    assert receipt["receiver"] == 79 and "seed" not in info
    assert info["passes"] == pin["writes"] and set(info["final_loads"]) == {1}
    return info, tape


def whiten(series, Q, B):
    """Each label uses two measured Y's. Work directly in the incidence kernel."""
    # Series has shape (time, edge, quantity). The off-diagonal block
    # is -3I. Consecutive differences share the intermediate opening.
    projected = Q.T @ series
    identity = np.eye(Q.shape[1])
    block = Q.T @ B
    diagonal = 6 * identity + (39 / 25) * (block @ block.T)
    result = []
    inverse = None
    for row in projected:
        if inverse is not None:
            off = -3 * inverse.T
            lower = np.linalg.cholesky(diagonal - off @ off.T)
            row = row - off @ result[-1]
        else:
            lower = np.linalg.cholesky(diagonal)
        inverse = np.linalg.inv(lower)
        result.append(inverse @ row)
    return np.vstack(result)


def regression(X, y):
    # A thin QR factorization gives the coefficient covariance without
    # squaring the design's condition number.
    keep = np.flatnonzero(np.linalg.norm(X, axis=0) > 1.0e-10)
    if len(keep) < X.shape[1]:
        estimates = [None] * X.shape[1]
        if len(keep):
            for j, fitted in zip(keep, regression(X[:, keep], y), strict=True):
                estimates[j] = fitted
        return estimates
    if np.linalg.matrix_rank(X) != X.shape[1]:
        return [None] * X.shape[1]
    basis, R = np.linalg.qr(X, mode="reduced")
    value = np.linalg.solve(R, basis.T @ y)
    se = np.linalg.norm(np.linalg.inv(R), axis=1)
    return list(zip(value, se, strict=True))


def solve(info, tape, start=1, end=None):
    _, degree, C, reversal, D, low, high = oriented(info)
    B = C * (2 * reversal / degree)
    Q = null_space(D)
    assert Q.shape == (120, 41)
    np.testing.assert_allclose(Q @ Q.T @ B, B, atol=1.0e-12)
    f, old, other, _ = transfers(info, tape, low, high)
    total = old + other
    pieces = [f * (total == s) for s in (3, 1, 2)]
    np.testing.assert_array_equal(sum(pieces), f)
    assert np.count_nonzero(pieces[2]) == info["strict_repairs"]
    y = np.vstack([(tape["lo"][1:] + tape["hi"][1:]) / 2, tape["close"][-1]])
    z = (2 * tape["rate"][:, :, 1] - 3 * tape["rate"][:, :, 3]) / 5
    force = z @ B.T
    # Retain one preceding source for the lag, including in the
    # selected window. Centered cumulations discard any earlier offset.
    labels = slice(start - 1, end)
    y, f, force = y[labels], f[labels], force[labels]
    pieces = [piece[labels] for piece in pieces]
    changes = np.diff(y, axis=0)
    data = np.stack(
        [changes + force[1:], f[1:], f[:-1] - f[1:], *(x[1:] for x in pieces)], axis=-1
    )
    w = whiten(data, Q, B)
    obs, current = w[:, 0], w[:, 1]
    scores = dict(
        total=regression(w[:, 1:2], obs)[0], lag=regression(w[:, 2:3], obs - current)[0]
    )
    scores.update(dict(zip(TYPES, regression(w[:, 3:], obs), strict=True)))
    residuals = dict(
        balance=obs - current,
        omit_transfers=obs,
        omit_loops=whiten((changes - f[1:])[:, :, None], Q, 0 * B).ravel(),
    )
    lengths = chords(tuple(map(tuple, info["faces"])))[low, high] / 32
    speed = (abs(f) * lengths).max(axis=1)
    speed[np.any(pieces[2] != 0, axis=1)] = 0
    counts = [np.count_nonzero(piece[1:]) for piece in pieces]
    return scores, counts, residuals, (speed, y, f, force, Q)


def field_test(row, residuals, speed, y, f, force, Q, alpha=ALPHA, start=1):
    np.testing.assert_array_equal(row["window"], [start, start + len(y) - 1])
    for name, r in residuals.items():
        stat = r @ r
        assert row[name]["df"] == len(r) == 41 * (len(y) - 1)
        np.testing.assert_allclose(row[name]["chi2"], stat, rtol=1.0e-10)
        p = 2 * min(chi2.cdf(stat, len(r)), chi2.sf(stat, len(r)))
        np.testing.assert_allclose(
            row[name]["two_sided"], p, rtol=1.0e-8, atol=1.0e-250
        )

    # A cut is admissible only if the following comparison write has
    # a moving discrepancy and loses no pair anywhere in that write.
    cuts = np.flatnonzero(speed[1:]) + 1
    np.testing.assert_array_equal(cuts + start - 1, row["cuts"])
    if len(cuts) < 2:
        assert "norm" not in row
        return
    p = speed[cuts]

    def select(table):
        v = table[cuts - 1]
        return v - v.mean(0)

    obs = select(y)
    transverse = (select(np.cumsum(f - force, axis=0)) @ Q) @ Q.T
    cumulative = select(np.cumsum(f, axis=0))
    gradient = cumulative - (cumulative @ Q) @ Q.T
    np.testing.assert_allclose((transverse * gradient).sum(), 0, atol=1.0e-9)
    for name, w in (("transverse", transverse), ("gradient", gradient)):
        score = (obs * w).sum()
        scale = np.sqrt(3) * np.linalg.norm(w)
        if scale < 1.0e-10:
            assert row[name] is None
            continue
        lower = max(0.0, score - norm.isf(alpha) * scale)
        data = row[name]
        np.testing.assert_allclose(
            [score, scale, score / scale, lower],
            [data[k] for k in ("reading", "error", "z", "lower")],
            rtol=1.0e-9,
            atol=1.0e-10,
        )
        for key, price in (("energy", p / 12), ("curvature", p**4 / 18)):
            denominator = ((w**2) / price[:, None]).sum()
            np.testing.assert_allclose(
                data[key], lower**2 / (len(p) * denominator), rtol=1.0e-8
            )

    energy = row["norm"]
    stat = np.sum((obs @ Q) ** 2)
    df = 41 * (len(p) - 1)
    assert energy["df"] == df
    np.testing.assert_allclose(energy["norm2"], stat, rtol=1.0e-10)
    np.testing.assert_allclose(
        energy["upper"], chi2.sf(stat / 3, df), rtol=1.0e-8, atol=1.0e-250
    )
    K = energy["K"]
    if K > 0:
        np.testing.assert_allclose(ncx2.sf(stat / 3, df, 4 * K), alpha, rtol=1.0e-7)
    else:
        assert energy["upper"] >= alpha
    np.testing.assert_allclose(
        [energy["energy"], energy["curvature"]],
        [K * min(p) / len(p), 2 * K * min(p) ** 4 / (3 * len(p))],
        rtol=1.0e-10,
    )


def test_all_fresh():
    data = json.loads((HERE / "sources.json").read_bytes())
    payload = (ROOT / "manifest.json").read_bytes()
    assert sha256(payload).hexdigest() == PIN
    meta = json.loads(payload)
    assert (
        meta["source_plan"]
        == sha256((HERE / "SOURCES_PLAN.md").read_bytes()).hexdigest()
    )
    assert data["fresh_alpha"] == ALPHA
    starts = origins()
    assert set(meta["cases"]) == set(starts) == set(data["fresh"])
    resolved = {k: set() for k in (*TYPES, "total", "lag")}
    for key, pin in meta["cases"].items():
        info, tape = delivered(key, pin)
        np.testing.assert_array_equal(info["initial_loads"], starts[key])
        row = data["fresh"][key]
        scores, counts, residuals, field = solve(info, tape)
        np.testing.assert_array_equal(counts, row["counts"])
        for name, estimate in scores.items():
            if estimate is None:
                assert row[name] is None
                continue
            value, se = estimate
            lo, hi = value + se * norm.isf(ALPHA / 2) * np.array([-1, 1])
            np.testing.assert_allclose(
                [value, se, lo, hi],
                [row[name]["value"], row[name]["se"], *row[name]["interval"]],
                rtol=1.0e-9,
                atol=1.0e-10,
            )
            # The lag predictor is a difference from the native prediction.
            passed = hi < 1 if name == "lag" else lo > 0
            if passed:
                resolved[name].add(key)
            assert lo < (0 if name == "lag" else 1) < hi
        field_test(row["field"], residuals, *field)
    assert {k: len(v) for k, v in resolved.items()} == dict(
        total=13, plus=6, minus=9, loss=0, lag=14
    )
    assert len(resolved["plus"] & resolved["minus"]) == 5


def test_previous_starts_and_absent_loss():
    data = json.loads((HERE / "sources.json").read_bytes())
    alpha = 0.01 / (11 * (1906 + 33))
    assert data["earlier_alpha"] == alpha
    checked = set()
    for root, digest in [
        (HERE / "sample", QUIET_PIN),
        (HERE.parent / "rest" / "sample", REST_PIN),
    ]:
        raw = (root / "manifest.json").read_bytes()
        assert sha256(raw).hexdigest() == digest
        for key, pin in json.loads(raw)["cases"].items():
            if not key.endswith("/quiet"):
                continue
            checked.add(key)
            info, tape = delivered(key, pin, root)
            targets = [(data["earlier"][key], 1, None)]
            if key == "shuttle/L1-910326/quiet":
                targets.append((data["selected"], 15, 127))
                assert data["selected"]["loss"] is None
            for row, start, end in targets:
                scores, counts, residuals, field = solve(info, tape, start, end)
                np.testing.assert_array_equal(counts, row["counts"])
                for name, estimate in scores.items():
                    if estimate is None:
                        assert row[name] is None
                        continue
                    value, se = estimate
                    lower, upper = row[name]["interval"]
                    np.testing.assert_allclose(
                        [row[name]["value"], row[name]["se"]],
                        [value, se],
                        atol=1.0e-9,
                        rtol=1.0e-9,
                    )
                    np.testing.assert_allclose(
                        norm.sf(np.array([value - lower, upper - value]) / se),
                        alpha / 2,
                        rtol=1.0e-8,
                    )
                field_test(row["field"], residuals, *field, alpha=alpha, start=start)
    assert set(data["earlier"]) == checked and len(checked) == 33
