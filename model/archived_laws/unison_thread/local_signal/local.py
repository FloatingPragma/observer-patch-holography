"""Local charge, a rank test and a calibration test with noisy loop instruments."""

import json
import numpy as np
from scipy.linalg import solveh_banded, orth
from . import packet, one_home as source, settle as s


def lag(v):
    """Only reports strictly before each opening."""
    out = np.zeros_like(v, dtype=float)
    out[1:] = v[:-1].cumsum(axis=0)
    return out


def weight(y, variance):
    """Inverse of 3 I + variance times the cumulative noise covariance."""
    bands = np.zeros((2, len(y)))
    bands[0, 0] = 3
    bands[0, 1:] = 6 + variance
    bands[1, :-1] = -3
    z = solveh_banded(bands, np.diff(y, prepend=0.0), lower=True)
    return z - np.r_[z[1:], 0.0]


def slope(y, x, variance, beta):
    r = y - beta * x

    def inv(v):
        return weight(v, variance * beta**2)

    z = inv(r)
    # Remove the part of the loop error correlated with the residual.
    w = x + beta * variance * np.r_[0.0, np.cumsum(np.cumsum(z[::-1])[::-1][1:])]
    scale = np.sqrt(w @ inv(w))
    return dict(z=float(w @ z / scale), chi2=float(r @ z), n=len(z))


def plane(o, curr, predictors):
    basis = orth(np.column_stack([np.ones(len(o)), curr]))
    span = orth(predictors - basis @ (basis.T @ predictors))
    if span.shape[1] != 2:
        raise ValueError("insufficient time variation")
    small = np.linalg.svd(span.T @ o / np.sqrt(3), compute_uv=False)
    return dict(
        removed=basis.shape[1],
        singular=small.tolist(),
        log_p_bound=float(-(small[-1] ** 2) / 2),
    )


def collect(word, lab, rate, lo, hi, home=0):
    _, _, partners, m = source.chart(home)
    n = len(word)
    if (
        word.shape != (n, 3)
        or lab.shape != word.shape
        or lo.shape != word.shape
        or hi.shape != word.shape
        or rate.shape != (n, 3, 4)
    ):
        raise ValueError("wrong local packet")
    if not all(np.isfinite(a).all() for a in [lo, hi, rate]):
        raise ValueError("meter")
    raw = np.column_stack([packet.contact(lab, word, j)[1] for j in partners]).astype(
        int
    )
    old, peer, new, other = [raw // k % 3 for k in (27, 9, 3, 1)]
    np.testing.assert_array_equal(old + peer, new + other)
    np.testing.assert_array_equal(new, (old + peer + (lo > hi)) // 2)
    g = lag(new - old)
    np.testing.assert_array_equal(
        g.sum(1), word[:, 0].astype(int) // 27 - int(word[0, 0]) // 27
    )
    x = ((2 * rate[:, :, 1] - 3 * rate[:, :, 3]) / 5) @ m.T
    return (lo + hi) / 2, g, x


def axes(home):
    _, _, _, m = source.chart(home)
    eig, basis = np.linalg.eigh(39 / 25 * (m @ m.T))
    if eig[1] <= 0 or abs(eig[0]) > 1e-14:
        raise ValueError("loop covariance")
    if abs(eig[1] - eig[2]) < 1e-12:
        basis[:, 1] = np.array([1.0, -1.0, 0.0]) / np.sqrt(2.0)
        basis[:, 2] = np.array([1.0, 1.0, -2.0]) / np.sqrt(6.0)
    return eig, basis


def test_history(home=0, **data):
    opening, current, loop = collect(home=home, **data)
    eig, basis = axes(home)
    y = opening.sum(1)
    charge = current.sum(1)
    norm = np.linalg.norm(charge)
    q = dict(active=int(np.count_nonzero(charge)))
    if norm:
        est = float(charge @ y / norm**2)
        se = 3 / norm
        q.update(gain=est, se=se, z0=est / se, z1=(est - 1) / se)
    o = opening @ basis[:, 1:]
    g = current @ basis[:, 1:]
    f = loop @ basis[:, 1:]

    def instruments(kick):
        return np.column_stack(
            [weight(x, v) for x, v in zip(kick.T, eig[1:], strict=True)]
        )

    tests = [
        dict(
            variance=float(v), **{str(b): slope(obs, signal, v, b) for b in (0, 1, -1)}
        )
        for obs, signal, v in zip((o - g).T, lag(f).T, eig[1:], strict=True)
    ]
    # Delay the unintegrated control by one write as well.
    raw = f.copy()
    raw[1:] = f[:-1]
    raw[0] = 0
    return dict(
        n=len(y),
        charge=q,
        plane=plane(o, current, instruments(lag(f))),
        raw=plane(o, current, instruments(raw)),
        axes=tests,
    )


def audit(view=source.ROOT):
    meta = json.loads((view / "manifest.json").read_bytes())
    if list(meta["cases"]) != list(source.PINS) or meta["plan"] != s.digest(
        s.HERE / "LOCAL_PLAN.md"
    ):
        raise ValueError("different request")
    report = {}
    for key, folder in source.PINS.items():
        file = view / (key + ".npz")
        info = meta["cases"][key]
        pin = folder / "manifest.json"
        if s.digest(pin) != info["source"] or s.digest(file) != info["file"]:
            raise ValueError("different delivery")
        with np.load(file) as p:
            report[key] = test_history(**p)
        if report[key]["n"] != json.loads(pin.read_bytes())["cases"][key]["writes"]:
            raise ValueError("missing writes")
    return report


if __name__ == "__main__":
    print(json.dumps(audit(), indent=1, allow_nan=False))
