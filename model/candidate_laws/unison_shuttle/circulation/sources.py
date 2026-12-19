"""A directional test of particle currents from independent loop and electric readings."""

import json

import numpy as np
from scipy.fft import dst
from scipy.stats import norm

from .. import records
from ..cycles import paths, prices
from ..rest import one
from . import volume

HERE = volume.HERE
FRESH = "47a9af712d0b2a00d013a0a4df1891bbb4971887fdf8b1021b52b722f122e4fe"
CONFIRM = 0.01 / (11 * 16)
EXPLORE = 0.01 / (11 * (33 + 1906))


def fit(X, y, alpha):
    """Whitened linear model with known noise. Drop only identically absent columns."""
    active = np.flatnonzero(np.linalg.norm(X, axis=0) > 1.0e-10)
    out = [None] * X.shape[1]
    design = X[:, active]
    if not len(active) or np.linalg.matrix_rank(design) != len(active):
        return out
    cov = np.linalg.inv(design.T @ design)
    estimate = cov @ (design.T @ y)
    for k, value, se in zip(active, estimate, np.sqrt(np.diag(cov)), strict=True):
        width = norm.isf(alpha / 2) * se
        out[k] = dict(value=value, se=se, interval=[value - width, value + width])
    return out


def decode(info, tape, alpha, i=1, j=None):
    field = volume.ordinary(info, tape, i, j, alpha)
    values = gains(info, tape, alpha, *field["window"])
    return dict(**values, field=field)


def gains(info, tape, alpha, i, j):
    mesh, _, _, old, peer, new = paths.arrangements(info, tape["lab"])
    f = new - old
    B = prices.kick_matrix(mesh)
    eig, U = prices.basis(B.shape, tuple(B.indices), tuple(B.indptr), tuple(B.data))
    n = j - i
    modes = 2 - 2 * np.cos(np.pi * np.arange(1, n + 1) / (n + 1))
    sigma = np.sqrt(3 * modes[:, None] + prices.LOOP_VAR * eig)

    def whiten(a):
        return (dst(a @ U, type=1, axis=0, norm="ortho") / sigma).ravel()

    y, z = prices.instruments(tape)
    readout = whiten(np.diff(y[i - 1 : j], axis=0) + (B @ z[i:j].T).T)
    transfers = f[i:j]
    total = whiten(transfers)
    delayed = whiten(f[i - 1 : j - 1])
    contrast = delayed - total
    parts = [transfers * ((old + peer)[i:j] == a) for a in (3, 1, 2)]
    np.testing.assert_array_equal(sum(parts), transfers)
    X = np.column_stack([whiten(part) for part in parts])
    plus, minus, loss = fit(X, readout, alpha)
    return dict(
        total=fit(total[:, None], readout, alpha)[0],
        plus=plus,
        minus=minus,
        loss=loss,
        lag=fit(contrast[:, None], readout - total, alpha)[0],
        counts=[int(np.count_nonzero(part)) for part in parts],
    )


def run():
    result = dict(fresh_alpha=CONFIRM, earlier_alpha=EXPLORE, fresh={}, earlier={})
    for name, sub, pin, alpha in [
        ("fresh", "fresh", FRESH, CONFIRM),
        ("earlier", "sample", volume.PIN, EXPLORE),
    ]:
        root = HERE / sub
        manifest = root / "manifest.json"
        if records.booking.digest(manifest) != pin:
            raise ValueError("different run")
        data = json.loads(manifest.read_bytes())
        for key, case in data["cases"].items():
            if key.endswith("/quiet"):
                info, tape = volume.inbox(key, case, root)
                result[name][key] = decode(info, tape, alpha)
    for key in json.loads((one.read.ROOT / "manifest.json").read_bytes())["cases"]:
        info, tape, _, _ = one.load(key, 0)
        result["earlier"][key] = decode(info, tape, EXPLORE)
        if key == one.KEY:
            result["selected"] = decode(info, tape, EXPLORE, 15, 127)
    if (
        len(result["fresh"]) != 16
        or len(result["earlier"]) != 33
        or "selected" not in result
    ):
        raise ValueError("panel changed")
    return result


if __name__ == "__main__":
    print(json.dumps(run(), indent=1, allow_nan=False))
