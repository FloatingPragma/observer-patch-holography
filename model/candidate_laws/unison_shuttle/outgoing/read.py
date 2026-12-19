"""One-sided tests of a stationary, always outgoing assignment of transfer work."""

import json
from pathlib import Path
import numpy as np
from scipy.stats import norm

from ..balance import work
from ..cycles import prices

HERE = Path(__file__).parent
ENDPOINTS = ("first", "mid")
SPLITS = ("plus", "minus")


def paired(mesh, f, y, z):
    """Joint estimate, covariance including both price conventions, independent errors."""
    meters = {k: v for k, _, v in work.instrument(mesh, f, y, z)}
    estimate = np.stack([meters[k]["joint"][0] for k in ENDPOINTS])
    B = prices.kick_matrix(mesh)
    eig, U = prices.basis(B.shape, tuple(B.indices), tuple(B.indptr), tuple(B.data))
    T = len(f)
    eye, lag = np.eye(T), np.eye(T, k=-1)
    tau, V = np.linalg.eigh((eye - lag).T @ (eye - lag))
    alpha = 13 / 25 * eig
    H = np.vstack([2 * lag, lag + eye])
    weights = (
        (H @ V)[:, :, None]
        * np.tile(f @ U, (2, 1))[:, None, :]
        * np.sqrt(3 * alpha / (tau[:, None] + alpha))
        / 12
    )
    X = weights.reshape(2 * T, -1)
    K = X @ X.T
    for j, k in enumerate(ENDPOINTS):
        section = slice(j * T, (j + 1) * T)
        np.testing.assert_allclose(
            K[section, section], meters[k]["joint"][1], atol=1e-10
        )
    a, b = mesh.pair.T

    def incidence(h):
        return (a == h).astype(int) - (b == h)

    d = incidence(0)
    second = next(h for h in reversed(range(1, mesh.n)) if incidence(h) @ d == 0)
    D = np.stack([d, incidence(second)])
    np.testing.assert_allclose(D @ U, 0, atol=1e-10)
    np.testing.assert_array_equal(D @ D.T, 3 * np.eye(2))
    e = D @ (y - np.cumsum(f, axis=0)).T / 3
    return estimate, K, e, second, meters


def score(value, variance, count):
    if variance < -1e-8:
        raise ArithmeticError("negative covariance")
    se = float(np.sqrt(max(0, variance)))
    if se > 1e-7:
        z = float(-value / se)
        return dict(
            value=float(value), se=se, z=z, adjusted=min(1.0, float(count * norm.sf(z)))
        )
    if value < -1e-8:
        raise ValueError("exact negative reading")
    return dict(value=float(value), se=se, z=None, adjusted=1.0)


def scan(meters, loss, count):
    T = len(loss)
    i, j = np.triu_indices(T + 1, k=1)

    def totals(x, K):
        s = np.r_[0.0, x.cumsum()]
        v = np.pad(K.cumsum(0).cumsum(1), ((1, 0), (1, 0)))
        return s[j] - s[i], v[j, j] + v[i, i] - v[i, j] - v[j, i]

    def signed(k):
        val, var = totals(*meters[k]["joint"])
        assert (val[var < 1e-14] >= -1e-8).all()
        return np.where(var > 1e-14, -val / np.sqrt(np.maximum(var, 1e-14)), -np.inf)

    def interval(k):
        begin, u = i[k], j[k]
        d = dict(begin=int(begin + 1), end=int(u), pairs=int(loss[begin:u].sum()))
        for p in ENDPOINTS:
            row = meters[p]
            v, C = row["joint"]
            d[p] = score(v[begin:u].sum(), C[begin:u, begin:u].sum(), count)
            for instrument in ("opening", "loop", "difference"):
                x, S = row[instrument]
                d[p][instrument] = prices.reading(
                    x[begin:u].sum(), S[begin:u, begin:u].sum()
                )
        return d

    a, b = map(signed, ENDPOINTS)
    both = np.minimum(a, b)
    return dict(
        first=interval(np.argmax(a)),
        mid=interval(np.argmax(b)),
        both=interval(np.argmax(both)),
        single=interval(np.argmax(np.where(j == i + 1, both, -np.inf))),
    )


def split(x, K, e):
    eig, V = np.linalg.eigh(K)
    if eig.min() < -1e-9:
        raise ValueError("invalid covariance")
    error = (V @ (np.sqrt(np.maximum(eig, 0)) * (V.T @ e.ravel()))).reshape(x.shape)
    return x + error, x - error


def chosen(select, measured, K):
    T = select.shape[1]
    total = 2 * K
    denom = total.diagonal().reshape(2, T).sum(0)
    w = np.maximum(-select.max(0), 0) / denom
    best = total.reshape(2, T, 2, T).max((0, 2))
    out = dict(labels=int(np.count_nonzero(w)))
    for k, x, S in (
        ("first", measured[0], total[:T, :T]),
        ("mid", measured[1], total[T:, T:]),
        ("upper", measured.max(0), best),
    ):
        out[k] = score(w @ x, w @ S @ w, 2 * 2 * 3 * 13)
    return out


def pool(rows):
    out = dict(labels=sum(r["labels"] for r in rows))
    for k in (*ENDPOINTS, "upper"):
        out[k] = score(
            sum(r[k]["value"] for r in rows),
            sum(r[k]["se"] ** 2 for r in rows),
            2 * 2 * 3 * 13,
        )
    return out


def run():
    root = work.ROOT
    pin = json.loads((root / "manifest.json").read_text())["cases"]
    count = sum(r["writes"] * (r["writes"] + 1) // 2 for r in pin.values())
    assert len(pin) == 12
    cases = {}
    for key, info, tape in work.records.cases(root):
        loss, f, mesh = work.currents(info, tape)
        x, K, e, home, meters = paired(mesh, f, *prices.instruments(tape))
        a, b = split(x, K, e)
        cases[key] = dict(
            home=home,
            writes=len(loss),
            intervals=scan(meters, loss, 4 * count),
            plus=chosen(a, b, K),
            minus=chosen(b, a, K),
        )
    totals = {k: pool([d[k] for d in cases.values()]) for k in SPLITS}
    return dict(
        manifest=work.records.booking.digest(root / "manifest.json"),
        count=count,
        cases=cases,
        totals=totals,
    )


if __name__ == "__main__":
    data = run()
    (HERE / "read.json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    for k, x in data["cases"].items():
        print(
            k,
            *[
                round(min(x["intervals"][p][i]["z"] for i in tags), 2)
                for p, tags in (
                    ("first", ["first"]),
                    ("mid", ["mid"]),
                    ("both", ENDPOINTS),
                    ("single", ENDPOINTS),
                )
            ],
        )
    print(data["count"], data["totals"])
