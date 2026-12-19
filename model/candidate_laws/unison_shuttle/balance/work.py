"""Signed work with no concurrent loss of charge pairs, from both sealed receivers."""

import json
from pathlib import Path

import numpy as np
from scipy.stats import chi2

from .. import records, response
from ..cycles import prices
from ..quiet.read import ROOT

HERE = Path(__file__).parent
METERS = ("opening", "loop", "joint", "difference")
PRICES = ("first", "mid")


def currents(info, tape):
    start, end, f, mesh = response.observed(info, tape)
    codes = records.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    a, b = codes // 27, codes // 9 % 3
    loss = ((a == 2) & (b == 0)).sum((0, 2))
    np.testing.assert_array_equal(loss, ((a == 0) & (b == 2)).sum((0, 2)))
    for sign in (2, 0):
        np.testing.assert_array_equal(
            loss, (start == sign).sum(1) - (end == sign).sum(1)
        )
    assert loss.sum() == info["strict_repairs"]
    return loss, f, mesh


def instrument(mesh, f, y, z):
    """Joint work covariance in temporal and circulating spatial modes."""
    B = prices.kick_matrix(mesh)
    eig, U = prices.basis(B.shape, tuple(B.indices), tuple(B.indptr), tuple(B.data))
    T = len(f)
    lag = np.eye(T, k=-1)
    A = np.eye(T) - lag
    tau, V = np.linalg.eigh(A.T @ A)
    alpha = (13 / 25) * eig
    c = alpha / (tau[:, None] + alpha)
    loop = np.cumsum(f - (B @ z.T).T, axis=0)
    joint = loop + V @ (c * (V.T @ (y - loop) @ U)) @ U.T
    mode = f @ U
    g = np.cumsum(f - mode @ U.T, axis=0)
    n = (f * f).sum(1)
    for name, H, offset in (("first", 2 * lag, n / 12), ("mid", lag + np.eye(T), 0)):

        def work(E):
            return (f * (H @ E)).sum(1) / 12 + offset

        def covariance(var):
            design = (H @ V)[:, :, None] * mode[:, None, :] * np.sqrt(var) / 12
            X = design.reshape(T, -1)
            return X @ X.T

        direct = work(y)
        independent = work(loop)
        R = 3 * (H @ H.T) * (f @ f.T) / 144
        S = covariance(3 * alpha / tau[:, None])
        J = covariance(3 * c)
        G = (f * ((lag + np.eye(T)) @ g)).sum(1) / 12
        yield (
            name,
            G,
            dict(
                opening=(direct, R),
                loop=(independent, S),
                joint=(work(joint), J),
                difference=(direct - independent, R + S),
            ),
        )


def statistic(value, covariance, mask):
    x = value[mask]
    M = covariance[np.ix_(mask, mask)]
    d, W = np.linalg.eigh(M)
    ok = d > 1.0e-11
    projection = x @ W
    np.testing.assert_allclose(projection[~ok], 0, atol=1.0e-8)
    return summary(x.sum(), M.sum(), np.sum(projection[ok] ** 2 / d[ok]), ok.sum())


def summary(value, variance, square, rank):
    return dict(
        value=float(value),
        se=float(np.sqrt(max(variance, 0))),
        chi2=float(square),
        rank=int(rank),
        tail=max(1.0e-300, float(chi2.sf(square, rank))) if rank else None,
    )


def panel(loss, f, meters, save=False):
    keep = loss == 0
    result = dict(
        writes=len(loss),
        no_loss=int(keep.sum()),
        pairs=int(loss.sum()),
        moves=int(abs(f[keep]).sum()),
        moves_with_loss=int(abs(f[~keep]).sum()),
    )
    if save:
        result["labels"] = dict(pairs=loss.tolist(), moves=abs(f).sum(1).tolist())
    for price, g, readings in meters:
        out = {}
        for meter in METERS:
            v, C = readings[meter]
            out[meter] = statistic(v, C, keep)
            if meter == "joint":
                out["with_loss"] = prices.reading(
                    v[~keep].sum(), C[np.ix_(~keep, ~keep)].sum()
                )
                if save:
                    result["labels"][price] = dict(
                        value=v.tolist(), se=np.sqrt(np.diag(C)).tolist()
                    )
        result["gauss"] = float(g[keep].sum())
        result[price] = out
    return result


def pool(rows):
    out = {
        k: sum(r[k] for r in rows)
        for k in ("writes", "no_loss", "pairs", "moves", "moves_with_loss", "gauss")
    }
    for price in PRICES:
        out[price] = {}
        for meter in (*METERS, "with_loss"):
            terms = [r[price][meter] for r in rows]
            x = sum(m["value"] for m in terms)
            v = sum(m["se"] ** 2 for m in terms)
            if meter == "with_loss":
                out[price][meter] = prices.reading(x, v)
            else:
                out[price][meter] = summary(
                    x, v, sum(m["chi2"] for m in terms), sum(m["rank"] for m in terms)
                )
    return out


def run():
    rows = {}
    for name, info, tape in records.cases(ROOT):
        loss, f, mesh = currents(info, tape)
        y, z = prices.instruments(tape)
        assert len(loss) > 24
        rows[name] = {}
        for key, t in (("full", len(f)), ("early", 24)):
            meters = instrument(mesh, f[:t], y[:t], z[:t])
            rows[name][key] = panel(loss[:t], f[:t], meters, key == "full")
    assert set(rows) == {f"shuttle/L2-{n}/quiet" for n in range(240191, 252191, 1000)}
    return dict(
        manifest=records.booking.digest(ROOT / "manifest.json"),
        cases=rows,
        pooled={k: pool([v[k] for v in rows.values()]) for k in ("full", "early")},
    )


if __name__ == "__main__":
    data = run()
    (HERE / "work.json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")
    print(json.dumps(data["pooled"], indent=1))
