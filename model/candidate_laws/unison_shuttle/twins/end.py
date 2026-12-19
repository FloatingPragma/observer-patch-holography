"""Terminal power from the final delivered meters and their known variances."""

import json
import numpy as np
from scipy.stats import chi2, norm
from ...unison_spindle.wall_balance.power import limits
from .read import HERE, ROOT, records, prices, response, PRICES

TAIL = 0.01 / 12
CUTS = 12
PIN = "997c9651a9c9662f3ee743e649382082b585eb15cc8e807ad4709bafad08b0b3"


def final(info, tape):
    _, _, f, mesh = response.observed(info, tape)
    if len(f) < CUTS:
        raise ValueError("missing cuts")
    B = prices.kick_matrix(mesh)
    eig, U = prices.basis(B.shape, tuple(B.indices), tuple(B.indptr), tuple(B.data))
    np.testing.assert_allclose(U.T @ U, np.eye(41), atol=1e-12)
    y, z = prices.instruments(tape)
    close = y[-CUTS:] @ U
    blank = ((tape["lo"][0] + tape["hi"][0]) / 2) @ U
    delta = (f[1 - CUTS :] - (B @ z[1 - CUTS :].T).T) @ U
    x, v = close[0], np.full(len(eig), 3.0)
    for step, seen in zip(delta, close[1:], strict=True):
        prior = v + prices.LOOP_VAR * eig
        x = (3 * (x + step) + prior * seen) / (prior + 3)
        v = 3 * prior / (prior + 3)
    # Cov(x, close[-1]) = v. Avoid spurious tiny rotations in degenerate modes.
    gap = v.max() - v
    weight = np.sqrt(np.where(gap < 1e-13, 0, gap) / (3 - v))
    np.testing.assert_allclose(v + (3 - v) * weight**2, v.max(), rtol=0, atol=1e-12)
    mixed = x + weight * (close[-1] - x)
    return dict(
        direct=prices.sq(close[-1]),
        combined=prices.sq(mixed),
        blank=prices.sq(blank),
        variance=float(v.max()),
        moves=int(np.count_nonzero(f)),
    )


def power(rows, method):
    v = 3.0 if method == "direct" else rows[0]["variance"]
    n = len(rows)
    df = n * 41
    score = sum(r[method] for r in rows) / v
    lo, hi = limits(score, df, TAIL)
    if hi is None:
        raise ArithmeticError("power smaller than the instrument blank")
    unit = v / (12 * n)
    return dict(value=(score - df) * unit, low=lo * unit, high=hi * unit, score=score)


def subtract(a, b):
    return dict(
        value=a["value"] - b["value"],
        low=a["low"] - b["high"],
        high=a["high"] - b["low"],
    )


def run():
    work = json.loads((HERE / "results.json").read_bytes())
    if work["manifest"] != PIN or records.booking.digest(ROOT / "manifest.json") != PIN:
        raise ValueError("changed panel")
    arms, more, fewer = {}, [], []
    for key, info, tape in records.cases(ROOT):
        _, name, side = key.split("/")
        arms.setdefault(name, {})[side] = final(info, tape)
    for name, pair in arms.items():
        a, b = pair["a"], pair["b"]
        np.testing.assert_allclose(a["blank"], b["blank"], rtol=0, atol=0)
        expected = "a" if a["moves"] >= b["moves"] else "b"
        assert expected == work["cases"][name]["contrast"]["more"]
        more.append(pair[expected])
        fewer.append(pair["b" if expected == "a" else "a"])
    assert len(more) == 16 and len({r["variance"] for r in more + fewer}) == 1
    blank = sum(row["blank"] for row in more) / 3
    df = 41 * len(more)
    contrast = {}
    for p in PRICES:
        j = work["pooled"]["mean"][p]["joint"]
        e = norm.isf(TAIL) * j["se"]
        contrast[p] = dict(value=j["value"], low=j["value"] - e, high=j["value"] + e)
    tests = {}
    for method in ("direct", "combined"):
        high, low = power(more, method), power(fewer, method)
        gap = subtract(high, low)
        tests[method] = dict(
            more=high,
            fewer=low,
            contrast=gap,
            residual={p: subtract(c, gap) for p, c in contrast.items()},
        )
    return dict(
        manifest=PIN,
        plan=records.booking.digest(HERE / "END.md"),
        cases=arms,
        tail=TAIL,
        df=df,
        blank=blank,
        blank_tail=2 * min(chi2.cdf(blank, df), chi2.sf(blank, df)),
        work=contrast,
        tests=tests,
    )


if __name__ == "__main__":
    result = run()
    (HERE / "end.json").write_text(json.dumps(result, indent=1, allow_nan=False) + "\n")
    print(result["tests"])
