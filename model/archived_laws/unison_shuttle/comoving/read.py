"""Independent price of an interval with motion and no loss of charged tracks."""

from pathlib import Path
import json
import numpy as np
from ..fringe import read as meter
from ..cycles import prices
from ..balance import work
from ..exchange.read import evolve

HERE = Path(__file__).parent
ALPHA = 0.002
WIDTH = 22


def select(info, f, tape, loss):
    # Branch choice is a function of the signed transfers and initial contrasts.
    d = tape["lo"][0] - tape["hi"][0]
    first = min(WIDTH, len(f))
    pairs = info["initial_loads"].count(0) - loss.cumsum()
    assert info["initial_loads"].count(0) == info["initial_loads"].count(2)
    options = [
        (i, j)
        for i in range(1, first)
        for j in range(i + 1, first + 1)
        if pairs[i - 1] == pairs[j - 1] > 0 and np.any(f[i:j])
    ]
    if not options:
        return None
    diffs = []
    for delta, ref in [
        (d, True),
        (d, False),
        (np.nextafter(d, np.copysign(np.inf, d)), False),
    ]:
        series = evolve(info, delta, f[:first], reference=ref)
        total = series[:, :2].sum(1)
        diffs.append(np.array([total[j] - total[i] for i, j in options]))
    z = np.argmax(diffs, 1)
    assert (z == z[0]).all()
    i, j = options[z[0]]
    return dict(
        i=i,
        j=j,
        pairs=int(pairs[j - 1]),
        moves=int(np.count_nonzero(f[i:j])),
        forecast=diffs[0][z[0]],
        stability=float(np.max(abs(np.array(diffs) - diffs[0]))),
    )


def central(mesh, f, tape, i, j):
    y, z = prices.instruments(tape)
    B = prices.kick_matrix(mesh)
    eig, U = prices.basis(B.shape, tuple(B.indices), tuple(B.indptr), tuple(B.data))
    # Cut one is free. Do not condition on the common first loop errors.
    T = len(f)
    A = np.diff(np.eye(T), axis=0)
    tau, V = np.linalg.eigh(A.T @ A)
    a = 13 * eig / 25
    variance = 3 * a / (tau[:, None] + a)
    delta = (f[1:] - (B @ z[1:].T).T) @ U
    loc = V[[i - 1, j - 1]]
    mean = (loc @ ((V.T @ (y @ U) + (A @ V).T @ delta / a) * variance / 3)).T
    C = np.einsum("it,tk,jt->kij", loc, variance, loc)
    S = np.array([-1.0, 1.0])
    CS = C * S
    # Similar to a symmetric matrix, with real eigenvalues.
    vals = np.linalg.eigvals(CS)
    assert not np.iscomplexobj(vals)
    signed = mean * S
    M = np.cumsum(f, axis=0)[[i - 1, j - 1]]
    gradient = S @ np.sum((M - (M @ U) @ U.T) ** 2, axis=1) / 12
    noise = np.trace(CS, axis1=1, axis2=2).sum()
    square = np.sum(mean * signed)
    return dict(
        gradient=gradient,
        noise=noise,
        square=square,
        proxy=np.einsum("ki,kij,kj->", signed, C, signed),
        trace=np.sum(vals**2),
        fourth=np.sum(vals**4),
        norm=np.max(abs(vals)),
        estimate=gradient + (square - noise) / 12,
    )


def measured(info, counts, i, j, steps, n):
    allm = counts["misses"].astype(int)
    w = allm.max(axis=(0, 1))
    if not (meter.cp(w, ALPHA / (steps * 240))[1] < meter.GUARD).all():
        raise ArithmeticError("possible winding")
    t = [i - 1, j - 1]
    p = allm[t].reshape(-1, 2)
    low, high = meter.cp(p, ALPHA / (4 * n * 240))
    high = np.minimum(high, meter.GUARD)
    lin = ((p / meter.N) * meter.COEFF).sum(1).reshape(2, -1).sum(1)
    lower = (meter.lower(low) - low * meter.COEFF).sum(1).reshape(2, -1).sum(1)
    upper = (meter.upper(high) - high * meter.COEFF).sum(1).reshape(2, -1).sum(1)
    weights = 12 / np.bincount(np.ravel(info["faces"]))
    power = counts["dark"][t].astype(float) @ weights / meter.N
    return dict(
        linear=lin[1] - lin[0],
        min_correction=lower[1] - upper[0],
        max_correction=upper[1] - lower[0],
        potential=power[1] - power[0],
        sum_square=weights @ weights,
    )


def limits(cases):
    n = len(cases)

    def total(k):
        return sum(row["central"][k] for row in cases)

    t = np.log(2 / ALPHA)
    a = 4 * total("fourth") * t
    b = 8 * max(row["central"]["norm"] for row in cases) ** 2 * t
    q = total("proxy") - total("trace")
    rad = a + b * q + b * b / 4
    if rad < 0:
        raise ArithmeticError("failed proxy bound")
    R = max(0.0, q + b / 2 + np.sqrt(rad))
    margin = (np.sqrt((4 * total("trace") + 8 * R) * t) + np.sqrt(b * t / 2)) / (12 * n)
    estimate = total("estimate") / n
    return dict(
        proxy_upper=R,
        estimate=estimate,
        error=margin,
        lower=estimate - margin,
        gradient=total("gradient") / n,
    )


def pool(rows):
    cases = [r for r in rows.values() if r is not None]
    n = len(cases)
    central = limits(cases)

    def avg(k):
        return np.mean([r["measured"][k] for r in cases])

    kerr = meter.radius(np.sqrt(2 * 120 / n) * meter.COEFF, ALPHA)
    verr = meter.radius(np.array([np.sqrt(2 * avg("sum_square") / n)]), ALPHA)
    low = avg("linear") + avg("min_correction") - kerr
    high = avg("linear") + avg("max_correction") + kerr
    v = avg("potential")
    floor = low + v - verr + central["lower"]
    return dict(
        eligible=n,
        starts=len(rows),
        moves=sum(r["moves"] for r in cases),
        mean_forecast=np.mean([r["forecast"] for r in cases]),
        worst=max(r["stability"] for r in cases),
        central=central,
        kinetic_other=[low, high],
        linear=avg("linear"),
        potential=v,
        potential_error=verr,
        total_lower=floor,
        minus_gradient=floor - central["gradient"],
    )


def run():
    steps = 0
    selected = {}
    for key, info, tape, counts in meter.cases():
        loss, f, mesh = work.currents(info, tape)
        steps += len(f)
        row = select(info, f, tape, loss)
        if row:
            row["central"] = central(mesh, f, tape, row["i"], row["j"])
        selected[key] = row
    n = sum(bool(row) for row in selected.values())
    for key, info, tape, counts in meter.cases():
        row = selected[key]
        if row:
            row["measured"] = measured(info, counts, row["i"], row["j"], steps, n)
    return dict(
        manifest=meter.MANIFEST,
        plan=meter.digest(HERE / "PLAN.md"),
        cases=selected,
        pooled=pool(selected),
    )


if __name__ == "__main__":
    result = run()
    (HERE / "result.json").write_text(
        json.dumps(result, indent=1, allow_nan=False) + "\n"
    )
    print(result["pooled"])
