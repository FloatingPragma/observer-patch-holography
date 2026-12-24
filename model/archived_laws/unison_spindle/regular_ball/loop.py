"""Test direct magnetic-loop coordinates, their impulse and the nonlinear work term."""

import json
import numpy as np
from scipy.stats import chi2, norm

from ...chime import sphere
from ...unison_loom import connection, relativity as kg
from .. import field_transfer
from ..causal_clock import records
from ..wall_balance import order
from . import drive, measure, work

H = kg.H
TAIL = 0.01 / (40 * 5)
TREND = np.log(40 * 2 / 0.01)


def receipts():
    yield from drive.receipts()
    for key, info, tape, *_ in records.receipts():
        yield "clock", key, info, tape


def costs(settings, delta):
    area = 6 / np.bincount(np.asarray(settings["faces"]).ravel())
    rows = []

    def record(gain, electric, values, gradient):
        kinetic = np.vdot(electric, electric).real / 10
        potential = area @ (1 - (values[:, 0] + values[:, 2]) / 5)
        mixed = H * np.vdot(electric, gradient).real / 10
        prev = connection.central(electric)
        new = electric + gain[:, None, None] * connection.Y - H * gradient
        payment = gain @ (prev + connection.central(new)) / 12
        first = gain @ prev / 6 + gain @ gain / 12
        end = H * np.vdot(new, gradient).real / 10
        rows.append([kinetic, potential, mixed, payment, first, end])

    result = drive.drive(settings, delta, record_cost=record)
    K, V, A, M, F, B = np.array(rows).T
    cost = K + V
    corrected = cost - A
    error = np.diff(V) - B[:-1] - A[1:]
    np.testing.assert_allclose(np.diff(corrected), M[:-1] + error, atol=3e-10)
    return result, dict(
        raw=cost[1:],
        midpoint=corrected[1:],
        net=V[0] + np.maximum(np.cumsum(F[:-1]), np.cumsum(M[:-1])),
        remainder=error.cumsum(),
    )


def direct(cal, x0, j, m):
    """J alone drives momentum. Translate the position by the change in loop correction."""
    v, _, (_, q, k, B, *_) = cal
    X = x0 + m[0] / k
    P = np.zeros(8)
    path = []
    for t, gain in enumerate(j):
        opening = P.copy()
        G = k * X
        Q = (P + gain) / B
        U = H * B * (H * (P + gain) / 2 - X) / v
        P = B * (np.cos(q * v) * Q + np.sin(q * v) * U / q)
        path.append([opening, G, P])
        if t + 1 < len(j):
            X = X + H * P + (m[t + 1] - m[t]) / k
    return np.array(path)


def impulse(target, reference, hk, alpha):
    def readings(y):
        return np.diff(y[:, 1], axis=0) - hk * (y[:-1, 2] + y[1:, 0]) / 2

    sd = np.sqrt(6 * alpha + 1.5 * hk**2)
    y = readings(target)[::2] / sd
    p = readings(reference)[::2] / sd
    blank = ((target[:-1, 2] - target[1:, 0]) / np.sqrt(6))[::2]
    projection = p / np.linalg.norm(p)
    z = np.sum(projection * y)
    noise = np.sum(projection * blank)
    return dict(
        n=p.size,
        squared=float(np.sum(y * y)),
        p_square=chi2.sf(np.sum(y * y), y.size),
        expected=np.linalg.norm(p),
        projection=z,
        blank=noise,
        miss=z - np.linalg.norm(p),
    )


def compare(info, tape):
    settings = {k: info[k] for k in drive.LAYOUT}
    (inst, words, x0, j, m), cost = costs(settings, tape["lo"] - tape["hi"])
    np.testing.assert_array_equal(sphere._codes(info).reshape(words.shape), words)
    cal = drive.scales(inst)
    v, _, (_, q, k, B, *_) = cal
    forecast, Q, U, _ = drive.cuts(cal, x0, j, m)
    alternate = direct(cal, x0, j, m)
    discrepancy = np.max(abs(forecast - alternate))
    np.testing.assert_allclose(forecast, alternate, atol=2e-7)
    target = field_transfer.projected(tape, inst)[:, :8].reshape(-1, 3, 8)
    alpha = inst["alpha"][:8]
    score = (target - alternate) ** 2 * kg.S
    score[:, 1] /= alpha
    P = (target[:-1, 2] + target[1:, 0]) / 2
    Z = alternate[1:, 1] / k
    rates = H * B / v * (H * alternate[:-1, 2] / 2 - Z)
    first = measure.energy(cal, Q[:-1], U[:-1])
    loop = measure.energy(cal, Q[:-1], rates)
    c, R = measure.rotation(cal, alpha)
    design = np.column_stack([alternate[:-1, 2], alternate[1:, 1]]) @ R
    observed = np.column_stack([P, target[1:, 1]]) @ R
    np.testing.assert_allclose((design**2 * c).sum(1), loop["volume"], atol=3e-9)
    trend = order.select(design, observed, c, 1.0)
    study = {}
    for label, values in [("loop", loop), ("accumulated", first)]:
        E = values["closed"] * (v / H) ** 2 / 6
        result = study[label] = dict(
            maximum=max(E),
            first_volume=values["volume"][0],
            max_volume=max(values["volume"]),
        )
        for name in ("raw", "midpoint", "net"):
            ratio = E / cost[name]
            if min(cost[name]) <= 0:
                raise ArithmeticError("nonpositive reference")
            i = int(ratio.argmax())
            result[name] = dict(
                ratio=ratio[i],
                at=i + 1,
                energy=E[i],
                budget=cost[name][i],
                excess=int((ratio > 1).sum()),
            )
    return dict(
        writes=len(j),
        difference=discrepancy,
        chi=score.sum(),
        n=target.size,
        p=chi2.sf(score.sum(), target.size),
        impulse=impulse(target, alternate, H * k, alpha),
        trend={d: t["log_bound"] for d, t in trend.items()},
        remainder=np.max(abs(cost["remainder"])),
        study=study,
    )


def run():
    report = dict(
        pins={**drive.power.PINS, "sample": drive.SAMPLE, "clock": records.PINS},
        impulse_tail=TAIL,
        z=norm.isf(TAIL),
        trend_threshold=TREND,
        panels={},
    )
    clocks = 0
    for panel, key, info, tape in receipts():
        row = compare(info, tape)
        if panel == "clock":
            w, g = work.read(info, tape)
            row["work"] = work.summarize(w, g, drive.scales(kg.instrument(info))[0])
            clocks += len(w["cap"])
        report["panels"].setdefault(panel, {})[key] = row
        print(
            key,
            round(row["study"]["loop"]["midpoint"]["ratio"], 4),
            round(row["impulse"]["projection"], 2),
            row["trend"],
            flush=True,
        )
    if (10 * clocks + 4 * 12) * work.TAIL > 0.01:
        raise ValueError("budget exceeded")
    return report


if __name__ == "__main__":
    (drive.HERE / "loop.json").write_text(
        json.dumps(run(), indent=1, allow_nan=False) + "\n"
    )
