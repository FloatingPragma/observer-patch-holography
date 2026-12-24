"""Compare regular waves and estimate the required gravity from electric reports."""

import json
import numpy as np
from scipy.stats import chi2

from ...unison_loom import relativity as kg
from .. import field_transfer as transfer
from ..wall_balance import order, power
from . import drive

TAIL = 0.01 / (33 * 4)
LOG_LIMIT = np.log(33 * 2 / 0.01)
FIT_TAIL = 0.01 / (33 * 3)
MODES = ("driven", "closed", "no_m")


def energy(cal, Q, U):
    _, beta, (ell, q, _, _, _, W, S) = cal
    sq = Q**2
    closed = ((U**2 + q**2 * sq) / 2).sum(-1)
    source = closed - (beta * S * sq / 6).sum(-1)
    volume = ((W * U**2 + (q * q * W + S / 3 - 1) * sq) / 8).sum(-1)
    lower = ((ell / 2 + beta / 3) * S * sq).sum(-1)
    if np.any(source < lower - 1e-12):
        raise ArithmeticError("harmonic lower bound")
    return dict(closed=closed, source=source, volume=volume, lower=lower)


def rotation(cal, alpha):
    """Whiten electric and loop noise and diagonalize the fixed-area volume form."""
    v, _, (_, q, k, B, _, W, S) = cal
    h = kg.H
    unit = np.sqrt(np.r_[np.full(8, 1.5), alpha / kg.S])
    # (P,G-m) to (Q,U)
    M = np.block(
        [
            [np.diag(1 / B), np.zeros((8, 8))],
            [np.diag(h * h * B / (2 * v)), np.diag(-h * B / (k * v))],
        ]
    )
    weights = np.r_[q * q * W + S / 3 - 1, W] / 8
    form = (M * unit).T @ np.diag(weights) @ (M * unit)
    values, vec = np.linalg.eigh(form)
    if min(values) <= 0:
        raise ArithmeticError("indefinite volume")
    return values, vec / unit[:, None]


def measured_power(cal, raw):
    _, beta, (ell, _, _, B, _, _, S) = cal
    N = raw["labels"]
    bands = []
    for d, index in [(1, 0), (2, 3)]:
        low, high = power.limits(raw["electric"][d - 1], N * (2 * d + 1), TAIL)
        if high is None:
            raise ArithmeticError("empty power interval")
        bands.append(1.5 * S[index] / (N * B[index] ** 2) * np.array([low, high]))
    return dict(
        trace=np.array(bands).tolist(),
        mass_floor=sum((d / 2 + beta / 3) * y[0] for d, y in enumerate(bands, 1)),
        closed_floor=sum((d + beta) * y[0] / 2 for d, y in enumerate(bands, 1)),
    )


def evaluate(info, tape):
    inst, x0, j, m = drive.checked(info, tape)
    cal = drive.scales(inst)
    alpha = inst["alpha"][:8]
    target = transfer.projected(tape, inst)[:, :8].reshape(-1, 3, 8)
    weight = kg.S * np.array([np.ones(8), 1 / alpha, np.ones(8)])
    loss = {}
    for name in MODES:
        pred, Q, U, start = drive.cuts(cal, x0, j, m, name)
        loss[name] = float(np.sum((target - pred) ** 2 * weight))
        if name == "driven":
            forecast = pred
            readings = energy(cal, Q, U)
    n = len(j) - 1
    if n < 2:
        raise ValueError("too short for the stated comparison")
    P = (target[:-1, 2] + target[1:, 0]) / 2
    raw = dict(
        labels=n,
        electric=[np.sum(P[:, kg.band(d)] ** 2) / 1.5 for d in [1, 2]],
        noise=np.sum((target[:-1, 2] - target[1:, 0]) ** 2) / 6,
        initial=float(start @ start / 2),
    )
    c, R = rotation(cal, alpha)
    obs = np.column_stack([P, target[1:, 1] - m[1:]]) @ R
    design = np.column_stack([forecast[:-1, 2], forecast[1:, 1] - m[1:]]) @ R
    np.testing.assert_allclose(
        np.sum(c * design**2, axis=1), readings["volume"][:-1], atol=1e-10
    )
    trend = order.select(design, obs, c, 1.0)
    refs = {
        k: dict(first=y[0], minimum=y.min(), maximum=y.max(), mean=y.mean())
        for k, y in readings.items()
    }
    return dict(n=target.size, loss=loss, raw=raw, forecast=refs, trend=trend), cal


def pool(rows):
    raw = dict(
        labels=sum(r["raw"]["labels"] for r in rows),
        electric=np.sum([r["raw"]["electric"] for r in rows], axis=0).tolist(),
        noise=sum(r["raw"]["noise"] for r in rows),
    )
    raw["initial"] = (
        sum(r["raw"]["labels"] * r["raw"]["initial"] for r in rows) / raw["labels"]
    )
    return dict(
        n=sum(r["n"] for r in rows),
        loss={k: sum(r["loss"][k] for r in rows) for k in MODES},
        raw=raw,
        trend={
            k: dict(log_bound=sum(r["trend"][k]["log_bound"] for r in rows))
            for k in ("rise", "fall")
        },
    )


def summarize(row, cal):
    row["p"] = {k: chi2.sf(y, row["n"]) for k, y in row["loss"].items()}
    r = row["raw"]
    row["noise_upper"] = chi2.sf(r["noise"], 8 * r["labels"])
    row["bound"] = measured_power(cal, r)
    return row


def run():
    out = dict(
        pins={**power.PINS, "sample": drive.SAMPLE},
        power_tail=TAIL,
        trend_limit=LOG_LIMIT,
        fit_tail=FIT_TAIL,
        panels={},
    )
    for panel, key, info, tape in drive.receipts():
        r, cal = evaluate(info, tape)
        if "scales" not in out:
            out["scales"] = dict(speed=cal[0], beta=cal[1], modes=cal[2].tolist())
        np.testing.assert_allclose(out["scales"]["modes"], cal[2], atol=1e-11)
        cases = out["panels"].setdefault(panel, dict(cases={}))["cases"]
        cases[key] = summarize(r, cal)
        print(
            key,
            r["n"],
            r["p"],
            r["bound"]["mass_floor"],
            [t["log_bound"] for t in r["trend"].values()],
            flush=True,
        )
    for panel in out["panels"].values():
        panel["pool"] = summarize(pool(list(panel["cases"].values())), cal)
    return out


if __name__ == "__main__":
    result = run()
    (drive.HERE / "results.json").write_text(
        json.dumps(result, allow_nan=False, indent=1) + "\n"
    )
