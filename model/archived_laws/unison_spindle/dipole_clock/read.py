"""Joint clock and electric comparison from the two delivered reports."""

from pathlib import Path
import json
import numpy as np
from scipy.stats import norm, chi2

from ..causal_clock import records, placement
from . import flight

HERE = Path(__file__).parent
Z = float(norm.isf(0.01 / 4))
FAST = 16 * flight.V / flight.UNIT


def estimate(w, values):
    return dict(y=float((w * values).sum()), var=float(3 * (w * w).sum()))


def evaluate(info, tape, certs):
    mesh, table, D, Q, U, W, A = flight.ledger(info)
    weights = (W / flight.UNIT) @ (D.T @ U).T
    # Verify each numerical limit before constructing either meter score.
    bounds = {}
    for kind in flight.CHOICES:
        rows = flight.inequalities(mesh, table, kind)
        f = certs[kind]
        c = flight.bound(A, mesh.pair, rows, f["proof"])
        if c != f["check"]:
            raise ArithmeticError("wrong bound")
        bounds[kind] = dict(
            fixed=c["intercept"] / c["scale"],
            slope=c["slope"] / c["scale"],
            total=c["numerator"] / (c["scale"] * flight.UNIT),
        )
    radius = sum(map(flight.upper_norm, A)) / flight.UNIT
    # Positive control with the same station coordinates as the directions.
    a, b = mesh.pair.T
    length = np.linalg.norm(U[a] - U[b], axis=1)
    # Free origins as in the earlier placement experiment.
    epochs = np.array(placement.interval(mesh, length[None, :])["epochs"]) / FAST
    slack = placement.schedule(mesh, length[None, :], epochs, 1 / FAST, 0.001)
    if slack <= 0:
        raise ArithmeticError("fast control too slow")
    prediction = float((A * U).sum() / flight.UNIT)
    opening = (tape["lo"] + tape["hi"]) / 2
    closing = tape["close"]
    difference = closing[:-1] - opening[1:]
    return dict(
        writes=len(Q),
        limits=bounds,
        unit=prediction,
        radius=radius,
        fast_slack=slack,
        close=estimate(weights, closing),
        next_open=estimate(weights[:-1], opening[1:]),
        blank=estimate(weights[:1], opening[:1]),
        diff_chi2=float((difference**2).sum() / 6),
        diff_df=difference.size,
    )


def pool(rows):
    y, v = [
        sum(r[meter][field] for r in rows for meter in ("close", "next_open"))
        for field in ("y", "var")
    ]
    sigma = np.sqrt(v)
    surface = sum(r["unit"] for r in rows)
    low = y - Z * sigma
    r = sum(r["radius"] for r in rows)
    out = {}
    for kind in flight.CHOICES:
        c, k, total = [
            sum(row["limits"][kind][m] for row in rows)
            for m in ("fixed", "slope", "total")
        ]
        out[kind] = dict(
            ceiling=total,
            z=(y - total) / sigma,
            minimum_speed=(low - c) / k,
            min_gain=low / total,
            fixed=c,
            slope=k,
        )
    channels = {}
    for m in ("close", "next_open", "blank"):
        obs = sum(r[m]["y"] for r in rows)
        sd = np.sqrt(sum(r[m]["var"] for r in rows))
        channels[m] = dict(value=obs, se=sd, zero_z=obs / sd)
    chi = sum(r["diff_chi2"] for r in rows)
    df = sum(r["diff_df"] for r in rows)
    return dict(
        count=len(rows),
        value=y,
        se=sigma,
        channels=channels,
        noise_ratio=np.sqrt(chi / df),
        noise_tail=chi2.sf(chi, df),
        dof=df,
        expected=surface,
        gain=y / surface,
        gain_se=sigma / surface,
        surface_z=(y - surface) / sigma,
        minimum_radius=low / r,
        radius_coefficient=r,
        tests=out,
    )


def report():
    rows = {}
    for key, info, tape, *_ in records.receipts():
        certs = json.loads((HERE / "certificates" / (key + ".json")).read_bytes())
        row = rows[key] = evaluate(info, tape, certs)
        summary = pool([row])
        print(
            key,
            round(summary["gain"], 3),
            round(summary["minimum_radius"], 3),
            [round(x["z"], 2) for x in summary["tests"].values()],
            flush=True,
        )
    return dict(
        manifests=records.PINS,
        z=Z,
        speed=flight.V / flight.UNIT,
        fast=FAST,
        results=rows,
        originals=pool(list(rows.values())[:4]),
        replicas=pool(list(rows.values())[4:]),
    )


if __name__ == "__main__":
    result = report()
    print(result["replicas"])
    (HERE / "result.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
