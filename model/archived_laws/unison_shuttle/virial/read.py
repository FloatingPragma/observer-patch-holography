"""Use the same delivered current and fresh next-opening detector as the trajectory test."""

import json
from pathlib import Path

import numpy as np
from scipy.stats import norm

from ...chime import sphere
from .. import records
from ..current import read as current

HERE = Path(__file__).parent
ROOT = HERE.parent / "quiet" / "sample"
PIN = "29d3bfdc11fa1de0e9c97343b57899851428d9b0a731b8cc04f033958bfcee9b"
RHO = 1 / 32
INNER, OUTER = 0.005 * RHO, 0.02 * RHO


def pressure(h, R):
    """h writes each side. Assume the endpoint RMS radii do not exceed R."""
    return dict(max_trace_fraction=(R / h) ** 2, max_light_distance_per_write=R / h)


def window_bound(weights, lower):
    """Lower bound on the integrated spatial trace using only forward windows."""
    T = len(weights) + 1
    t = np.arange(1, T)
    # Integral of the triangular weight on each short window.
    area = np.minimum(t, T - t) * INNER + np.where(2 * t < T, 1, -1) * INNER**2 / 2
    dual = np.sum(np.sum(weights**2, axis=1) / area)
    cost = (1 / (2 * INNER) - 1 / OUTER) / (8 * np.pi)
    trace = cost * max(0.0, lower) ** 2 / dual
    return dict(
        triangle_cost=dual,
        integrated_trace_floor=trace,
        confined_energy_floor=trace / RHO**2,
        enlarged_energy_floor=trace / (RHO + OUTER) ** 2,
    )


def measure(info, tape, hands):
    native = current.read(info, tape, hands)
    if native["min_chord"] * RHO <= 2 * OUTER:
        raise ValueError("overlapping collars")
    if native["speed"][0] >= 1 or current.RADII[0] != RHO:
        raise ValueError("speed bound")
    reading = native["flux"]["dynamic"]
    # Each home's last transaction of each active write. Drop the final
    # write because it has no subsequent opening.
    after = sphere._codes(info)[:, 2:-3:3].T.astype(int) // 3 % 3
    if len(after) != native["writes"] - 1:
        raise ValueError("incorrect final cut")
    centered = after - after.mean(axis=0)
    total = np.sum(abs(centered))
    np.testing.assert_allclose(total, reading["weight"])
    weights = centered / total
    np.testing.assert_allclose(weights.sum(axis=0), 0.0, atol=1e-13)
    scale = np.linalg.norm(weights, axis=1).sum()
    floor = max(0.0, reading["lower"]) / scale
    coefficient = (1 / INNER - 1 / OUTER) / (8 * np.pi)
    h = (len(after) - 1) // 2
    return dict(
        writes=native["writes"],
        cuts=[1, 1 + h, 1 + 2 * h],
        half_span=h,
        flux=reading,
        no_change_z=reading["measured"] / reading["sigma"],
        residual_z=(reading["measured"] - reading["prediction"]) / reading["sigma"],
        sum_weight_norm=scale,
        flux_norm_floor=floor,
        energy_floor=coefficient * floor**2,
        windows=window_bound(weights, reading["lower"]),
        core=pressure(h, RHO),
        enlarged=pressure(h, RHO + OUTER),
    )


def run():
    if records.booking.digest(ROOT / "manifest.json") != PIN:
        raise ValueError("changed manifest")
    manifest = json.loads((ROOT / "manifest.json").read_bytes())["cases"]
    seals = json.loads((ROOT / "receipts.json").read_bytes())
    rows = {}
    for seed in range(240191, 252191, 1000):
        key = f"shuttle/L2-{seed}/quiet"
        info, tape, hands, receipts = records.receive(ROOT, key, manifest[key])
        if seals[key] != receipts or [s["receiver"] for s in receipts] != [0, 319]:
            raise ValueError("incorrect seals")
        rows[key] = measure(info, tape, hands)
    return dict(
        manifest=PIN,
        radius=RHO,
        inner=INNER,
        outer=OUTER,
        adjacent=pressure(1, RHO),
        family_tail=len(rows) * norm.sf(5),
        cases=rows,
    )


if __name__ == "__main__":
    (HERE / "bounds.json").write_text(
        json.dumps(run(), indent=1, allow_nan=False) + "\n"
    )
