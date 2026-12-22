"""One frozen signed-work comparison on the independent quiet deliveries."""

from concurrent.futures import ProcessPoolExecutor
import json
import numpy as np
from scipy.stats import norm

from .. import records
from ..outgoing import model
from .run import HERE, SEEDS

ROOT = HERE / "sample"
METERS = ("opening", "loop", "joint")
PRICES = (*model.ENDPOINTS, "upper")


def short(info, tape):
    """Use the same instrument with the observed terminal label in place of 24."""
    n = info["passes"]
    if n == 0:
        empty = {k: dict(value=0.0, se=0.0, z=None) for k in PRICES}
        return dict(
            selected=[],
            weights=[],
            shift=0.0,
            predictions=[[], []],
            first=0.0,
            mid=0.0,
            upper=0.0,
            **{m: empty for m in METERS},
        )
    _, f, mesh = model.work.currents(info, tape)
    y, z = model.prices.instruments(tape)
    _, joint, _, _, meters = model.paired(mesh, f, y, z)
    d = tape["lo"][0] - tape["hi"][0]
    chart = {k: info[k] for k in ("neighbors", "faces", "ballots", "partners", "level")}
    forecast = model.predict(chart, d, f)
    upper = forecast.max(0)
    shift = 0.0
    for other in (
        model.predict(chart, d, f, True),
        model.predict(chart, np.nextafter(d, np.copysign(np.inf, d)), f),
    ):
        shift = max(shift, float(abs(other - forecast).max()))
        if shift > 0.0001 or not np.array_equal(other.max(0) < 0, upper < 0):
            raise ArithmeticError("unstable selection")
    var = joint.diagonal().reshape(2, n).sum(0)
    w = np.where(var > 0, np.maximum(0, -upper) / np.maximum(var, 1e-12), 0.0)
    out = dict(
        selected=(np.flatnonzero(w) + 1).tolist(),
        weights=w.tolist(),
        shift=shift,
        first=float(forecast[0] @ w),
        mid=float(forecast[1] @ w),
        upper=float(upper @ w),
        predictions=forecast.tolist(),
    )
    for key, K in model.covariances(f, mesh, joint).items():
        x = np.stack([meters[i][key][0] for i in model.ENDPOINTS])
        out[key] = model.contributions(w, x, K)
    return out


def descriptive(row):
    # The previous exploratory multiplicity factor has no role in this replication.
    for m in METERS:
        for p in PRICES:
            row[m][p].pop("adjusted", None)
    return row


def one(job):
    key, info, tape = job
    T = info["passes"]
    r = model.report(info, tape) if T >= model.N else short(info, tape)
    return key, dict(writes=T, labels=min(T, model.N), **descriptive(r))


def primary(total):
    upper = total["joint"]["upper"]
    z = upper["z"] if total["weight"] > 0 and upper["se"] > 0 else None
    return dict(
        value=upper["value"],
        sd_bound=upper["se"],
        score=z,
        tail_bound=float(norm.sf(z)) if z is not None and z > 0 else 1.0,
        clears_five=z is not None and z >= 5,
    )


def combine(rows):
    pooled = descriptive(model.total(list(rows.values())))
    dropped = {
        key: primary(model.total([r for k, r in rows.items() if k != key]))
        for key in rows
    }
    weights = {k: sum(r["weights"]) for k, r in rows.items()}
    denom = pooled["weight"]
    shares = {k: x / denom if denom else 0.0 for k, x in weights.items()}
    largest = max((max(r["weights"], default=0.0) for r in rows.values()), default=0.0)
    scores = [p["score"] for p in dropped.values() if p["score"] is not None]
    return dict(
        primary=primary(pooled),
        pooled=pooled,
        cases=rows,
        omit=dropped,
        omit_range=[min(scores), max(scores)] if scores else None,
        concentration=dict(
            shares=shares,
            largest_start=max(shares.values()),
            largest_label=largest / denom if denom else 0.0,
            contributing=sum(v > 0 for v in weights.values()),
        ),
    )


def run():
    manifest = ROOT / "manifest.json"
    pin = json.loads(manifest.read_text())
    if model.N != 24 or pin["repeat_plan"] != records.booking.digest(HERE / "PLAN.md"):
        raise ValueError("plan mismatch")
    if set(pin["cases"]) != {f"shuttle/L2-{s}/quiet" for s in SEEDS}:
        raise ValueError("different starts")
    with ProcessPoolExecutor(max_workers=3) as pool:
        rows = dict(pool.map(one, records.cases(ROOT)))
    return dict(manifest=records.booking.digest(manifest), **combine(rows))


if __name__ == "__main__":
    report = run()
    (HERE / "result.json").write_text(
        json.dumps(report, indent=1, allow_nan=False) + "\n"
    )
    print(report["primary"], report["omit_range"], report["pooled"])
