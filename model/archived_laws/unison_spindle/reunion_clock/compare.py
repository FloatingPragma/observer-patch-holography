"""Score two counterpropagating hands from the same rejoining transactions."""

from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path

import numpy as np

from .. import clock, clock_trial
from ..reunion_stock import read
from ..seal_survey import larger
from ..wall_clock import replication

HERE = Path(__file__).parent
WIDTH = 24
ERROR = 1e-7
DELAYS = (-0.5, -0.25, -0.125, 0.125, 0.25, 0.5)
LIMIT = float(np.log(200 * 3 * 10 / 0.01))


def delivered(job):
    panel, key, base, row = job
    pin = None
    if panel == "L3":
        info, tape, signs, _ = larger.read(base, "spindle", key)
    elif base is None:
        name, pin, info, tape, signs, _ = replication.deliveries(row)
        if name != key or replication.timing.ARMS[0] != "spindle":
            raise ValueError("wrong booking")
        signs = signs[:, :, 0]
    else:
        info, tape, signs = clock_trial.read(base, key, row)
    return pin, info, tape, signs


def pairs(info, mesh, gains, rows, trigger, contrast):
    """No hand sign values. Trace each receiving address from its incoming origin."""
    seq = rows["t"]
    use = (
        (seq + 2 <= WIDTH)
        & (rows["start"] != rows["bit"])
        & (rows["start"] == rows["end"])
    )
    t, e, x, g = [rows[key][use] for key in ("t", "e", "bit", "g")]
    d = gains[t, e]
    assert np.all(abs(d) == 1) and (gains[t + 1, e] == -d).all()
    assert trigger[t[:, None], mesh.pair[e]].all()
    stop = min(clock.STOP, len(trigger))
    design = clock.design(info, contrast[:stop], trigger[:stop].astype(int))
    origin, labels = clock_trial.routes(info, mesh, design, trigger[:stop])
    # A trigger at t resets both. In the next write the preceding local
    # contacts (if present) cannot include any swap at these homes.
    index = np.full((stop, mesh.n), -1, dtype=int)
    index[design["write"] - 1, origin] = np.arange(len(design))
    ix = index[(t + 1)[:, None], mesh.pair[e]]
    if np.any(ix < 0) or np.unique(ix).size != ix.size:
        raise ValueError("missing or repeated target")
    ix = ix.ravel()
    selected = design[ix]
    hops = labels[ix, -1].reshape(-1, 2)
    if not np.all(selected["age"] == 1) or np.any(hops < 1):
        raise ValueError("wrong reset or route")
    if np.any(selected["poly"][:, 2:]):
        raise ValueError("unexpected hand age")
    clean = (hops == 1).all(axis=1)
    np.testing.assert_array_equal(
        selected["receiver"].reshape(-1, 2)[clean], mesh.pair[e[clean], ::-1]
    )
    return dict(
        t=t.repeat(2),
        edge=e.repeat(2),
        receive=selected["receiver"],
        kick=(d[:, None] * np.array([1, -1])).ravel(),
        excess=((2 * x - 1) * g).repeat(2),
        clean=clean.repeat(2),
        axial=selected["poly"][:, 0],
        tangent=selected["poly"][:, 1],
        high=selected["high"],
    )


def probabilities(data, *, gain=1, elapsed=1):
    """Change only the selected kick or the common free turn at the reset."""
    theta = clock.LOW * elapsed
    triplet = data["axial"] + data["tangent"] * np.exp(-1j * theta)
    doublet = data["high"] * np.exp(-1j * clock.RHO * theta)
    shift = (gain - 1) * data["kick"]
    p = abs(triplet * np.exp(1j * shift / 9) + doublet * np.exp(-1j * shift / 6)) ** 2
    if not np.all(np.isfinite(p) & (p >= 0) & (p <= 1 + 1e-10)):
        raise ArithmeticError("invalid probabilities")
    return np.clip(p, 1e-12, 1 - 1e-12)


def forecasts(data):
    p = probabilities(data)
    return p, dict(
        fair=np.full_like(p, 0.5),
        stopped=probabilities(data, elapsed=0),
        omit=probabilities(data, gain=0),
        reverse=probabilities(data, gain=-1),
        **{
            f"{delay:+}": probabilities(data, elapsed=1 + delay * data["excess"])
            for delay in DELAYS
        },
    )


def score(actual, rivals, plus):
    """Log evidence, expected log evidence and variance at the reference."""
    rows = {}
    for name, q in rivals.items():
        a = np.log(actual / np.minimum(1, q + ERROR))
        b = np.log((1 - actual) / np.minimum(1, 1 - q + ERROR))
        rows[name] = [
            float(np.where(plus, a, b).sum()),
            float((actual * a + (1 - actual) * b).sum()),
            float((actual * (1 - actual) * (a - b) ** 2).sum()),
        ]
    return dict(
        signs=len(plus),
        plus=int(plus.sum()),
        forecast=float(actual.sum()),
        scores=rows,
    )


def case(job):
    key = job[1]
    pin, info, tape, signs = delivered(job)
    mesh, gains, _, rows = read.collect(info, tape)
    trigger = signs != 0
    data = pairs(info, mesh, gains, rows, trigger, tape["lo"] - tape["hi"])
    actual, rivals = forecasts(data)
    # Reveal the sign only after the full forecast is fixed.
    observed = signs[data["t"] + 1, data["receive"]]
    if not np.all(np.isin(observed, [-1, 1])):
        raise ValueError("missing public sign")
    panels = dict(
        all=np.ones(len(actual), bool),
        sensitive=data["excess"] != 0,
        clean=data["clean"],
    )
    result = {
        name: score(
            actual[keep], {k: v[keep] for k, v in rivals.items()}, observed[keep] > 0
        )
        for name, keep in panels.items()
    }
    return key, pin, result


def run(data, extra, large):
    cases, pins = {}, {}
    with ProcessPoolExecutor(max_workers=3) as pool:
        for key, pin, result in pool.map(case, read.jobs(data, extra, large)):
            if key in cases:
                raise ValueError("duplicate booking")
            if pin is not None:
                pins[key] = pin, None
            cases[key] = result
            print(key, result["all"]["signs"], flush=True)
    replication.combine(pins, lambda z: len(z))
    expected = json.loads((read.HERE / "read.json").read_bytes())["cases"]
    if cases.keys() != expected.keys() or len(cases) != 180:
        raise ValueError("wrong settlement list")
    levels = {
        k: read.total([r for key, r in cases.items() if key.startswith(k)])
        for k in ("L2", "L3")
    }
    return dict(
        width=WIDTH, threshold=LIMIT, allowance=ERROR, levels=levels, cases=cases
    )


if __name__ == "__main__":
    results = run(**vars(read.parser().parse_args()))
    (HERE / "results.json").write_text(
        json.dumps(results, indent=1, allow_nan=False) + "\n"
    )
