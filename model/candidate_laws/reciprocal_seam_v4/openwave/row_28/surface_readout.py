"""Time the signed guide response using calibrated three-home preparations."""

import json
from hashlib import sha256
from pathlib import Path

import numpy as np

from . import guide_current as guide, field_contrast as c, local_gain, return_limit
from ..rest_reference.eligible import require

r = c.r
OUT = Path(__file__).with_suffix(".json")
N = 2560
BINS = 32
STEP = np.r_[c.STEPS, c.STEPS[0] / 8]
SHIFTS = np.r_[0, np.ravel(np.column_stack([STEP, -STEP]))]
POLES = (2 * np.arange(BINS) + 1 - BINS) / BINS


def recording(key, f, settings=None):
    # Cut times from four local odd words on fresh launches. Calibration frozen.
    local = json.loads(local_gain.OUT.read_bytes())["fields"][str(f)]["four_rows"]
    odd, _, _ = list(local_gain.monitor(key, f))[2]
    questions = np.array([odd[w] for w in local_gain.READ])
    # A different terminal instrument. A complete six-return history is a trial.
    responses = json.loads(return_limit.OUT.read_bytes())["fields"][str(f)]["horizons"][
        "256"
    ]
    gate = np.array(responses["six_by_pilot"])[:, 1]
    # Born frequencies of the final sign on any two-mode input.
    sign = np.einsum("k,kij->ij", np.r_[gate[0], gate[1:] - gate[0]], r.PAULI)
    effect = r.Q @ sign @ r.Q.T
    raw = r.Q[:, 0]
    inputs = []
    if settings is None:
        settings = [c.t.ANCHOR + s * c.DIRECTION for s in SHIFTS]
    for point in settings:
        x = c.t.prepare(point)
        bits = np.trace(questions @ x, axis1=-2, axis2=-1).real
        coords = np.linalg.solve(local, bits)
        inputs.append([*bits, *coords, np.trace(effect @ x).real, (raw @ x @ raw).real])
    return np.array(inputs)


def plan(records):
    # The common start time drops out. A positive lag costs two writes per sweep.
    coord = records[:, 4:8]
    require(abs(coord[:, 1:3]) < 1e-4, "axial comparison only")
    settings = N * (coord[:, 0, None] - coord[:, 3, None] * POLES)
    at = np.rint(settings).astype(int)
    require(abs(settings - at) < 0.25, "integer calibration")
    return at


def stopped(response, counts):
    diffs = counts[1:] - counts[:1]
    n = abs(diffs)
    if np.min(n) < 2 or np.max(n) >= len(response) - 1:
        raise ValueError("need a timelike lag with room for neighbours")
    out = guide.smooth(response, n)
    # The reference can be later. Use the opposite order on those comparisons.
    return np.where(diffs > 0, out, out.conj())


def combine(raw, weights):
    # Independent trigger tapes for the two ends, including timeouts.
    x = np.asarray(weights)
    return np.pi * N**2 * x[0] * x[1:] * raw.mean(axis=1)


def compare(values):
    pairs = values.real.reshape(-1, 2)
    obs = c.compare(pairs[:3])
    s0, s1 = pairs[:2].sum(axis=1)
    delta = pairs[0, 0] - pairs[0, 1]
    pred = (s0 + 21 * (s1 - s0) + 8 * delta) / 2
    obs["seventh"] = pairs[-1, 0]
    obs["seventh_prediction"] = pred
    obs["seventh_relative_error"] = abs(pairs[-1, 0] / pred - 1)
    obs["maximum_imaginary"] = np.max(abs(values.imag))
    return obs


def directions(order):
    cosine, weights = np.polynomial.legendre.leggauss(order)
    phi = np.arange(2 * order) * np.pi / order
    latitude = np.sqrt(1 - cosine**2)
    normals = np.stack(
        [
            np.outer(latitude, np.cos(phi)),
            np.outer(latitude, np.sin(phi)),
            np.outer(cosine, np.ones_like(phi)),
        ],
        axis=-1,
    )
    return normals.reshape(-1, 3), np.repeat(weights, 2 * order) / (4 * order)


def mixed_lag(response, lag):
    # Delays can fall between sweep boundaries. Randomize to adjacent stops.
    base = np.floor(abs(lag)).astype(int)
    if base.min() < 3 or base.max() + 2 >= len(response):
        raise ValueError("outside measured time window")
    fraction = abs(lag) - base
    y = (1 - fraction) * guide.smooth(response, base) + fraction * guide.smooth(
        response, base + 1
    )
    return np.where(lag < 0, y.conj(), y)


def sky_read(first, second, response, order=16, n=2048, reverse=False):
    normal, weights = directions(order)

    def cut(report, orientation):
        return report[4] - orientation * (normal @ report[5:8])

    lag = n * (cut(second, -1 if reverse else 1) - cut(first, 1))
    comparison = mixed_lag(response, lag)
    return np.pi * n * n * 4 * first[8] * second[8] * (weights @ comparison)


def ten(key, f, response):
    ref = c.t.ANCHOR
    probes = [ref + sign * c.t.STEP * u for u in c.t.probes() for sign in (1, -1)]
    tips = [np.array([m, 0.05, 0, 0]) for m in (0.4, 0.6)]
    data = recording(key, f, [ref, *probes, *tips])
    readings = np.array([sky_read(data[0], b, response) for b in data[1:21]]).reshape(
        10, 2
    )
    g, grad, k, e = c.t.invert(readings.real)
    require(abs(g - 4 * c.t.ap.ETA) < 0.001, "inferred interval form")
    require(abs(k - 1) < 0.001 and e < 0.001, "centred comparison")
    # Two displaced centres. The second instrument loses the angular convention.
    a, b = data[-2:]
    good = sky_read(a, b, response)
    bad = sky_read(a, b, response, reverse=True)
    require(abs(good.real + 6) < 0.003 and abs(bad.real + 8) < 0.003, "matched origin")
    return dict(
        pairs=readings.real,
        max_imaginary=np.max(abs(readings.imag)),
        metric=g,
        log_slope=grad,
        coefficient=k,
        held_slope_error=e,
        displaced_common=good.real,
        displaced_reversed=bad.real,
    )


def panel(key, f, signals):
    rec = recording(key, f)
    times = plan(rec)
    readings = stopped(guide.ordered(signals), times)
    weight = 2 * rec[:, 8]
    main = combine(readings, weight)
    ctrl = combine(readings, 2 * rec[:, 9])
    ungated = combine(readings, np.ones(len(rec)))
    wrong = combine(stopped(guide.read(signals)[:, 0] ** 2, times), weight)
    # Held analytic model. No division by separation in the guide detector.
    forecast = -0.5 * (0.5 + SHIFTS[1:]) / (0.75 * SHIFTS[1:] ** 2)
    residual = np.max(abs(main / forecast - 1))
    result = compare(main)
    require(residual < 0.00055, "held centred kernel")
    require(abs(result["inferred_slope"] - 2) < 0.003, "slope")
    require(abs(compare(ctrl)["inferred_slope"] - 3) < 0.005, "early read")
    require(abs(compare(ungated)["inferred_slope"]) < 1e-8, "no gating")
    return dict(
        initial_comparisons=rec,
        ten_probes=ten(key, f, guide.ordered(signals)),
        minmax_lags=np.column_stack(
            (
                np.min(abs(times[1:] - times[0]), axis=1),
                np.max(abs(times[1:] - times[0]), axis=1),
            )
        ),
        max_lag_rounding=float(
            np.max(abs(times - N * (rec[:, 4, None] - rec[:, 7, None] * POLES)))
        ),
        response=main.real,
        analytic_check=forecast,
        maximum_relative_error=residual,
        central=result,
        immediate=compare(ctrl),
        flat_gain=compare(ungated),
        two_even_at_first_pair=guide.real_array(wrong[:2]),
        independent_clock_calibration=None,
    )


def report():
    key, homes = r.v.find(r.md.GROUP)
    signals = guide.tapes(guide.HORIZON)

    def clean(obj):
        if isinstance(obj, dict):
            return {k: clean(v) for k, v in obj.items()}
        if isinstance(obj, (tuple, list, np.ndarray)):
            return [clean(x) for x in obj]
        if isinstance(obj, (np.floating, float)):
            return round(float(obj), 14)
        if isinstance(obj, np.integer):
            return int(obj)
        return obj

    return clean(
        dict(
            group=r.md.GROUP,
            homes=homes.tolist(),
            manifest_sha256=r.v.o.ci.g.PIN,
            input_sha256={
                src.name: sha256(src.read_bytes()).hexdigest()
                for src in (return_limit.OUT, local_gain.OUT, guide.OUT)
            },
            time_conversion=N,
            latitude_bins=BINS,
            shifts=SHIFTS.tolist(),
            input_order=[
                "0",
                "70",
                "350",
                "770",
                "m",
                "x",
                "y",
                "z",
                "capped_odd",
                "initial_odd",
            ],
            fields={str(f): panel(key, f, signals) for f in r.v.FIELDS},
        )
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
