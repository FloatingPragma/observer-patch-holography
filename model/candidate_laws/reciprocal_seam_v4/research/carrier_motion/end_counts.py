"""Independent finite count follow-up on the same five-holder registration.

Count histograms are drawn directly. No large sphere or list of all launches
is needed. The longer history here improves precision over the minimum span.
"""

import argparse
import json
from hashlib import sha256
from math import asin, log, sqrt

import numpy as np
from scipy.linalg import schur

from . import end_history as reader
from . import end_records as trial
from . import survey

VISITS = 24
COPIES = 2**21
SEEDS = {152: 6441, 153: 6442}
FUTURE = 137
TESTS = 1024
RISK = 0.01
TRIALS = 2**18
RAW = reader.HERE / "end_sample.json"


def draw(p, rng):
    return np.stack([rng.multinomial(COPIES, row / row.sum()) for row in p])


def counts(home):
    rng = np.random.default_rng(SEEDS[home])
    sector, _, u = trial.apparatus()
    p = trial.selections(sector, home)
    out = {}
    for tag, n in trial.NAMES[home].items():
        a, b = trial.rates_for(
            np.linalg.matrix_power(u, n) @ sector.launch(), u, p, VISITS
        )
        out[tag] = np.r_[draw(a, rng).ravel(), draw(b, rng).ravel()]
    return out


def sample():
    return {
        "scope": "Local outcome histograms in end_records order, with 25 stops. Every setting contains the same number of trials.",
        "source": trial.source(),
        "seeds": SEEDS,
        "copies_per_setting": COPIES,
        "visits": VISITS,
        "counts": {
            home: {tag: row.tolist() for tag, row in counts(home).items()}
            for home in SEEDS
        },
    }


def read():
    data = json.loads(RAW.read_bytes())
    if (
        data["source"] != trial.source()
        or data["visits"] != VISITS
        or data["copies_per_setting"] != COPIES
    ):
        raise ValueError("Wrong sample")
    out = {}
    for home in SEEDS:
        rows = {}
        for tag, raw in data["counts"][str(home)].items():
            v = np.array(raw, dtype=np.int64)
            k = 3 * (VISITS + 1)
            if (
                v.shape != (k + 9 * VISITS * (VISITS + 1) // 2,)
                or (v < 0).any()
                or (v[:k].reshape(-1, 3).sum(axis=1) != COPIES).any()
                or (v[k:].reshape(-1, 9).sum(axis=1) != COPIES).any()
            ):
                raise ValueError("Missing outcomes")
            rows[int(tag)] = v
        out[home] = rows
    return out


def radii(scores):
    # One draw selects exactly one outcome of a setting. Dependence
    # between answers of that setting is included in its score range.
    y = scores.reshape((-1, scores.shape[-1]))
    k = 3 * (VISITS + 1)
    width = np.hstack(
        [
            np.ptp(y[:, :k].reshape(len(y), -1, 3), axis=2),
            np.ptp(y[:, k:].reshape(len(y), -1, 9), axis=2),
        ]
    )
    return (
        np.linalg.norm(width, axis=1) * sqrt(log(2 * TESTS / RISK) / (2 * COPIES))
        + 1e-8
    ).reshape(scores.shape[:-1])


def measured(home, rows, pilot):
    a = reader.analysis(
        trial.registration.GUIDE.index(home), reader.after(reader.layers(), 4), VISITS
    )
    dual = np.linalg.pinv(a)
    if abs(dual @ a - np.eye(400)).max() > 1e-12:
        raise ValueError("Unresolved response")
    x = survey.recover(pilot, home)[0][np.array(reader.PAIRS)]
    times = list(rows)
    rates = np.array(list(rows.values())).T / COPIES
    j = dual[:20]
    point = x.reshape(20, 6).T @ j
    distance = (np.linalg.norm(x[:, 0] - x[:, 1], axis=1) ** 2) @ j
    held = reader.joint(dual, reader.after(reader.layers(), FUTURE))
    # These two lines are fixed by the independent ideal clock pilot.
    # Do not select them anew by comparing noisy launch weights.
    U = reader.after(reader.layers(), 4)
    t, v = schur(U, output="complex")
    z = np.diag(t)
    phase = np.angle(z)
    i, k = [np.argmin(abs(phase - y)) for y in [-1.50763522, -2.39304788]]
    beat = reader.matrix_element(dual, v[:, i], v[:, k])
    phases = beat @ rates
    size = np.hypot(*radii(np.stack([beat.real, beat.imag])))
    if size >= min(abs(phases)):
        raise ValueError("Unresolved phase")
    marks = {}
    circles = np.arange(reader.HORIZON + 1) * np.angle(z[i] / z[k])
    width = 2 * asin(size / min(abs(phases)))
    for m, f in zip(times, phases, strict=True):
        ids = np.flatnonzero(
            abs(np.angle(f / phases[times.index(0)] * np.exp(-1j * circles))) <= width
        )
        if len(ids) != 1:
            raise ValueError("Ambiguous clock assignment")
        marks[m] = int(ids[0])
    perm = np.argsort(list(marks.values()))
    y = (point @ rates).T[perm].reshape(-1, 2, 3)
    displacements = np.diff(y, axis=0)
    observed = np.linalg.svd(displacements.transpose(1, 0, 2), compute_uv=False)[:, -1]
    delta = radii(point).reshape(2, 3)
    # Bound all six unordered epoch differences before ordering by phase.
    # Independent histograms give two sums of squared score ranges per
    # difference. Consecutive differences themselves need not be independent.
    direct = sqrt(2) * delta + 1e-8
    lower = observed - sqrt(3) * np.linalg.norm(direct, axis=1)
    velocity = displacements / np.diff(sorted(marks.values()))[:, None, None]
    return {
        "home": home,
        "trials_per_setting": COPIES,
        "count_digest_le_i64": sha256(
            np.array(list(rows.values()), dtype="<i8").tobytes()
        ).hexdigest(),
        "epochs": marks,
        "beat_error_angle": width,
        "position": y.tolist(),
        "position_radius": delta.tolist(),
        "direct_difference_radius": direct.tolist(),
        "interval_subtraction_lower": (
            observed - 2 * sqrt(3) * np.linalg.norm(delta, axis=1)
        ).tolist(),
        "velocity": velocity.tolist(),
        "observed_motion_smin": observed.tolist(),
        "simultaneous_motion_lower": lower.tolist(),
        "mean_square_separation": (distance @ rates)[perm].tolist(),
        "separation_bound": float(radii(distance)),
        "forecast": (held @ rates[:, times.index(0)]).tolist(),
        "forecast_radius": radii(held).tolist(),
    }


def verify(panels, pilot):
    from . import end_path

    # New independent samples for the twenty outcomes after write 137,
    # outside every training window. Then monitor all three stops.
    rng = np.random.default_rng(6443)
    s, order, _ = trial.apparatus()
    held = rng.multinomial(TRIALS, abs(s.evolve(FUTURE)[order]) ** 2)
    allowance = sqrt(log(2 * TESTS / RISK) / (2 * TRIALS))
    worst = 0
    for panel in panels:
        err = abs(held / TRIALS - panel["forecast"])
        worst = max(
            worst, float((err / (allowance + np.array(panel["forecast_radius"]))).max())
        )
        assert panel["epochs"] == trial.NAMES[panel["home"]]
    a, b = panels
    turn = survey.exchange(pilot, 152, 153)
    shift = survey.recover(pilot, 153)[0][0] - survey.recover(pilot, 152)[0][0] @ turn
    # Transform the componentwise bounds along with the coordinates.
    radius = np.array(a["position_radius"]) @ abs(turn) + b["position_radius"]
    position = np.array(a["position"]) @ turn + shift - b["position"]
    vel = np.array(a["velocity"]) @ turn - b["velocity"]
    diff_bound = (
        np.array(a["direct_difference_radius"]) @ abs(turn)
        + b["direct_difference_radius"]
    )
    law, _ = end_path.independent()
    monitored = rng.multinomial(TRIALS, law.ravel()).reshape(law.shape)
    ids = end_path.word(end_path.TARGET)
    index = tuple(ids[1:])
    return {
        "reserved_counts": held.tolist(),
        "reserved_radius": allowance,
        "max_forecast_fraction_of_joint_bound": worst,
        "max_position_fraction_of_joint_bound": float((abs(position) / radius).max()),
        "max_velocity_fraction_of_joint_bound": float(
            (abs(vel) * np.array([1, 2, 1])[:, None, None] / diff_bound).max()
        ),
        "AE_BA_CB_DC_count": int(monitored[index]),
        "AE_BA_CB_DC_probability": float(law[index]),
    }


def make():
    # Both end readers: 4 epochs x (6 positions, 1 separation, 2 clock
    # quadratures), 6 pairs x 6 coordinate differences and 20 forecasts.
    # The independent check adds 20 placements and one monitored path.
    assert 2 * (4 * 9 + 6 * 6 + 20) + 21 <= TESTS
    pilot = survey.read()
    raw = read()
    panels = [measured(home, data, pilot) for home, data in raw.items()]
    return {
        "scope": "Synthetic multinomial counts, separate copies for every setting. The measured pilot and the machine response are held fixed. The two clock modes are selected on the independent calibration.",
        "source": trial.source(),
        "local_sample_sha256": trial.registration.digest(RAW),
        "visits": VISITS,
        "future_write": FUTURE,
        "seeds": [*SEEDS.values(), 6443],
        "reserved_trials": TRIALS,
        "local_trials": COPIES * 8 * ((VISITS + 1) * (VISITS + 2) // 2),
        "simultaneous_confidence": 1 - RISK,
        "test_cap": TESTS,
        "homes": panels,
        "verification": verify(panels, pilot),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sample", action="store_true")
    if parser.parse_args().sample:
        print(json.dumps(sample(), separators=(",", ":"), allow_nan=False))
    else:
        print(json.dumps(make(), indent=1, allow_nan=False))
