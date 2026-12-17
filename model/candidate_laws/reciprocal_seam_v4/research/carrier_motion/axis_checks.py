"""Open the sealed preparations after forecasting. Run the layer generators.

Generate direct terminal readings by forward propagation, independently of
the split-gate detector used for prediction. Retain time order and the
post-measurement disturbance at each of the five visits.
"""

import json
from functools import cache
from math import log, sqrt

import numpy as np

from . import axis_bulk as b
from . import axis_future as f
from . import axis_tapes as t
from . import axis_words as w
from . import rim_budget as rb


def terminal():
    _, _, a, seats = w.apparatus()
    charge = (seats == 1).astype(float)
    u = t.native()
    effects = []
    for mark in range(max(b.REVEAL) + 1):
        if mark in b.REVEAL:
            effects.append(np.einsum("ri,rj,rh->hij", a.conj(), a, charge))
        a = u[mark % 3] @ a
    return np.array(effects)


def arrivals(launch):
    """Full 140-row propagation up to the last detector, in path order."""
    _, _, start, seats = w.apparatus()
    # Factor the positive preparation. Each column is a weighted source.
    q, u = np.linalg.eigh(launch)
    assert q.min() >= -1e-14
    a = start @ (u[:, q > 1e-14] * np.sqrt(q[q > 1e-14]))
    gate = t.native_period()
    for _ in range(19):
        a = gate @ a
    charge = (seats == 1).T
    a = a[None]
    for _ in range(4):
        a = (a[:, None] * charge[None, :, :, None]).reshape(-1, 140, a.shape[-1])
        a = gate @ a
    rates = (np.sum(abs(a) ** 2, axis=-1) @ charge.T).ravel()
    assert abs(rates.sum() - 1) < 1e-12
    return rates


def after_words(launch, home):
    _, _, start, labels = w.apparatus()
    r = start @ launch @ start.T
    mask = labels[:, home, None] == labels[None, :, home]
    for mark in range(1, 58):
        u = t.native()[(mark - 1) % 3]
        r = u @ r @ u.conj().T
        if mark % 9 == 0:
            r *= mask
    return r.diagonal().real @ (labels == 1)


def five(home, target):
    """Two positive preparations indistinguishable at the first five marks.

    This numerical control maximizes projection onto the invisible directions
    for the chosen reading in the Hilbert-Schmidt metric.
    """
    six = t.responses(home)
    prefix = six.reshape(243, 3, 20, 20).sum(1)

    def hs(x):
        y = w.coordinates(x)
        y[..., 20:] *= sqrt(2)
        return y

    z = hs(prefix)
    residue = target - np.einsum(
        "a,aij->ij", np.linalg.lstsq(z.T, hs(target), rcond=1e-11)[0], prefix
    )
    residue = (residue + residue.conj().T) / 2
    residue -= np.eye(20) * residue.trace() / 20
    d = 0.045 * residue / np.linalg.norm(residue, 2)
    assert np.linalg.eigvalsh(np.eye(20) / 20 - d).min() > 0.00499
    assert np.linalg.eigvalsh(np.eye(20) / 20 + d).min() > 0.00499
    return {
        "first_five_tv": float(abs(b.mean(prefix, d)).sum()),
        "all_six_tv": float(abs(b.mean(six, d)).sum()),
        "later_difference": float(b.mean(target, 2 * d)),
    }


def confidence(trials):
    # Union bound over both homes and eight preparations. Each draw
    # changes the L2 error by at most sqrt(2)/n.
    delta = (1 + sqrt(log(16 / 0.001))) / sqrt(trials)
    return sqrt(10) * (8e-6 + 9000 * delta)


def check():
    data = json.loads(b.INPUT.read_bytes())
    report, tables = b.compare(data)
    future = json.loads((w.HERE / "axis_future.json").read_bytes())
    assert future["source"] == report["source"]
    assert future["input_sha256"] == w.registration.digest(b.INPUT)
    stops = terminal()
    effects = f.path_effects()
    points = np.array(report["panels"][0]["ruler"]["points"])
    simplex, unit = f.bins(points)
    hulls, scale = f.spatial_bins(points)
    choice = effects[simplex > 0].sum(axis=0)
    arms = t.launches()
    err = {}

    def compare(name, predicted, observed):
        e = np.max(abs(np.asarray(predicted) - observed))
        err[name] = float(max(err.get(name, 0), e))

    controls = {}
    resolved = []
    for key, prep in arms.items():
        p = b.mean(stops, prep)
        direct = arrivals(prep)
        resolved.append(p)
        for team, home in enumerate(w.HOMES):
            tab = tables[team][key]
            row = report["panels"][team]["predictions"][key]
            fut = future["panels"][team]["forecasts"][key]
            compare("unmonitored_site", row["unmonitored"], p)
            compare("sampled_site", row["sampled_unmonitored"], p)
            compare(
                "early_intervention",
                fut["after_six_local_measurements"],
                after_words(prep, home),
            )
            compare("path_tv", np.sum(abs(b.mean(effects, tab) - direct)) / 2, 0)
            compare(
                "site_marginal",
                fut["site_marginals"],
                np.stack([np.bincount(i, direct, minlength=7) for i in f.paths().T]),
            )
            compare(
                "simplex_distribution",
                fut["volume_distribution"],
                np.bincount(simplex, direct),
            )
            compare(
                "spatial_distribution",
                fut["spatial_distribution"],
                np.bincount(hulls, direct),
            )
            compare("mean_space_time", fut["mean_volume"], unit * (simplex @ direct))
            compare("mean_space", fut["mean_spatial_volume"], scale * (hulls @ direct))
            sample = (
                np.asarray(data["panels"][team]["local_words"][key]["counts"])
                / data["word_trials"]
            )
            # Re-use the same rounded inverse on empirical frequencies.
            estimate = b.decode(decoders()[team], sample)
            compare(
                "sampled_path_tv",
                np.sum(abs(b.mean(effects, estimate) - direct)) / 2,
                0,
            )
            if key.startswith(("ash", "oak")):
                sign = 1 if key.startswith("ash") else -1
                compare("current", row["current34"], sign)
                compare("sampled_current", row["sampled_current34"], sign)
                compare("exchange", row["ordered_exchange"], 6)
            if key in ("larch", "beech", "elm"):
                d = rb.launches()[
                    {"larch": "blank", "beech": "plus_F", "elm": "matched_control"}[key]
                ]
                _, _, joint = rb.observe(d)
                compare(
                    "neutral_joint", row["compared_letters"], joint / (1024 * rb.DEN)
                )
        controls[key] = {
            "noncoplanar": float(direct[hulls > 0].sum()),
            "mean_spatial_volume": float(scale * (hulls @ direct)),
            "nonzero_simplex": float(direct[simplex > 0].sum()),
            "mean_spacetime_volume": float(unit * (simplex @ direct)),
        }
    for j, indices in enumerate(report["resolved_holders_one_based"]):
        rows = np.array(resolved)[:, j]
        assert np.array_equal(np.flatnonzero(rows.max(0) > 1e-12) + 1, indices)
        assert np.min(rows[:, np.array(indices) - 1]) > 0.03
    return {
        "source": report["source"],
        "bulk_sha256": w.registration.digest(w.HERE / "axis_bulk.json"),
        "future_sha256": w.registration.digest(w.HERE / "axis_future.json"),
        "scope": "Fresh simulated, matched releases. All 16807 ordered five-event histories for each of eight launches, checked against two receivers. Five-letter controls are numerical.",
        "forward": controls,
        "max_error": err,
        "uniform_event_bound_at_999_per_1000": confidence(data["word_trials"]),
        "prefix_controls": [
            {
                "observer": report["panels"][i]["observer"],
                "position_1_at_57": five(h, stops[-5, 0]),
                "nonzero_simplex": five(h, choice),
            }
            for i, h in enumerate(w.HOMES)
        ],
    }


@cache
def decoders():
    step = w.constrained_step()
    return [w.inverse_estimate(w.effects(step, h)) for h in w.HOMES]


if __name__ == "__main__":
    print(json.dumps(check(), indent=1, allow_nan=False))
