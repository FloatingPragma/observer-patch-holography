"""Decode a local material chart and tracks from the two independent surface readers."""

import json
from math import log, sqrt

import numpy as np

from .field_positions import frame
from .registration import HERE, digest

LABELS = "GABCDEHJKLF"
BASIS = {"P": [0, 1, 2, 7], "Q": [6, 5, 4, 10]}
C = 1 / sqrt(5)
FAILURE = 0.0005


def read(name):
    return json.loads((HERE / f"{name}.json").read_bytes())


def prefix(edges):
    n = len(edges) + 1
    path = np.zeros((n, n - 1), dtype=int)
    done = {0}
    for k, (a, b, *_) in enumerate(edges):
        if a not in done or b in done or not 0 < b < n:
            raise ValueError("Need the ten outward links in rooted order")
        path[b] = path[a]
        path[b, k] = -1
        done.add(b)
    return path


def forecast(path, pilot):
    # Outgoing fields are sums of reverse pilot increments by reciprocity.
    predicted = path @ np.cumsum(pilot, axis=0).T
    radius = (1 + abs(path).sum(axis=1)[:, None] * np.arange(1, 4)) / 2
    return predicted, radius


def lookup(code, observation):
    """Use one signed third-write bin. Refuse a missing or ambiguous event."""
    lo, hi = np.array(code["bins"]).T
    ix = np.flatnonzero((lo <= observation) & (observation <= hi))
    if len(ix) != 1:
        raise ValueError("No unique registered placement for this field report")
    return int(ix[0])


def locate(code, observation):
    i = lookup(code, observation)
    return {
        "label": LABELS[i],
        "home": code["guide"][i],
        "position": code["positions"][i],
    }


def directions(raw, sign):
    r = np.array(raw, dtype=np.int64)
    n = r[:, :, 1:].sum(axis=2)
    if n.min() <= 0:
        raise ValueError("Missing polarization comparison")
    value = sign * (r[:, :, 1] - r[:, :, 2]) / n
    eps = np.sqrt(2 * log(2 * 240 / FAILURE) / n) + 1e-10
    alphabet = np.array([-1, -C, C, 1])
    residual = abs(value[:, :, None] - alphabet)
    if not np.all((residual <= eps[:, :, None]).sum(axis=2) == 1):
        raise ValueError("Polarization calibration failed")
    return (
        alphabet[np.argmin(residual, axis=2)],
        float(eps.max()),
        float(residual.min(axis=2).max()),
    )


def distances(x):
    return ((x[:, None, :] - x[None, :, :]) ** 2).sum(axis=2)


def calibrate(name, guide, edges, record):
    """Only tree incidence, reverse pilots and trits enter the charts."""
    path = prefix(edges)
    F, r = forecast(path, record["pilot"])
    bins = np.stack([np.ceil(F - r), np.floor(F + r)], axis=-1).astype(int)
    slope, err, dev = directions(record["trits"], 1 if name == "P" else -1)
    raw = -path @ slope / 2
    D = distances(raw)
    x = frame(D, BASIS[name])
    width = []
    for i in range(3):
        k = F[:, i].argsort()
        width.append(int(np.min(bins[k[1:], i, 0] - bins[k[:-1], i, 1])))
    if width[2] <= 0:
        raise ValueError("Third-write intervals overlap")
    return {
        "guide": guide,
        "bins": bins[:, 2].tolist(),
        "min_bin_gaps": width,
        "positions": x.tolist(),
        "basis": BASIS[name],
        "directions": slope.tolist(),
        "polarization_error": err,
        "max_deviation": dev,
    }


def secant(x, y, t, u, radius=0):
    """Cartesian and norm intervals for two matched readings in ONE frame."""
    lo, hi = u[0] - t[1], u[1] - t[0]
    if not (t[0] <= t[1] and u[0] <= u[1] and lo > 0):
        raise ValueError("Two ordered clock intervals are required")
    delta = np.array(y) - x
    v = np.array(
        [(delta + sign * 2 * radius) / t for sign in (-1, 1) for t in (lo, hi)]
    )
    speed = np.linalg.norm(delta)
    return {
        "duration": [lo, hi],
        "speed": [max(0, speed - 2 * radius) / hi, (speed + 2 * radius) / lo],
        "velocity": np.stack((v.min(axis=0), v.max(axis=0)), axis=1).tolist(),
    }


def track(code, observations, times):
    """Use only for matched, monitored records from one registered release."""
    if len(observations) != len(times) or len(times) < 2:
        raise ValueError("Match each reading to a local clock interval")
    events = [locate(code, b) for b in observations]
    intervals = [
        secant(a["position"], b["position"], t, u)
        for a, b, t, u in zip(
            events[:-1], events[1:], times[:-1], times[1:], strict=True
        )
    ]
    return {"events": events, "intervals": intervals}


def summarize(name, a, times):
    rec = a["panels"][name]
    code = calibrate(name, a["guide"], a["edges"], rec)
    count = np.zeros((11, 11), dtype=int)
    for i, row in enumerate(rec["trials"]):
        for b, n in row:
            count[i, lookup(code, b)] += n
    assert (count.sum(axis=1) == a["shots"]).all()
    # Open the sealed sharp-source checks only after decoding.
    F, r = forecast(prefix(a["edges"]), rec["pilot"])
    assert np.all(abs(F - rec["held"]) <= r)
    assert [lookup(code, z[2]) for z in rec["held"]] == list(range(11))
    x = np.array(code["positions"])
    p = count / a["shots"]
    eps = sqrt(log(2 * (242 + 66) / FAILURE) / (2 * a["shots"])) + 1e-10
    delta = eps * np.linalg.norm(np.ptp(x, axis=0))
    means = p @ x
    lower = np.linalg.svd(means[1:] - x[0], compute_uv=False)[-1] - sqrt(10) * delta
    assert lower > 0
    seq = [
        secant(means[i], means[i + 1], times[i], times[i + 1], delta) for i in range(10)
    ]
    return {
        **code,
        "max_pilot_residual": int(abs(F - rec["held"]).max()),
        "probabilities": p.tolist(),
        "times": times,
        "means": means.tolist(),
        "eps": eps,
        "mean_radius": delta,
        "displacement_lower": lower,
        "secants": seq,
    }


def agreement(p, q):
    x, y = map(np.array, [p["positions"], q["positions"]])
    i, *j = BASIS["P"]
    W = np.linalg.solve(x[j] - x[i], y[j] - y[i])
    b = y[i] - x[i] @ W
    np.testing.assert_allclose(W @ W.T, np.eye(3), atol=1e-12, rtol=0)
    residual = np.linalg.norm(x @ W + b - y, axis=1)
    assert residual.max() < 1e-12
    m = np.array(p["means"]) @ W + b
    mis = np.linalg.norm(m - q["means"], axis=1)
    assert mis.max() < p["mean_radius"] + q["mean_radius"]
    assert (
        np.max(abs(np.array(p["probabilities"]) - q["probabilities"]))
        < p["eps"] + q["eps"]
    )
    aligned = [
        secant(m[i], m[i + 1], p["times"][i], p["times"][i + 1], p["mean_radius"])
        for i in range(10)
    ]
    for r, s in zip(aligned, q["secants"], strict=True):
        for key in ("velocity", "speed", "duration"):
            a, d = np.array(r[key]), np.array(s[key])
            assert np.all(
                np.maximum(a[..., 0], d[..., 0]) <= np.minimum(a[..., 1], d[..., 1])
            )
    return {
        "orthogonal": W.tolist(),
        "translation": b.tolist(),
        "max_position": float(residual.max()),
        "max_mean": float(mis.max()),
        "P_in_Q": aligned,
    }


def geometry(a, p, q):
    path = prefix(a["edges"])
    x = -path @ np.array(p["directions"]) / 2
    y = -path @ np.array(q["directions"]) / 2
    s = np.array([0, 1, 2, 3, 4, 5, 6, 1, 2, 4, 5])
    z = np.r_[np.zeros(7), np.ones(4)]
    h = s % 2 + (2 * (s % 2) - 1) * z * (1 + sqrt(5)) / 2
    u = sqrt((1 + C) / 2)
    v = sqrt((1 - C) / 2)
    X = np.column_stack([s * u, h * v, z * v])
    for obs in (x, y, p["positions"], q["positions"]):
        np.testing.assert_allclose(
            distances(np.array(obs)), distances(X), atol=1e-12, rtol=0
        )
    # Shared raw launch basis. Averaging the two signs erases the branch height.
    flat = (x + y) / 2
    np.testing.assert_allclose(distances(flat), distances(X[:, :2]), atol=1e-12)
    assert np.linalg.matrix_rank(flat, tol=1e-11) == 2
    assert np.linalg.matrix_rank(x, tol=1e-11) == 3
    # The supplied port indices are used only in this audit.
    from .flight import spectrum

    T = spectrum()
    G = np.einsum("pij,qji->pq", T, T - T.conj()).real
    np.testing.assert_allclose(G @ G, 4 * G, atol=1e-12)
    for k, panel, sign in [(2, p, 1), (3, q, -1)]:
        np.testing.assert_allclose(
            G[[r[k] for r in a["edges"]]],
            sign * np.array(panel["directions"]),
            atol=1e-12,
        )
    return {
        "canonical": X.tolist(),
        "ranges": np.sqrt(distances(X)).tolist(),
        "height": v,
        "normal_lost_on_average": float(np.max(abs(distances(x) - distances(flat)))),
        "tetrahedron": abs(float(np.linalg.det(X[[2, 1, 7]]))) / 6,
    }


def history(a, panels, times):
    obs = read("rail_tags")
    assert obs["signals_sha256"] == digest(HERE / "rail_signals.json")
    path = prefix(a["edges"]).tolist()
    n = obs["shots"]
    report = []
    # 11 terminal frequencies, 1 joint event and 1 tag per protocol.
    err = sqrt(log(2 * 13 * len(obs["trials"]) / FAILURE) / (2 * n)) + 1e-10
    for trial in obs["trials"]:
        start = a["guide"].index(trial["launch"])
        bins = np.zeros(11, dtype=int)
        tracked = success = 0
        for records, sightings, P, Q, good, bad in trial["rows"]:
            left = [path.index(v) for v in records] + [lookup(panels["P"], P)]
            right = [a["guide"].index(t) for t in sightings] + [lookup(panels["Q"], Q)]
            assert left == right and len(left) == (3 if trial["marked"] else 1)
            bins[left[-1]] += good + bad
            success += good
            if [start, *left] == [0, 2, 1, 7]:
                tracked += good + bad
        assert bins.sum() == n
        assert success == (0 if trial["flip"] else n)
        report.append(
            {
                **{k: v for k, v in trial.items() if k != "rows"},
                "counts": bins.tolist(),
                "matched": success,
                "GBAJ": tracked,
            }
        )

    def select(mark):
        return next(
            row
            for row in report
            if row["launch"] == a["guide"][0]
            and row["tag"] == "1"
            and row["marked"] == mark
        )

    monitored = select(True)
    control = select(False)
    diff = (control["counts"][7] - monitored["counts"][7]) / n
    assert diff > 2 * err
    for row in report:
        if row["launch"] == a["guide"][0] and not row["marked"]:
            for h in panels.values():
                assert (
                    max(abs(np.array(row["counts"]) / n - h["probabilities"][3]))
                    < err + h["eps"]
                )
    chosen = [0, 2, 1, 7]
    X = np.array(panels["P"]["positions"])[chosen]
    v = np.diff(X, axis=0)
    spans = [secant(X[i], X[i + 1], times[i], times[i + 1]) for i in range(3)]
    det = abs(float(np.linalg.det(v)))
    assert det > 0.47
    # An operational bound even if the internal transport is unknown.
    # Assume one calibrated, trace-preserving tag channel per apparatus
    # and launch, with no postselection. Include location flags in the environment.
    probes = [r for r in report if not r["flip"]]
    assert len(probes) == 20 and all(t["matched"] == n for t in probes)
    for start in (0, 7):
        for setting in (False, True):
            assert {
                r["tag"]
                for r in probes
                if r["launch"] == a["guide"][start] and r["marked"] == setting
            } == {"1", "2", "3", "12+", "23i"}
    eps = log(len(probes) / FAILURE) / n + 1e-10
    p2 = next(
        r["GBAJ"] / n
        for r in probes
        if r["tag"] == "2" and r["marked"] and r["launch"] == a["guide"][0]
    )
    assert p2 - err - eps > 35 * eps
    plow = (sqrt(p2 - err - eps) - sqrt(35 * eps)) ** 2
    return {
        "shots": n,
        "trials": report,
        "error": err,
        "identity_bound": {
            "calibrated_failure": eps,
            "any_pure_failure": 35 * eps,
            "reference_distance": sqrt(35 * eps) + 1 - sqrt(1 - eps),
            "GBAJ_frequency_2": p2,
            "GBAJ_any_probability_lower": plow,
            "GBAJ_any_failure_upper": 35 * eps / plow,
        },
        "GBAJ_count": monitored["GBAJ"],
        "GBAJ_probability": monitored["GBAJ"] / n,
        "GBAJ_steps_in_P": v.tolist(),
        "parallelotope": det,
        "GBAJ_conditional_on_clock_transfer": spans,
        "J_drop_with_monitor": diff,
    }


def make():
    a = read("rail_signals")
    clock = read("rail_clock")
    assert clock["inputs"]["rail_signals.json"] == digest(HERE / "rail_signals.json")
    assert a["guide"] == clock["source"]["guide"]
    panels = {
        key: summarize(key, a, clock["panels"][key]["times"]) for key in ("P", "Q")
    }
    p, q = panels.values()
    return {
        "scope": "2a to 2b. Prepared single charge, eleven registered positions. Polarization ruler and selected modular clock. Marked dates conditional on trigger transfer.",
        "source": {k: a[k] for k in ("run", "release", "seed", "manifest_sha256")},
        "inputs": {
            f: digest(HERE / f)
            for f in ("rail_signals.json", "rail_tags.json", "rail_clock.json")
        },
        "labels": LABELS,
        "guide": a["guide"],
        "panels": panels,
        "alignment": agreement(p, q),
        "survey": geometry(a, p, q),
        "clock": clock["consensus"],
        "history": history(a, panels, clock["consensus"]),
        "failure_upper": 4 * FAILURE + clock["failure_upper"],
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
