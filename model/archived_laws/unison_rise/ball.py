"""Reconstruct each subscriber's radar chart on the matched exchange records."""

import json
from pathlib import Path

import numpy as np
from scipy.stats import fisher_exact

from ..unison.round_screen import bands, bulk, crests, field
from . import exchange, expansion, optical, panel, probe, receive, sky, trips
from .expansion import rms


def angle(T):
    return 2 * np.arctan(np.exp(T))


def time(eta):
    if np.any(eta <= 0) or np.any(eta >= np.pi):
        raise ValueError("outside clock chart")
    return np.log(np.tan(eta / 2))


def shift(t, rho, D):
    """Go to a centre displaced by D on the indicated positive bearing."""
    X = np.sinh(t) / np.cosh(rho)
    A = np.cosh(t) / np.cosh(rho)
    z = np.tanh(rho)
    center = A * np.cos(D) + z * np.sin(D)
    transverse = z * np.cos(D) - A * np.sin(D)
    if np.any(center <= np.abs(X)):
        raise ValueError("outside chart overlap")
    return np.arctanh(X / center), transverse


def ordered(observations):
    e = sorted((n, h, s) for h, r in enumerate(observations) for n, s in r["sent"])
    f = sorted(
        (n, 1 - h, s) for h, r in enumerate(observations) for n, s in r["received"]
    )
    if len(e) != len(f) or len(e) < 3:
        raise ValueError("unpaired detections")
    for i, ((send, j, x), (hit, k, y)) in enumerate(zip(e, f, strict=True)):
        if (
            j != k
            or j != i % 2
            or x != y
            or hit <= send
            or (i + 1 < len(e) and e[i + 1][0] != hit)
        ):
            raise ValueError("inconsistent receipt")
    return np.array([e[0][0]] + [n for n, _, _ in f])


def coordinates(T, marks, D):
    """Compare one reflected event with the partner's independent own stamp."""
    obs = np.array([T[j % 2, n] for j, n in enumerate(marks)])
    center = (obs[2:] + obs[:-2]) / 2
    rho = (obs[2:] - obs[:-2]) / 2
    partner, offset = shift(center, rho, D)
    # Predict both remote and local readings. Exclude both calibration legs.
    predicted = time(angle(obs[:-1]) + D)
    delay = (obs[2] - obs[0]) / 2
    held = predicted[2:] - obs[3:]
    fixed = obs[2:-1] + delay - obs[3:]
    answer = time(angle(obs[:-2]) + 2 * D)
    records = []
    for i, radar in enumerate(rho):
        records.append(
            dict(
                home=exchange.HOMES[i % 2],
                ages=marks[i : i + 3].tolist(),
                t=float(center[i]),
                rho=float(radar),
                radius=float(np.tanh(radar)),
                partner_predicted=float(partner[i]),
                partner_stamp=float(obs[i + 1]),
                center_residual=float(offset[i]),
                predicted_back=float(answer[i]),
                observed_back=float(obs[i + 2]),
            )
        )
    return dict(
        angle=float(D),
        stamps=obs.tolist(),
        events=records,
        held_legs=len(held),
        held_leg_rms=rms(held),
        constant_leg_rms=rms(fixed),
        held_return_rms=rms((answer - obs[2:])[1:]),
        held_partner_time_rms=rms((partner - obs[1:-1])[1:]),
        held_partner_radius_rms=rms(offset[1:]),
        inferred_angle_per_leg=np.diff(angle(obs)).tolist(),
    )


def clocks(counts, calibration, marks, external):
    b, origin = calibration
    rows = {}
    # Local data and two disjoint pools. Pool samples exclude both broadcasting
    # homes, so the challenge parity is never also a pooled clock sample.
    for who, sets in (
        ("own", [[0], [15]]),
        (
            "separate",
            [list(range(2, 1280, 2)), [i for i in range(1, 1280, 2) if i != 15]],
        ),
    ):
        times = []
        errors = []
        for members in sets:
            x, e = trips.clock(counts[:, members])
            times.append(origin + b * x)
            errors.append(b * e)
        T = np.array(times)
        chi = (angle(T[0, marks[2]]) - angle(T[0, marks[0]])) / 2
        estimates = {"first_round": chi, **external}
        envelope = np.tanh((T - origin) / 2)
        rows[who] = dict(
            ages=marks.tolist(),
            sample_sizes=list(map(len, sets)),
            stamps=T.tolist(),
            clock_error95=np.stack(errors).tolist(),
            survey_radius=envelope.tolist(),
            inferred_common_scale=np.cosh(T).tolist(),
            comparisons={tag: coordinates(T, marks, D) for tag, D in estimates.items()},
        )
    return rows


def fixed_gap(counts, marks):
    """Y trials, disjoint from the X parities that issued the signal bits."""
    out = []
    for j, home in enumerate(exchange.HOMES):
        epochs = marks[j::2]
        t = epochs[1] - epochs[0]
        if t != epochs[-1] - epochs[-2] or epochs[1] > epochs[-2]:
            raise ValueError("need distinct equal-length windows")
        successes = [
            int(counts[u : u + t, home, 1].sum()) for u in (epochs[0], epochs[-2])
        ]
        n = int(t) * 256
        result = fisher_exact([[k, n - k] for k in successes])
        out.append(
            dict(
                home=home,
                trials=n,
                plus=successes,
                p=float(result.pvalue),
                bonferroni4=min(1.0, 4 * float(result.pvalue)),
            )
        )
    return out


def build(name):
    log, tape, hands, receipts, lab = receive.load(name)
    s, du, act, c, w = receive.laboratory(log, lab[:, :, :14])
    measured = exchange.replay(log, tape, lab)
    marks = ordered(measured)
    # A calibration on the common early services, with no timing of a return.
    g = 1 / np.sqrt(probe.read(s, w[: exchange.START]))
    b, v, *_ = expansion.project(g, du)
    eta0 = np.pi / 2 - np.arctan2(v[1], v[0]) - du / 2
    origin = time(eta0)
    external = {"midpoint": crests.angular(log["faces"], 15)["midpoint"]}
    out = dict(
        receipts=receipts,
        passes=log["passes"],
        start_after=int(np.flatnonzero(act)[0]),
        strict=log["strict_repairs"],
        b=float(b),
        origin=float(origin),
        training_g=g[[0, -1]].tolist(),
        port=panel.read(lab[:, :, 14])["lower95"],
        trigger_ages=marks.tolist(),
    )
    # Same initial optical pulse and all earlier columns as the long reference.
    if name == "duplex":
        reference, columns, signs, certificate, cl = receive.load("reach")
        if reference != log:
            raise ValueError("different allocation")
        for k in columns:
            np.testing.assert_array_equal(tape[k][:158], columns[k][:158])
        np.testing.assert_array_equal(signs, hands)
        np.testing.assert_array_equal(cl, lab)
        out["matched_reach"] = certificate
        step = optical.step(tape)
        out["pin"] = step
        age = []
        for sites in exchange.PORTS:
            marker = crests.transit.mark(
                tape["rate"][96:158, list(sites), 1].mean(1), 128
            )
            if marker is None:
                raise ValueError("no early crest")
            age.append(float(marker[0] - 0.5 + marker[1]))
        out["calibration_ages"] = age
        external["prior_crest"] = (age[1] - age[0]) * step["du"]
        k, y, p, z, d, force = bands.project(log, tape, s, bands.modes(s))
        if force[:96].any():
            raise ValueError("unexpected drive")
        out["quiet"] = field.panel(k, s.radius, [np.stack([y, p, z, d])[:, :96]])
        out["bulk"] = sky.bulk(log, tape, s, du, c, probe.read(s, w) ** (-0.5))
    out["constant_y"] = fixed_gap(c, marks)
    out["readers"] = clocks(c, (b, origin), marks, external)
    if name == "duplex":
        # Use only the pre-exchange angle, response calibration and actual
        # local spin stamps. These are conditional predictions off the screen.
        data = out["bulk"]["channels"]
        stamps = np.asarray(
            out["readers"]["own"]["comparisons"]["prior_crest"]["stamps"]
        )
        x = np.cos(external["prior_crest"])
        records = [
            bulk.evaluate(data, t, u, x)
            for t, u in zip(stamps[:-1], stamps[1:], strict=True)
        ]
        predicted = np.array([r["ds"] for r in records])
        separation = np.linalg.norm(predicted[:, 1] - predicted[:, 2], axis=1)
        out["leg_predictions"] = dict(
            legs=records,
            maximum_cutoff_error=max(r["cutoff_error"] for r in records),
            maximum_two_channel_error=max(r["reconstruction_error"] for r in records),
            retained_odd_contrast=separation.tolist(),
        )
    return out


if __name__ == "__main__":
    result = {}
    for name in exchange.CONFIG:
        item = result[name] = build(name)
        print(name, item["b"], item["origin"], item.get("calibration_ages"))
        for label, r in item["readers"].items():
            for method, a in r["comparisons"].items():
                print(
                    label,
                    method,
                    *[
                        round(a[k], 5)
                        for k in (
                            "angle",
                            "held_leg_rms",
                            "constant_leg_rms",
                            "held_return_rms",
                            "held_partner_time_rms",
                            "held_partner_radius_rms",
                        )
                    ],
                )
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
