"""Necessary radial speed in a stationary interpretation centred at 13."""

import json
from math import atanh, sqrt
from hashlib import sha256

import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2

from ...unison import versions
from ...unison_thread.one_write import scale
from ...unison_thread.law import trigger
from ...unison_reply import front, packet
from .. import trace
from . import acquire, extend, score


@versions.active_reads(trigger)
def commitment(i, t, h):
    # Rebuild all active roots, including the earlier copies at every write.
    flags = i["stop_flags"]
    replay = versions.Versions(i, flags[0], h)
    for k, words in enumerate(front._words(i).astype("u1")):
        replay.repair(
            words,
            t["lo"][k],
            t["hi"][k],
            t["rate"][k],
            t["close"][k],
            flags[k + 1],
            t["lab"][k],
        )
    return sha256(replay.root.tobytes()).hexdigest()


def check_hold(arm):
    i, t, h = arm
    w = front._words(i)
    if len(w) <= extend.LAST:
        raise ValueError("premature settlement")
    lab = t["lab"]
    x = score.local(w[3, 13], lab[3, 13])
    if x != (28 if h[2, 5] == 1 else 40) or h[2, 14] != -1:
        raise ValueError("response mismatch")
    expected = np.ones(20, int)
    expected[11] = 2
    expected[[19, 13 if x == 28 else 1]] = 0
    loads = w[3:64, :, -1] // 3 % 3
    np.testing.assert_array_equal(loads, np.broadcast_to(expected, loads.shape))
    np.testing.assert_array_equal(w[4:64] // 27, w[4:64] // 3 % 3)
    np.testing.assert_array_equal(h[4:64], 0)
    for path, k in (([5, 19, 14, 13], 1), ([13, 14, 19, 5], 61)):
        for step, (a, b) in enumerate(zip(path, path[1:])):
            if a not in i["neighbors"][b] or a not in lab[k + step, b]:
                raise ValueError("missing import")
    return x


def field_control(arm):
    # Conditional prediction from the four measured currents and the
    # admitted hold. No later loops, opening levels or signs in the decoder.
    i, t, _ = arm
    mesh, _, u, _, _ = scale.calibrated(i, t)
    gains = front._gains(mesh, front._words(i)[:4], t["lab"][:4])
    electric = np.zeros_like(u)
    obs = []
    for k in range(64):
        y, B = front.field.loops_and_gradient(mesh, u)
        if k >= 4:
            obs.append(y)
        electric -= front.field.H * B
        if k < 4:
            electric += gains[k, :, None, None] * front.field.Y
        u = u @ front.field.drift(electric)
    readings = t["rate"][4:64]
    residual = np.asarray(obs) - readings
    ss = float(np.sum(residual**2) / 3)
    return dict(
        count=readings.size,
        chi2=ss,
        upper=float(chi2.sf(ss, readings.size)),
        frozen_chi2=float(np.sum((obs[0] - readings) ** 2) / 3),
    )


def radial(A, z):
    # In wall-clock units the radial path costs at least R times
    # atanh(sqrt(C))*sqrt((1-C)/C) under the ordered-density comparison.
    def gap(c):
        return A * atanh(sqrt(c)) * sqrt((1 - c) / c) - z if c else A - z

    cap = A / z
    return dict(
        scale=A,
        time_bound=z,
        minimum_peak=cap,
        flat_fraction=1 / cap,
        nec=1 - 1 / cap**2,
        ordered=brentq(gap, 0, 1 - 1e-12),
    )


def report():
    fit = json.loads((acquire.HERE / "range.json").read_bytes())
    if fit["receipt"] != packet.digest(acquire.BOOK):
        raise ValueError("different calibration")
    baseline = dict(acquire.load())
    cases = json.loads(extend.BOOK.read_bytes())["cases"]
    results = {}
    for name, arm in extend.load():
        i, t, h = arm
        word = check_hold(arm)
        digest = commitment(*arm)
        if digest != cases[name]["seals"][13]["active_sha256"]:
            raise ValueError("different active root")
        score.verify_prefix(arm, baseline["native-0"], int(name.split("-")[1]))
        p = trace.probabilities((i, t, np.zeros_like(h)), origin=3)
        det = extend.Hold(0, int(name.split("-")[1]), name.split("-")[0], 0)
        for k, signs in enumerate(h):
            mask = signs != 0
            np.testing.assert_array_equal(
                signs[mask], np.where(det.random(mask.sum()) < p[k, mask], 1, -1)
            )
        b, u, v = baseline[name]
        np.testing.assert_array_equal(v[:3], h[:3])
        np.testing.assert_array_equal(u["close"][3, 16], t["close"][3, 16])
        if word != score.local(front._words(b)[3, 13], u["lab"][3, 13]):
            raise ValueError("changed return")
        results[name] = dict(word=word, writes=len(h), active=digest)
        if name == "native-0":
            quiet = field_control(arm)
    return dict(
        receipt=packet.digest(extend.BOOK),
        ruler=packet.digest(acquire.HERE / "range.json"),
        cases=results,
        stationary_controls=quiet,
        centre=radial(fit["radius_floor"], 63 / 57),
        common_cone=radial(fit["radius_floor"], 63 / 59),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
