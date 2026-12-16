"""Reserve the rest line, mixed returns, displaced fringes and current taps."""

from math import cos, pi, sin

import numpy as np

from ...read import Unresolved, intersects
from .. import reader as neutral
from . import Q, SHARED, SIZE, T, reader as r


def forecast(frame, fit, side, i, j, winding):
    """Infer a charged line, its remote phase and all three arm contrasts."""
    drift = Q*np.dot(frame["shift"], [i, j])
    p = (drift+2*pi*winding)/frame["period"]
    k = np.array([Q*i, Q*j, p])
    speed = np.array([frame["lateral"], frame["lateral"], frame["normal"]])
    y = T*np.sin(k)[:, None]*speed
    m = fit["rest"]+r.SIGNS*r.shift_bound(i, j, winding)
    energy = np.sqrt(m**2+np.sum(y**2, axis=0))
    h = side*p*frame["separation"]
    taps = side*np.sin([512*i*Q, 512*j*Q, h])[:, None]*y/energy[::-1]
    common = side*sin(256*Q*(i+j)+h)*y/energy[::-1]
    return dict(work=energy+fit["fee"], displaced=cos(512*Q*(i+j)+h),
                spin=np.sort(taps, axis=1), common=np.sort(common, axis=1))


def rank_bound(peaks):
    """At unit x, unit y and zero surface pitch, read three current arms."""
    raw = np.array([[r.line(peaks, key, n).arm[tag] for tag in SHARED]
                    for key, n in ((r.X, 0), (r.Y, 0), (r.ZERO, 1))])
    return np.linalg.svd(raw.mean(axis=2), compute_uv=False)[-1]-np.linalg.norm(
        np.ptp(raw, axis=2)/2)


def compare(data, survey, side):
    if side not in (1, -1):
        raise ValueError("Unknown bank")
    found, ignored = r.peaks(data)
    fit = r.fit(found)
    frame = r.frame(found, fit)
    port = r.line(found, r.ZERO)
    frequency = 1/(16*SIZE**2*frame["period"])
    result = dict(frame=frame, rest=fit["rest"], fee=fit["fee"], ignored=ignored,
                  forecast=fit["rest"]+fit["fee"], measured=port.work,
                  rank_margin=rank_bound(found), parity=r.parity_fit(found, side))
    result["rest_pass"] = bool(intersects(port.work, result["forecast"])
                               and port.rate[0] <= frequency <= port.rate[1])
    held = {}
    for key in (r.X, r.Y, (0, 2), (1, -1), r.ZERO):
        for level in ((0, 1, 2) if key in (r.X, r.Y) else (int(key == r.ZERO),)):
            i, j = key
            winding = 0
            if level:
                sign = 1 if np.dot(key, frame["shift"]) >= 0 else -1
                winding = sign if level == 2 or key == r.ZERO else -sign
            name = f"{i},{j},{winding}"
            pred = forecast(frame, fit, side, i, j, winding)
            try:
                obs = r.line(found, key, level)
            except Unresolved:
                held[name] = dict(predicted=pred["work"], missing=True)
                continue
            current = [bool(intersects(obs.arm[label], band))
                       for label, band in zip(("jx", "jy", "jz"), pred["spin"], strict=True)]
            same = [bool(intersects(obs.arm[label], band))
                    for label, band in zip(SHARED, pred["common"], strict=True)]
            remote = obs.arm["displaced"]
            held[name] = dict(predicted=pred["work"], measured=obs.work,
                              price=bool(intersects(obs.work, pred["work"])),
                              displaced=bool(remote[0] <= pred["displaced"] <= remote[1]),
                              current=current, shared=same)
    result["held"] = held
    result["split"] = {}
    for name, key in (("x", r.X), ("y", r.Y)):
        rows = found[key]
        if len(rows) == 3:
            result["split"][name] = rows[2].work-rows[1].work[::-1]
    other = neutral.geometry(survey)
    result["geometry"] = bool(other["period"] == frame["period"]
                              and other["separation"] == frame["separation"]
                              and tuple(other["shift"]) == frame["shift"])
    result["common_speed"] = bool(intersects(other["speed"], frame["lateral"], frame["normal"]))
    return result
