"""A second emission tests whether a nonlinear conversion continues or restarts."""

from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

import numpy as np
from scipy.stats import norm
from scipy.special import expit

from ...chime import sphere
from ...unison_loom import reader
from ..transit import surveys
from . import beacon, drive, front

HERE = drive.HERE
DETECT = 0.01 / 30
THRESHOLD = norm.isf(DETECT / 2)
ALPHA = 0.01 / 180
DELAYS = np.arange(33, 65)[:, None]


def extract(root, receiver):
    info, tape, digest = surveys.open_survey(root, receiver)
    mesh = reader.layout(info)
    a, b = mesh.pair.T
    words = sphere._codes(info).reshape(mesh.n, -1, 3)
    period = min(46, info["passes"] - 64)
    for t in range(34, period + 1):
        both = (tape["lab"][t - 1, a, 2] == b) & (tape["lab"][t - 1, b, 2] == a)
        val = words[a if receiver == 0 else b, t - 1, 2].astype(int)
        moves = (
            both & ((val // 27 + val // 9 % 3) % 2 == 1) & (val // 27 != val // 3 % 3)
        )
        if moves.any():
            break
    else:
        return None
    edge = int(np.flatnonzero(moves)[0])
    turn = t - 1
    duration = t + 63
    i, j = mesh.pair[edge]
    start = int(words[i, turn, 2])
    loads = [start // v % 3 for v in (27, 9, 3, 1)]
    assert int(words[j, turn, 2]) == sum(
        x * y for x, y in zip(loads, (9, 27, 1, 3), strict=True)
    )
    origin, other, sign = (a, b, 1) if receiver == 0 else (b, a, -1)
    slot = np.argmax(tape["lab"][:duration, origin] == other[None, :, None], axis=2)
    v = words[origin, np.arange(duration)[:, None], slot].astype(int)
    g = np.asarray(sign * (v // 3 % 3 - v // 27), dtype="<i2")
    assert g[turn, edge] == loads[2] - loads[0] != 0
    geometry = {
        k: info[k] for k in ("level", "faces", "neighbors", "partners", "ballots")
    }
    source = geometry, (tape["lo"][0] - tape["hi"][0]).copy(), g, edge
    target = tape["rate"][t + 32 : t + 64].copy()
    return (
        source,
        target,
        dict(
            label=t,
            pair=[int(i), int(j)],
            manifest=digest,
            loads=loads,
            **drive.digest(source),
        ),
    )


def predict(inputs, t, alternative):
    _, _, g, e = inputs
    variants = dict(recorded=g, omit=drive.driven(g, e, "omit", t))
    readings = drive.forecasts(inputs, alternative, t, t + 64, drives=variants)
    return {key: x[1][32:].reshape(32, -1) for key, x in readings.items()}


def arrival(t, eta, continued):
    age = t - 2 if continued else 0
    if 1 + eta * (age + 64) / 64 <= 0:
        raise ValueError("nonmonotone clock")
    return DELAYS + eta * (DELAYS**2 + 2 * age * DELAYS) / 128


def curves(d, t, params):
    output = {}
    for key in (*front.RULES, "steps_calendar", "arc_calendar"):
        base = key.split("_")[0]
        continued = key.endswith("_calendar")
        amp, offset, slope, width, eta = params[base + "_free" if continued else key]
        distance = np.repeat(d[base], 4)
        output[key] = amp * expit(
            (arrival(t, eta, continued) - offset - slope * distance) / width
        )
    return output


def interval(a, b, residual):
    n = residual.size
    w = a - b
    s = np.max(np.abs(w))
    upper = np.sqrt(np.sum((residual * w) ** 2)) + np.sqrt(3) * s * norm.isf(ALPHA / 2)
    power = 18 * np.sum(w * w) + 12 * upper**2
    budget = np.log(4 / ALPHA)
    half = float(2 * (np.sqrt(2 * power * budget) + 6 * s * budget) / n)
    gap = float(np.mean(w * (2 * residual**2 - 6 - a - b)))
    return dict(gap=gap, width=half, result=int(np.sign(gap)) if abs(gap) > half else 0)


def one(root):
    primary = extract(root, 0)
    secondary = extract(root, 1279)
    if primary is None:
        assert secondary is None
        return dict(missing=True)
    src, y, data = primary
    alt, y2, meta = secondary
    assert meta == data
    np.testing.assert_array_equal(y, y2)
    t = data["label"]
    p = predict(src, t, False)
    q = predict(alt, t, True)
    data["gap"] = {
        key: float(np.linalg.norm((p[key] - q[key]).ravel()) / np.sqrt(3)) for key in p
    }
    data["compatible"] = max(data["gap"].values()) < 0.1
    for key, forecast in (("native", p), ("independent", q)):
        row = beacon.test(y.reshape(32, -1), forecast)
        _, score, omit = row["tests"]["omit"]
        data[key] = row
        data["compatible"] = bool(
            data["compatible"]
            and row["tail"] >= DETECT
            and score is not None
            and abs(score) <= THRESHOLD
            and omit > THRESHOLD
        )
    delta = y.reshape(32, -1) - p["omit"]
    d = front.distances(src, drive.addresses(src[0], data["edge"]))[1]
    profiles = json.loads((HERE / "front.json").read_bytes())["loop"]["fits"]
    rates = curves(d, t, profiles)
    data["loss"] = {
        key: float(np.mean((value - delta**2 + 3) ** 2)) for key, value in rates.items()
    }
    data["comparisons"] = [
        dict(a=a, b=b, **interval(rates[a], rates[b], delta))
        for a, b in combinations(rates, 2)
    ]
    return data


def run(*roots):
    names = (*front.SEEDS, "1130007")
    with ProcessPoolExecutor(2) as pool:
        rows = dict(zip(names, pool.map(one, roots), strict=True))
    for name, row in rows.items():
        if row.get("missing"):
            continue
        if name == "1130007":
            digest = sha256(
                (HERE / "fresh_l3" / "manifest.json").read_bytes()
            ).hexdigest()
        else:
            digest = json.loads((HERE / "early.json").read_bytes())["histories"][name][
                "manifest"
            ]
        assert row["manifest"] == digest
    return dict(
        plan=sha256((HERE / "AGING_PLAN.md").read_bytes()).hexdigest(),
        curves=sha256((HERE / "front.json").read_bytes()).hexdigest(),
        threshold=float(THRESHOLD),
        alpha=ALPHA,
        histories=rows,
    )


if __name__ == "__main__":
    print(json.dumps(run(*map(Path, sys.argv[1:])), indent=1, allow_nan=False))
