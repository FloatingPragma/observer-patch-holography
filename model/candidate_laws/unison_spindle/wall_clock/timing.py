"""Check proposed timelike trips against the hand readings on the same sphere."""

import json
from pathlib import Path
import numpy as np

from ...chime import ports, sphere
from ...unison.candidate import appointments
from ...unison_loom import connection, moment_map, reader
from .. import clock, clock_trial
from ..wall_balance import power

HERE = Path(__file__).parent
ARMS = ("spindle", "loom")
CALIBRATION = "fb21b5380965afabba1f30f47bc359950f7208a0"
LEARNED = np.array(
    [[0.522286291503735, 1.3704514712503222], [6.282622254255263, 0.5235923752121883]]
)
ANGLES = np.angle(np.exp(1j * LEARNED))
NOMINAL = np.array([[clock.LOW, clock.RHO * clock.LOW], [0.0, clock.LOW]])
CUT = np.log(2 * 5 * 2 * 11 / 0.01)
WIDTH = 48


def phases(hand, amount, rates):
    # Apply the free rotation in the source frame before any link transport.
    vec = hand[:, :3]
    axial = clock.AXIS @ vec
    vec[:] = axial + (vec - axial) * np.exp(-1j * (amount * rates[:, 0]))[:, None, :]
    hand[:, 3:] *= np.exp(-1j * (amount * rates[:, 1]))[:, None, :]


def layers(info, m):
    visits, order, index, _, _ = appointments(info)
    early = [index[ids] for ids, *_ in sphere._layers(order, visits)]
    for stages in (early, m.visits):
        covered = [[] for _ in range(m.n)]
        for batch in stages:
            assert len(np.unique(m.pair[batch])) == len(batch) * 2
            for e in batch:
                for i, k in zip(m.pair[e], m.slot[e], strict=True):
                    covered[i].append(k)
        if any(c != [0, 1, 2] for c in covered):
            raise ValueError("noncausal appointment order")
    return {"early": early, "late": m.visits}


def paths(info, contrast, m, stages, speed, windows=(1.0, 0.5), *, closing_frame=False):
    points = moment_map.bearings(info)
    left, right = m.pair.T
    length = np.arccos(np.sum(points[left] * points[right], axis=1))
    # First column per arm is the instantaneous limit. All other
    # durations are fixed before reading any signs.
    if not windows or not all(0 < w <= 1 for w in windows):
        raise ValueError("invalid slot allocation")
    width = 1 + 2 * len(windows)
    duration = np.repeat([0.0, *np.repeat(windows, 2)], 2)
    dilate = np.repeat([False, *([True, False] * len(windows))], 2)
    dt = duration / len(stages)
    if length.max() >= speed * dt[dt > 0].min():
        raise ValueError("speed bound exceeded")
    rates = np.tile(ANGLES, (width, 1))
    h = np.tile(reader.RESET[None, :, None], (m.n, 1, len(dt)))
    mesh = connection.Mesh(info)
    np.testing.assert_array_equal(mesh.ends, m.pair)
    words = sphere._codes(info).reshape(m.n, -1, 3).astype(int)
    answers = []
    for t, difference in enumerate(contrast):
        z = np.sqrt(connection.S) * difference / 2
        c = np.expm1(1j * z)[:, None, None]
        pulse = np.eye(5) + c * ports.P[m.port] + c.conj() * ports.Q[m.port]
        if t == 0:
            link = pulse.copy()
            field = np.zeros_like(link)
        code = words[right, t, m.slot[:, 1]]
        gain = code // 27 - code // 3 % 3
        crossing = (gain != 0) & ((code // 27 + code // 9 % 3) % 2 == 1)
        phases(
            h,
            (np.ones_like(duration) if closing_frame else 1 - duration)[None, :],
            rates,
        )
        for edges in stages:
            a, b = m.pair[edges].T
            h[a] = pulse[edges] @ h[a]
            h[b] = connection.adj(pulse[edges]) @ h[b]
            moved = edges[crossing[edges]]
            i, j = m.pair[moved].T
            proper = np.broadcast_to(dt, (m.n, len(dt))).copy()
            flight = np.sqrt(dt**2 - (length[moved, None] / speed) ** 2 * dilate)
            proper[i] = proper[j] = flight
            phases(h, proper - dt if closing_frame else proper, rates)
            h[i], h[j] = connection.adj(link[moved]) @ h[j], link[moved] @ h[i]
        ends = np.flatnonzero((words[:, t] // 27 != words[:, t] // 3 % 3).any(axis=1))
        z = np.where(ends % 2, -1j, 1.0)
        answers.append(abs(h[ends, 0] + z[:, None] * h[ends, 3]) ** 2 / 2)
        h[ends] = reader.RESET[:, None]
        link, field = mesh.step(link, field, gain)
    p = np.concatenate(answers)
    return p.reshape(-1, width, 2), dict(
        layers=len(stages),
        peak_speed=len(stages) * length.max() / (speed * min(windows)),
    )


def forecasts(info, difference, mask, speed):
    m = reader.layout(info)
    d = clock.design(info, difference, mask.astype(int))
    _, tags = clock_trial.routes(info, m, d, mask)
    use = d["write"] <= WIDTH
    d, tags = d[use], tags[use]

    def predict(angles, wait=False):
        test = d.copy()
        if wait:
            test["age"] = tags[:, 0]
        return np.stack(
            [abs(clock.amplitude(test, x, y)) ** 2 for x, y in angles], axis=1
        )

    known = predict(ANGLES)
    scores = dict(
        public=known,
        receiver=predict(ANGLES, True),
        nominal=predict(NOMINAL),
        swapped=known[:, ::-1],
    )
    diagnostics = {}
    for name, stages in layers(info, m).items():
        p, check = paths(info, difference[:WIDTH], m, stages, speed)
        check.update(error=abs(p[:, 0] - known).max())
        if check["error"] > 1e-6:
            raise ArithmeticError("different pulse reconstruction")
        diagnostics[name] = check
        for i, tag in enumerate(("full", "full_fixed", "half", "half_fixed"), 1):
            scores[name + "_" + tag] = p[:, i]
    if not all(
        np.isfinite(p).all() and p.min() >= 0 and p.max() < 1 + 1e-10
        for p in scores.values()
    ):
        raise ValueError("bad probability")
    if np.any((tags[:, 2] > 0) != ~d["stay"]):
        raise ValueError("path mismatch")
    return (
        {k: np.clip(p, 1e-12, 1 - 1e-12) for k, p in scores.items()},
        tags,
        diagnostics,
    )


def stats(probs, signs, pairs=("early_full", "early_half", "late_full", "late_half")):
    def log(p):
        return np.where(signs, np.log(p), np.log1p(-p)).sum(axis=0)

    ref = log(probs["public"])
    answer = {
        name: (ref - log(p)).tolist() for name, p in probs.items() if name != "public"
    }
    sensitivity = {}
    for key in pairs:
        p, q = probs[key], probs[key + "_fixed"]
        r = np.sqrt(p * q) + np.sqrt((1 - p) * (1 - q))
        sensitivity[key] = np.log(r).sum(0).tolist()
    return dict(n=len(signs), advantage=answer, log_affinity=sensitivity)


def analyze(info, tape, signs, speed):
    n = min(info["passes"], clock.STOP)
    mask = signs[:n, :, 0] != 0
    np.testing.assert_array_equal(signs[:n, :, 1] != 0, mask)
    probs, tags, diag = forecasts(info, tape["lo"][:n] - tape["hi"][:n], mask, speed)
    bits = signs[:WIDTH][mask[:WIDTH]] > 0
    if bits.shape != probs["public"].shape:
        raise ValueError("missing hand")
    keep = (tags[:, 1] != 0) & (tags[:, 2] > 0)
    return dict(
        all=stats(probs, bits),
        charged=stats({k: p[keep] for k, p in probs.items()}, bits[keep]),
        checks=diag,
    )


def pool(rows):
    result = {}
    for tag in ("all", "charged"):
        data = [x[tag] for x in rows.values()]
        group = result[tag] = dict(n=sum(r["n"] for r in data))
        for measure in ("advantage", "log_affinity"):
            group[measure] = {
                k: np.sum([r[measure][k] for r in data], axis=0).tolist()
                for k in data[0][measure]
            }
    return result


def run():
    speed = json.loads((power.HERE / "power.json").read_bytes())["calibration"][
        "model"
    ]["speed"]
    cases = {}
    bases = [power.HERE / "fresh" / name for name in ARMS]
    pins = [power.FRESH, power.LOOM]
    for key, info, tape, *_ in power.receipts("fresh"):
        signs = np.stack(
            [
                clock_trial.read(base, key, power.manifest(base, pin)[key])[2]
                for base, pin in zip(bases, pins, strict=True)
            ],
            axis=-1,
        )
        row = analyze(info, tape, signs, speed)
        cases[key] = row
        print(key, row["all"]["n"], row["checks"], flush=True)
    return dict(
        arms=ARMS,
        angles=ANGLES.tolist(),
        source=CALIBRATION,
        cut=CUT,
        speed=speed,
        pins=pins,
        cases=cases,
        pool=pool(cases),
    )


if __name__ == "__main__":
    data = run()
    (HERE / "timing.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )
    print(data["pool"])
