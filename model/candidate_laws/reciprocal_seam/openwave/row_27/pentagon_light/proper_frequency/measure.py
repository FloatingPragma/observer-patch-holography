"""Two parked neutral clocks, free radiation and two received light marks."""

import argparse
from hashlib import sha256
import json
from math import pi
from pathlib import Path

import numpy as np

from .....electric import swap_term
from ..atlas import neighbours, rim, separation
from ..detector import THRESHOLD, UNIT
from ..measure import Detector, Survey, receipt
from ..return_clock.path import Modes
from ..return_clock.measure import report

HERE = Path(__file__).resolve().parent
N = 2**46
BUDGET = 2**20
SEED = 122702
# Each complex reading has two independent binary banks, rounded at 10^-10.
DISK = 2 * np.sqrt(np.log(2 * BUDGET / 0.01) / N) + 2e-10
WORDS = [[5, 4, 1, 2, 3, 4], [5, 4, 1, 2, 4, 3]]
CHARGE = np.array([0, 1, 1, 1, 0, -3, -3])
SEND = 429
LISTEN = (4, 14, 9)
# The second station is adjacent to both bisector stations.
SENDER = 0
LENGTH = 810


def stations(s, f):
    """Align position zero by the same developed normal (+x) at each listener."""
    owners = [a for a, b in rim(s, f)]
    if f in LISTEN:
        x, y = s.tri[f]
        i = [s.tri.get(j) for j in neighbours(s, f)].index((x + 2, y))
        owners = owners[i:] + owners[:i]
    return owners


def gap(det, modes, owners, word):
    """Two longitudinal costs and the transverse shift of a real split."""
    a, b = owners[:2]
    t = swap_term(word[0], word[1])
    assert (t.left, t.right) == (word[1], word[0])
    edge = det.idx[tuple(sorted((a, b)))]
    shift = np.zeros(det.ch.S)
    shift[edge] = t.flux * (1 if a < b else -1)

    def electrostatic(letters):
        q = np.zeros(det.ch.owners)
        q[owners] = CHARGE[letters]
        assert q.sum() == 0
        return modes.D.T @ modes.solve.solve(q[1:])

    left = electrostatic(word)
    right = electrostatic([word[1], word[0], *word[2:]])
    assert np.linalg.norm(modes.D @ (left + shift - right)) < 1e-10
    u = det.ch.C.T @ shift
    d = (u @ modes.faces) / modes.factor
    # Signed local readings in the direction a → b. No mode data in the forecast.
    meter = np.rint(
        (1 if a < b else -1) * 1e9 * np.array([left[edge], right[edge]])
    ).astype(int)
    expected = -t.flux * sum(meter) / (108e9)
    rate = (left @ left - right @ right) / 108
    assert abs(rate - expected) < 3 / 108e9
    return rate, d, meter.tolist()


def fringe(rate, d, cos, sin, wave):
    """Both initial positions crossed with opposite launch signs, no drive on the tag."""
    t = np.arange(len(cos))
    a = d**2
    decay = (cos - 1) @ a
    transient = sin @ a
    light = -2 * (wave @ d)
    orientation = np.array([1, 1, -1, -1])
    polarity = np.array([1, -1, 1, -1])
    angle = transient[:, None] + orientation * (
        rate * t[:, None] + light[:, None] * polarity
    )
    return np.exp(decay[:, None] + 1j * angle)


def observe(z, rng):
    p = np.round((1 + np.stack((z.real, z.imag), axis=-1)) / 2, 10)
    k = rng.binomial(N, p)
    x = 2 * k / N - 1
    y = x[..., 0] + 1j * x[..., 1]
    assert np.min(abs(y)) > DISK
    raw = y[:, 0] * y[:, 1] * np.conj(y[:, 2] * y[:, 3])
    errors = np.arcsin(DISK / abs(y)).mean(axis=1)
    phase = np.unwrap(np.angle(raw)) / 4
    return phase, errors, k


def turn(phase, err):
    # First resolvable crossing. No count of field advances is supplied.
    target = phase[0] - 2 * pi
    n = int(np.flatnonzero(phase < target)[0])
    assert (phase[:n] - err[:n] > target + err[0]).all()
    assert phase[n] + err[n] < target - err[0]
    return n


def marker(det, send, receivers):
    """The source repeats a signed circulation when its calibration clock turns."""
    col = det.ch.C[:, det.faces[SEND]].toarray().ravel()
    e = np.zeros((det.ch.S, 3))
    b = np.zeros((det.ch.F, 3))
    records = {f: [] for f in receivers}
    ports = {f: [det.idx[tuple(sorted(x))] for x in rim(det.s, f)] for f in receivers}
    for t in range(send + 15):
        if t == 0:
            e[:, 1:] += col[:, None]
        if t == send:
            e[:, 2] -= col
        prev = {f: e[p].copy() for f, p in ports.items()}
        det.step.step(e, b)
        for f, log in records.items():
            i = len(log)
            if i == 2:
                continue
            j = det.faces[f]
            sense = 1 - 2 * i
            diff = sense * int(np.diff(np.rint(UNIT * b[j, i : i + 2]))[0])
            if diff <= THRESHOLD:
                continue
            signs = det.ch.C[ports[f], j].toarray().ravel()
            sides = (
                -sense
                * signs
                * np.diff(np.rint(UNIT * prev[f][:, i : i + 2]), axis=1).ravel()
            )
            assert min(sides) >= -1 and max(sides) > THRESHOLD
            log.append(dict(mark=t + 1, change=diff, sides=sides.astype(int).tolist()))
    for f, (a, b) in records.items():
        assert b["mark"] - a["mark"] == send and abs(b["change"] - a["change"]) <= 2
        assert max(abs(np.array(a["sides"]) - b["sides"])) <= 2
    return records


def run():
    s = Survey(4)
    r = receipt(s)
    det = Detector(s)
    assert 14 in s.dual[4] and 14 in s.dual[9]
    modes = Modes(det)
    rng = np.random.default_rng(SEED)
    t = np.arange(LENGTH)
    cos, sin = np.cos(t[:, None] * modes.theta), np.sin(t[:, None] * modes.theta)
    src = stations(s, SEND)
    rate, d, opening = gap(det, modes, src, WORDS[SENDER])
    assert 0 < rate < pi / 4
    m = modes.faces[det.faces[SEND]] * modes.lam / modes.factor
    wave = -sin * m
    phase, err, k = observe(fringe(-rate, d, cos, sin, wave), rng)
    send = turn(phase, err)
    clock = dict(
        owners=src,
        seam=opening,
        crossings=send,
        phase=phase[send] - phase[0],
        err=err[send] + err[0],
        boundary_counts=k[[0, send - 1, send]].tolist(),
    )
    records = marker(det, send, LISTEN)
    # Opposite second mark.
    wave[send:] += sin[:-send] * m
    rows = []
    digest = sha256(k.astype("<i8").tobytes())
    for f, (a, b) in records.items():
        base = stations(s, f)
        pilot = det.echo(0, f, reply=False)[0]
        angle = separation(pilot["sides"], a["sides"])
        i, j = a["mark"], b["mark"]
        for index, word in enumerate(WORDS):
            rates, readings, errors, raw, seams = [], [], [], [], []
            for u in range(6):
                owners = base[u:] + base[:u]
                rate, d, meter = gap(det, modes, owners, word)
                seams.append(meter)
                assert 0 < rate < pi / 4
                z = fringe(-rate, d, cos, sin, wave)
                phase, err, k = observe(z, rng)
                digest.update(k.astype("<i8").tobytes())
                assert np.all(abs(phase + rate * t) < err)
                rates.append(rate)
                readings.append(phase[i] - phase[j])
                errors.append(err[i] + err[j])
                raw.append(k[[i, j]].tolist())
            rows.append(
                dict(
                    face=f,
                    word=index,
                    owners=base,
                    angle=angle,
                    rad_per_record=rates,
                    seam=seams,
                    received_phase=readings,
                    error=max(errors),
                    mean=np.mean(readings),
                    endpoint_counts=raw,
                )
            )
    assert (len(rows) * 6 + 1) * LENGTH * 8 < BUDGET
    return report(
        dict(
            source=r,
            emitter=clock,
            records=records,
            rows=rows,
            words=WORDS,
            seed=SEED,
            N=N,
            count_sha256=digest.hexdigest(),
            budget=BUDGET,
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions")
    text = json.dumps(run(), indent=1, allow_nan=False) + "\n"
    if args.verify:
        assert text == (HERE / "readings.json").read_text()
        print("Verified two-clock comparison.")
    else:
        print(text, end="")
