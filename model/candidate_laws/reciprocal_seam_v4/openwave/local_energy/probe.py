"""Calibrate the retarded field and predict a second receiver and three drive responses."""

from math import comb, sqrt
from pathlib import Path
import json

import numpy as np

from ...source import check_chart
from ...research.free_records.box import cli
from ..joint_field import flight, histories, vacuum
from ..joint_field.first import bank

HELD = (33, 74)
SIZE = 4
WEAK = 3
AMPLITUDE = 0.2


def apparatus():
    c, indices, w, area, _, _, lift, rotation, e = vacuum.modes()
    ix = indices + [c.index[HELD]]
    k = bank(c)
    a, b = ix[:2]
    assert abs(k[ix[2], a] - 2 / 87) < 1e-14 and abs(k[ix[2], b] + 2 / 87) < 1e-14
    allowed = [i for i, z in enumerate(c.seams) if not set(z) & {0, 3, 10, 11, 13}]
    assert abs(abs(k[ix[3], b]) - max(abs(k[i, b]) for i in allowed)) < 1e-14
    order = [
        i
        for i in allowed
        if abs(abs(k[i, b]) - max(abs(k[j, b]) for j in allowed)) < 1e-14
    ]
    assert min(order) == ix[3]
    # Source-free electric impulse from the independently calibrated action.
    last = np.zeros((len(k), 2))
    now = k[:, ix[:2]]
    pulses = []
    for _ in range(SIZE):
        pulses.append(-vacuum.J * now[ix[2:]])
        now, last = 2 * now - k @ now - last, now
    kernels = np.stack(pulses).transpose(1, 0, 2)
    wave = np.stack([lift[ix] * rotation**t for t in range(SIZE + 1)])
    mean = [e[ix]]
    field = np.zeros(c.faces)
    for _ in range(SIZE):
        field -= vacuum.H * (w.T @ e) / area
        e += vacuum.H * (w @ field)
        mean.append(e[ix])
    return (
        c,
        ix,
        w,
        area,
        lift / np.linalg.norm(lift, axis=0),
        rotation,
        kernels,
        wave,
        np.array(mean),
    )


def signal(h, d):
    return np.array([sum(h[n - j] @ d[j] for j in range(n + 1)) for n in range(len(d))])


def infer(kernels, position, received, position_error, remote_error):
    # At each visit, only the active dwell is unknown. The other tip is idle.
    n = len(position)

    def matrices(h):
        active = np.zeros((n, n))
        idle = np.zeros_like(active)
        for t in range(n):
            active[t:, t] = h[: n - t, t % 2]
            idle[t:, t] = h[: n - t, 1 - t % 2]
        return active, idle

    a, b = matrices(kernels[0])
    c, d = matrices(kernels[1])
    inactive = np.array([position[t, 2 - t % 2] for t in range(n)])
    inverse = np.linalg.inv(a)
    active = inverse @ (received - b @ inactive)
    active_bound = abs(inverse) @ np.full(n, remote_error) + abs(inverse @ b) @ np.full(
        n, position_error
    )
    predicted = c @ active + d @ inactive
    allowance = abs(c @ inverse) @ np.full(n, remote_error) + abs(
        d - c @ inverse @ b
    ) @ np.full(n, position_error)
    return active, predicted, active_bound, allowance


def run(wave, mean, cap):
    # Use a single oscillator evolution, with independent terminal quadratures.
    f, _ = vacuum.compress(wave, "joint")
    q = np.linalg.qr(wave[:-1, :2].reshape(-1, 26).T)[0]
    detectors = wave[1:, 2:] @ q.conj()
    v = flight.launch(comb(f.shape[2] + cap, cap))
    out = []
    for t, vec in enumerate(f):
        v, _, _ = flight.step(v, t, mean[t], vec, cap)
        p = (abs(v) ** 2).sum(axis=0).transpose(1, 2, 0)
        row = dict(position=flight.arms(p))
        for name, h in zip(("home", "held"), detectors[t], strict=True):
            x = (vacuum.field(h, cap) @ v.reshape(len(v), -1)).reshape(v.shape)
            s = (v.conj() * x).sum(axis=(0, 1))
            assert max(abs(s.imag.ravel())) < 1e-11
            row[name] = flight.arms(s.real)
        out.append(row)
    return out


def tangent(degree):
    # Differentiate the strict-pair path amplitudes at zero added field.
    # Retain all histories with the same terminal address, including cross terms.
    gram, means = histories.kernel(WEAK)
    h = gram[:-1, :-1]
    force = histories.FORCE
    response = np.zeros((3, 2 * WEAK))
    dwell = np.zeros(2 * WEAK)
    susceptibility = np.zeros((2 * WEAK, 2 * WEAK))
    for parity in (False, True):
        for address, (times, amp) in enumerate(histories.paths(WEAK, parity, degree)):
            y = force * times
            phase = ((y @ np.triu(h.imag, 1)) * y).sum(axis=1) - times @ (
                9 * histories.A + force * means
            )
            v = np.exp(1j * phase) * (amp[:, 0] - amp[:, 1]) / sqrt(2)
            sq = ((y @ h.real) * y).sum(axis=1)
            c = (
                0.5
                * v[:, None].conj()
                * v[None, :]
                * np.exp(y @ h @ y.T - (sq[:, None] + sq[None, :]) / 2)
            )
            w = c.sum(axis=0)
            response[address] += 2 * force * (w.imag @ times)
            dwell += w.real @ times
            susceptibility += force * (
                times.T @ (w.imag[:, None] * times - c.imag.T @ times)
            )
    np.testing.assert_allclose(response.sum(axis=0), 0, rtol=0, atol=1e-10)
    # A later contact cannot affect an earlier measured mean.
    for i in range(2 * WEAK):
        assert np.linalg.norm(susceptibility[i, 2 * (i // 2 + 1) :]) < 1e-10
    return response, dwell.reshape(-1, 2), susceptibility


def incident(i, w, area, unit, rotation, ix):
    # Zero divergence at launch. The initial face setting produces the cosine branch.
    e = unit[:, i] / unit[ix[0], i]
    b = vacuum.H * (w.T @ e) / (2 * area)
    trace = [e[ix]]
    for _ in range(WEAK):
        b -= vacuum.H * (w.T @ e) / area
        e += vacuum.H * (w @ b)
        trace.append(e[ix])
    trace = np.array(trace)
    expected = np.outer(np.cos(np.arange(WEAK + 1) * np.angle(rotation[i])), trace[0])
    np.testing.assert_allclose(trace, expected, atol=2e-13, rtol=0)
    return trace


def read(mounted=False):
    info = check_chart(mounted)
    c, ix, w, area, unit, rot, kernels, wave, mean = apparatus()
    old = json.loads(Path(flight.__file__).with_suffix(".json").read_bytes())
    assert old["setup"] == info
    np.testing.assert_allclose(mean[:, :3], old["mean_field"], rtol=0, atol=1e-13)
    base = run(wave, mean, 9)
    cases = {}
    for key in ("sharp", "strict", "erased"):
        p = np.array([v["location"][key] for v in old["cases"]["joint"]])
        home = np.array([v["receiver"][key] for v in old["cases"]["joint"]])
        held = np.array([v["held"][key] for v in base])
        active, pred, ea, ed = infer(kernels, p, home, 2.82e-6, 8.5e-6)
        assert np.all((active >= 0) & (active <= 1))
        np.testing.assert_allclose(held, pred, rtol=0, atol=1e-10)
        cases[key] = dict(
            active=active.tolist(),
            held=held.tolist(),
            predicted=pred.tolist(),
            terminal_only=signal(kernels[1], p[:, 1:]).tolist(),
        )
    response, dwell, sensitivity = tangent(6)
    for exact, check in zip((response, dwell, sensitivity), tangent(7), strict=True):
        np.testing.assert_allclose(exact, check, rtol=0, atol=1e-10)
    np.testing.assert_allclose(
        dwell[np.arange(WEAK), np.arange(WEAK) % 2],
        cases["strict"]["active"][:WEAK],
        rtol=0,
        atol=1e-10,
    )
    selected = [
        max(s, key=lambda i: abs(unit[ix[0], i]))
        for s in (range(9), range(9, 17), range(17, 26))
    ]
    rows = []
    for i in selected:
        mode = incident(i, w, area, unit, rot, ix)
        drive = mode[:-1, :2].ravel()
        changes = (sensitivity @ drive).reshape(-1, 2)
        expected = np.r_[response @ drive, [signal(h, changes)[-1] for h in kernels]]
        shots = []
        for sign in (1, -1):
            trial = run(
                wave[: WEAK + 1], mean[: WEAK + 1] + sign * AMPLITUDE * mode, 8
            )[-1]
            shots.append(
                np.r_[
                    trial["position"]["strict"],
                    trial["home"]["strict"],
                    trial["held"]["strict"],
                ]
            )
        shots = np.array(shots)
        measured = (shots[0] - shots[1]) / (2 * AMPLITUDE)
        np.testing.assert_allclose(measured, expected, rtol=0, atol=1e-5)
        rows.append(
            dict(
                line=i + 1,
                frequency=float(np.angle(rot[i])),
                incident=mode.tolist(),
                predicted_derivative=expected.tolist(),
                plus_minus=shots.tolist(),
                secant=measured.tolist(),
            )
        )
    return dict(
        level1=info,
        links=[list(c.seams[j]) for j in ix],
        kernel=kernels.tolist(),
        cases=cases,
        active_error=ea.tolist(),
        held_prediction_error=ed.tolist(),
        final_position_derivative=response.tolist(),
        strict_dwell=dwell.tolist(),
        dwell_derivative=sensitivity.tolist(),
        drive=AMPLITUDE,
        columns=["10", "11", "13", "0-3", "33-74"],
        modes=rows,
    )


if __name__ == "__main__":
    cli(read, __file__)
