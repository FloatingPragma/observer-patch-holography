"""A subgap pole of the eight-cut inverse disappears with one more local question."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import eye
from scipy.sparse.linalg import splu

from . import sector_clock as clock

m, s = clock.m, clock.s
SLOT = clock.action.START % 4
UNIT = 10**12
RADIUS = 1e-6
EPS = 1e-6
STOP = 4
SETTINGS = (("N", 4, 3, 3419326057), ("P", 5, 5, 1955777724))


def chart(companion, angle, site):
    g = s.Guide()
    keep = np.repeat(g.data[0][:, 9] == companion, 5)
    gates = [g.layer(layer)[keep][:, keep] for layer in m.LAYERS]
    u = gates[3] @ gates[2] @ gates[1] @ gates[0]
    ident = eye(u.shape[0], dtype=complex)
    solver = splu((1.00000001 * np.exp(-1j * angle) * ident - u).tocsc())
    state = np.random.default_rng(14).normal(size=u.shape[0])
    for _ in range(4):
        state = solver.solve(state)
        state /= np.linalg.norm(state)
    z = np.vdot(state, u @ state)
    assert (
        abs(z - np.exp(-1j * angle)) < 1e-9
        and np.linalg.norm(u @ state - z * state) < 1e-12
    )
    flux = np.repeat(g.data[-1][:, :8], 5, axis=0)[keep]
    f = np.column_stack((flux, flux[:, site] ** 2))
    slot = np.r_[SLOT, SLOT[site]]
    pre = ident
    b = np.empty(f.shape, complex)
    for tick, gate in enumerate(gates):
        ix = slot == tick
        b[:, ix] = pre.conj().T @ (f[:, ix] * (pre @ state)[:, None])
        pre = gate @ pre
    b -= np.outer(state, state.conj() @ b)
    prompt = -2 * (b.conj().T @ b).imag * (slot[:, None] > slot)
    return state, u / z, gates, slot, f, b, prompt


def response(data, w):
    _, v, _, _, _, b, prompt = data
    ident = eye(v.shape[0], dtype=complex)
    rhs = 1j * (v @ b)

    def solve(angle):
        a = (np.exp(1j * angle) * ident - v).tocsc()
        y = splu(a).solve(rhs)
        assert np.linalg.norm(a @ y - rhs) < 1e-9
        return y

    xp, xm = solve(w), solve(-w)
    matrix = b.conj().T @ xp + (b.conj().T @ xm).conj() + prompt
    assert np.linalg.norm(matrix - matrix.conj().T) < 1e-7
    return (matrix + matrix.conj().T) / 2, xp, xm


def terminal(data, w, drive, tangent):
    """Actual phase kicks and sharp flux reports. Opposite signs use fresh copies."""
    x, _, gates, slot, f, _, _ = data
    signs = EPS * np.array([1, -1])
    v = x[:, None] + tangent[:, None] * signs
    v /= np.linalg.norm(v, axis=0)
    reports = np.empty((9, 2))
    for n in range(STOP + 1):
        amplitudes = np.real(np.exp(1j * n * w) * drive)
        for t, gate in enumerate(gates):
            if n == STOP:
                ix = slot == t
                reports[ix] = f[:, ix].T @ abs(v) ** 2
            hit = SLOT == t
            v *= np.exp(1j * np.outer(f[:, :8][:, hit] @ amplitudes[hit], signs))
            v = gate @ v
    return np.rint(UNIT * reports).astype(int)


def experiment(data, angle, distance):
    matrix, xp, xm = response(data, angle)
    inv = np.linalg.inv(matrix)
    barrier = sum(np.linalg.norm(z @ inv) * np.linalg.norm(z) for z in (xp, xm.conj()))
    assert RADIUS * barrier / (1 - RADIUS / distance) < 0.81
    ends = []
    for dw in (-RADIUS, RADIUS):
        shifted = response(data, angle + dw)[0][:8, :8]
        ends.append(np.linalg.eigvalsh(shifted))
    assert all(np.min(abs(y)) > 5e-6 for y in ends)
    assert np.sum(ends[0] < 0) + 1 == np.sum(ends[1] < 0)
    eig, vec = np.linalg.eigh(matrix[:8, :8])
    drive = vec[:, np.argmin(abs(eig))]
    # Set the phase by the first substantial drive, never by the square channel.
    pivot = drive[np.flatnonzero(abs(drive) > 0.6)[0]]
    drive *= pivot.conj() / abs(pivot)
    target = matrix[:, :8] @ drive
    assert np.max(abs(target[:8])) < 1e-8
    # The ninth column has zero applied phase. Only eight first moments are driven.
    tangent = (xp[:, :8] @ drive + xm[:, :8] @ drive.conj()) / 2
    tangent -= np.vdot(data[0], tangent) * data[0]
    assert np.linalg.norm(tangent) < 20 and np.max(abs(data[4])) <= 36
    prediction = np.real(np.exp(1j * angle * STOP) * target)
    rates = terminal(data, angle, drive, tangent)
    cold = terminal(data, angle, drive, np.zeros_like(tangent))
    return dict(
        side_spectra=np.rint(1e7 * np.array(ends)).astype(int).tolist(),
        extended_min=round(1e7 * min(abs(np.linalg.eigvalsh(matrix)))),
        inverse_bound_100=round(barrier / 100),
        drive_millionths=np.rint(1e6 * np.c_[drive.real, drive.imag])
        .astype(int)
        .tolist(),
        tangent_norm_milli=round(np.linalg.norm(tangent) * 1000),
        square_prediction_millionths=round(1e6 * prediction[-1]),
        terminal=rates.tolist(),
        unprepared=cold.tolist(),
    )


def read(mounted=False):
    support = s.wiring(mounted)
    raw = Path(clock.__file__).with_suffix(".json").read_bytes()
    refs = json.loads(raw)
    launch = Path(m.__file__).with_suffix(".json").read_bytes()
    assert sha256(launch).hexdigest() == refs["sources"]["nine_meter.json"]
    assert all(refs[k] == v for k, v in support.items())
    doc = dict(
        **support,
        sector_clock_sha256=sha256(raw).hexdigest(),
        appointments=SLOT.tolist(),
        unit=UNIT,
        phase_denominator=round(1 / EPS),
        radius=round(RADIUS * UNIT),
        stop=STOP,
    )
    for name, companion, site, centre in SETTINGS:
        first = json.loads(launch)[name]["phase"] / s.UNIT
        gap = abs(refs[name]["internal"]["gap"]) / refs["unit"]
        distance = 2 * np.sin(min(centre / UNIT, gap - centre / UNIT) / 2) - 1e-8
        assert distance > 1.38e-4
        doc[name] = dict(
            square_cut=site,
            centre=centre,
            **experiment(chart(companion, first, site), centre / UNIT, distance),
        )
    return doc


verify = s.replay("N", "P")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
