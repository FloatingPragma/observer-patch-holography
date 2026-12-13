"""Conservative oscillators for pulses and terminal fluxes on all eight cuts."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from . import beat_pole as beat, cut_action as action, inverse_field as field

m = action.m
s = m.s
H = 1 - np.arange(8) % 2
START = np.array(action.starts(range(8)))
STOP = 12
EPS = 1e-5


def separation(z):
    u = z[np.argsort(np.angle(z))]
    return min(abs(u - np.roll(u, 1)))


def oscillators(companion, first, angle, cut, mean):
    g = s.Guide()
    keep = np.repeat(g.data[0][:, 9] == companion, 5)
    flux = np.repeat(g.data[-1][:, :8], 5, axis=0)[keep]
    assert np.max(np.ptp(flux, axis=0)) <= 9
    gates = [g.layer(row)[keep][:, keep] for row in m.LAYERS]
    u = gates[3] @ gates[2] @ gates[1] @ gates[0]
    a = (0.5 + 0.151j) * u
    _, v = eigh((a + a.conj().T).toarray(), driver="evd")
    end = u @ v
    z = np.einsum("ij,ij->j", v.conj(), end)
    z /= abs(z)
    err = np.linalg.norm(end - v * z, axis=0).max() + 1.1e-10
    assert err < 1e-9 and separation(z) > 2e-5
    (ref,) = np.flatnonzero(abs(z - np.exp(-1j * first)) < 1e-8)
    use = np.arange(len(z)) != ref
    lam = z[use] / z[ref]
    chord = separation(np.r_[lam, lam.conj(), 1])
    assert len(lam) == 1259 and chord > 3.6e-7
    (at,) = np.flatnonzero(abs(lam - np.exp(-1j * angle)) < 1e-6)

    # Pull all eight readings back to the chart of the undriven launch.
    c = np.empty((8, len(lam)), complex)
    for n in range(max(START) + 1):
        for i in np.flatnonzero(START == n):
            c[i] = ((v[:, ref].conj() * flux[:, i]) @ v)[use]
        v = gates[n % 4] @ v
    visible = min(abs(c).max(axis=0))
    assert visible > 0.0023
    assert abs(abs(c[cut, at]) - abs(beat.beat.signal(mean)) / 2) < 2e-8

    omega = np.mod(-np.angle(lam), 2 * np.pi) / 2
    rows = c * np.exp(1j * H[:, None] * omega)
    pivot = rows[abs(rows).argmax(axis=0), np.arange(len(omega))]
    rows *= np.exp(-1j * np.angle(pivot))
    assert np.max(abs(rows.imag)) < 1e-7
    coupling = rows.real * np.sqrt(2 * np.sin(omega))
    return omega, coupling, at, chord, visible


def predict(omega, coupling, drive):
    """Positive quadratic action, initially at rest, with one port parity per step."""
    assert min(omega) > 0 and max(omega) < np.pi
    coeff = 2 * np.cos(omega)
    previous = np.zeros_like(coeff)
    current = previous.copy()
    result = np.empty(8)
    energy = []
    for t in range(2 * STOP + 2):
        if t >= 2 * STOP:
            ix = H == t % 2
            result[ix] = coupling[ix] @ current
        source = drive[t] if t < len(drive) else np.zeros(8)
        assert not np.any(source[H != t % 2])
        previous, current = current, coeff * current - previous + coupling.T @ source
        if t >= len(drive):
            energy.append(
                previous @ previous + current @ current - previous @ (coeff * current)
            )
    assert np.ptp(energy) < 1e-10
    return result, energy[0]


def native(companion, cut, weights):
    """Apply the three native phase pulses, with a separate copy per final stop."""
    g = s.Guide()
    f = g.data[-1][:, :8]
    local = [(np.eye(5) + a - 1j * (np.eye(5) - a)) / 2 for a in g.signs]
    gates = [s.p.e.m.gate(k, g.data, local) for k in range(8)]
    drift = np.exp(-1j * g.d.sum(1))
    x = np.repeat(m.bank(companion)[0].reshape(-1, 5, 1), 2, axis=2)
    means = np.full((8, 2), np.nan)
    for n in range(max(START) + 4 * STOP + 1):
        k, r = divmod(n - START[cut], 4)
        if r == 0 and 0 <= k < len(weights):
            x *= np.exp(
                1j * f[:, None, cut, None] * EPS * weights[k] * np.array([1, -1])
            )
        for i in np.flatnonzero(START + 4 * STOP == n):
            means[i] = f[:, i] @ (abs(x) ** 2).sum(1)
        x *= drift[:, None, None]
        for k in m.LAYERS[n % 4]:
            gates[k](x)
    return means


def check_observed(omega, coupling, b):
    # Include the zero at lag one. Off-calendar outputs are never compared.
    i, j = np.indices((8, 8))
    for lag in range(1, len(b) + 2):
        ratio = np.sin(lag * omega) / np.sin(omega)
        impulse = (coupling * ratio) @ coupling.T
        use = (i + j + lag) % 2 == 0
        expected = b[lag - 2] / s.UNIT if lag >= 2 else np.zeros((8, 8))
        assert abs(impulse - expected)[use].max() < 1e-8


def read(mounted=False):
    chart = s.wiring(mounted)
    sources = {}
    data = []
    for module in (m, beat, action.cal):
        path = Path(module.__file__).with_suffix(".json")
        raw = path.read_bytes()
        sources[path.name] = sha256(raw).hexdigest()
        doc = json.loads(raw)
        assert all(doc[k] == v for k, v in chart.items())
        data.append(doc)
    price, ports, cal = data
    assert ports["nine_meter_sha256"] == sources["nine_meter.json"]
    assert ports["nine_scale_sha256"] == sources["nine_scale.json"]
    out = dict(
        **chart,
        sources=sources,
        start=START.tolist(),
        stop=STOP,
        unit=s.UNIT,
        mean_unit=10**12,
        phase_denominator=round(1 / EPS),
    )
    for name, companion in (("N", 4), ("P", 5)):
        trial = ports[name]
        angle = trial["beat"] / ports["unit"]
        cut = trial["cut"]
        om, h, at, gap, visibility = oscillators(
            companion,
            price[name]["phase"] / s.UNIT,
            angle,
            cut,
            np.array(trial["flux"]) / ports["mean_unit"],
        )
        # Only the rounded angle from the independent charge experiment sets
        # the pulses. The single-pulse responses are a check, never an input.
        w = np.array([1.0, round(-2 * np.cos(angle), 9), 1.0])
        drive = np.zeros((6, 8))
        drive[H[cut] :: 2, cut] = w
        y, energy = predict(om, h, drive)
        isolated, _ = predict(om[[at]], h[:, [at]], drive)
        means = native(companion, cut, w)
        assert abs((means[:, 0] - means[:, 1]) / (2 * EPS) - y).max() < 1e-6
        check_observed(om, h, field.align(cal[name]["response"]))
        out[name] = dict(
            modes=len(om),
            folded_chord=m.record(gap),
            minimum_visible=m.record(visibility),
            cut=cut,
            beat_angle=trial["beat"] * (s.UNIT // ports["unit"]),
            weights=m.record(w),
            prediction=m.record(y),
            measured_beat_only=m.record(isolated),
            oscillator_invariant=m.record(energy),
            flux=np.rint(1e12 * means).astype(int).tolist(),
        )
    return out


verify = s.replay("N", "P")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
