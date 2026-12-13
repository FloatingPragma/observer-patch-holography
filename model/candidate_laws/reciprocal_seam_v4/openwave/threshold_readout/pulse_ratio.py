"""Remove unknown charge and spectator coherences from the local pulse price."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from . import charged_onset as c

m = c.m
WAVES = m.s.PROBES
CUTS = (0, 1, 3, 4)
PULSES = m.s.PULSES


def decode(delta):
    """Use ±19 and ±38 only. Reserve ±9 and ±28 to test the short alias."""
    a, b, d, e = delta
    if abs(b) < 1e-10:
        raise ValueError("unresolved charge coherence")
    u = e / (2 * b)
    if abs(u) >= 1:
        raise ValueError("unresolved branch")
    alpha = np.arccos(u) / 19
    held = b * np.sin(alpha * np.array([9, 28])) / np.sin(19 * alpha)
    return float(alpha / 8), held - [a, d]


def unfold(delta):
    """The four amplitudes together resolve all aliases up to sign and whole turns."""
    a, b, d, e = delta
    if abs(b) < 1e-10:
        raise ValueError("unresolved charge coherence")
    u = e / (2 * b)
    v = (d - u * a) / b
    return float(u * (2 * v * v - 1) + 2 * v * (a / b) * (1 - u * u))


def operator(s, fields, control, layer):
    # A detector control on every count. Its five-link price changes one sine mode.
    h = s._generator(s.layers[layer])
    if control:
        h += np.diag((fields @ WAVES[1]) ** 2 / 1728)
    return expm(-1j * h)


def settings(chart, control):
    s, ix, fields = c.guide(chart, np.zeros(5, int))
    gates = [operator(s, fields, control, i) for i in range(3)]
    port = (np.eye(90) + 1j * gates[2] @ gates[1] @ gates[0]) / 2
    projectors = []
    for _, _, z in c.order_sectors():
        x = np.kron(np.eye(15), z)[np.argsort(ix.ravel())]
        projectors.append(x @ x.T / x.shape[1])
    original = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
    rates = [x["rate"] for x in original["sectors"]]
    a = (rates[0] - rates[1]) / (rates[2] - rates[1])
    priors = np.array([[1 - t, t * (1 - a), t * a] for t in c.MIX])
    y = port @ np.einsum("ks,sij->kij", priors, projectors) @ port.conj().T
    rate = np.trace(y, axis1=1, axis2=2).real
    assert min(rate) > 0.39
    return s, gates[1], rate, y / rate[:, None, None]


def readings(chart, control, wave, s, second, rho):
    lower = np.array([w[s.owners.index(32)] == 5 for w in s.words])
    swaps = [s.swaps[s.edges.index(c.d.BONDS[i])] for i in CUTS]
    answers = []
    for amplitude in np.r_[-PULSES, PULSES]:
        u = wave * amplitude
        law, _, fields = c.guide(chart, u)
        assert law.words == s.words
        first = operator(law, fields + u, control, 0)
        exterior = c.d.m.exterior_square(chart, chart["paths"], u)
        first *= np.exp(-1j * exterior / 108)
        y = first @ rho @ first.conj().T
        marks = [
            (1 - np.trace(y[:, perm], axis1=1, axis2=2).real) / 2 for perm in swaps
        ]
        z = second @ y @ second.conj().T
        marks.append(z[:, lower, lower].sum(1).real)
        answers.append(np.array(marks).T)
    return np.moveaxis(np.array(answers), 0, -1)


def read(mounted=False):
    chart = c.d.wiring(mounted)
    ruler = c.d.m.ruler(chart, 6)
    rows = []
    for control in (False, True):
        s, second, rate, rho = settings(chart, control)
        for wave, j in zip(WAVES, (2, 4), strict=True):
            bank = readings(chart, control, wave, s, second, rho)
            differences = bank[:, :, 4:] - bank[:, :, :4]
            answer = np.array([[decode(d)[0] for d in trial] for trial in differences])
            held = np.array([[decode(d)[1] for d in trial] for trial in differences])
            expected = (1.25 if control and j == 4 else 1) / 108
            assert np.max(abs(answer[:, :4] - expected)) < 1e-12
            assert np.max(abs(held[:, :4])) < 1e-12
            if not control:
                assert np.max(abs(held[:, :, 1])) < 1e-12
            rows.append(
                dict(
                    control=control,
                    wave=wave.tolist(),
                    ruler=float(ruler[j - 1]),
                    port_rates=rate.tolist(),
                    probabilities=bank.tolist(),
                    magnitudes=answer.tolist(),
                    charge_28_residual=held[:, 4, 1].tolist(),
                )
            )
    return dict(
        manifest_sha256=chart["manifest_sha256"],
        holders=chart["holders"],
        pulses=PULSES.tolist(),
        settings=rows,
    )


if __name__ == "__main__":
    c.d.m.cli(read, __file__)
