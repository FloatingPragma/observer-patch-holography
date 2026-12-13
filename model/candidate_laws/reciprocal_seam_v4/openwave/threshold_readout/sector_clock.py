"""An exchange-sign clock between two held charge sectors of one neutral ten."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigh

from . import staggered_action as action

m = action.m
s = m.s
BIASES = (0.0, 0.001)
STOPS = (0, 1, 12, 32)


def sector(g, companion, first):
    keep = np.repeat(g.data[0][:, 9] == companion, 5)
    gates = [g.layer(row)[keep][:, keep] for row in m.LAYERS]
    u = gates[3] @ gates[2] @ gates[1] @ gates[0]
    a = (0.5 + 0.151j) * u
    _, v = eigh((a + a.conj().T).toarray(), driver="evd")
    end = u @ v
    z = np.einsum("ij,ij->j", v.conj(), end)
    z /= abs(z)
    assert np.linalg.norm(end - v * z, axis=0).max() + 1.1e-10 < 1e-9
    assert action.separation(z) > 2e-5
    (ref,) = np.flatnonzero(abs(z - np.exp(-1j * first)) < 1e-8)
    x = np.zeros(len(keep), complex)
    x[keep] = v[:, ref]
    within = np.angle(z / z[ref])
    j, k, r = np.argsort(abs(within))[:3]
    assert j == ref and abs(within[r]) - abs(within[k]) > 1e-6
    # Use each cut at its original appointment, including the full prefix.
    y = v[:, [ref, k]]
    f = np.repeat(g.data[-1][:, :8], 5, axis=0)[keep]
    readings = []
    for n in range(max(action.START) + 1):
        for i in np.flatnonzero(action.START == n):
            readings.append((abs(np.vdot(y[:, 0], f[:, i] * y[:, 1])), int(i)))
        y = gates[n % 4] @ y
    # Use the first maximizer at the resolution of the receipt (mirror ties).
    contrast, cut = max(readings, key=lambda z: (round(z[0], 7), -z[1]))
    return (
        x,
        keep,
        v,
        z,
        ref,
        dict(cut=cut, gap=m.record(-within[k]), amplitude=m.record(contrast)),
    )


def signed_reports(g, launch, target, sign):
    """Both sign histories and a calibration on an equal two-line launch."""
    w, _, _, fields = g.data
    row = np.flatnonzero(
        (w[:, 9] == (4 if sign == 1 else 5)) & (w[:, 8] == (5 if sign == 1 else 4))
    )
    mate = g.gates[8][1][row]
    assert np.all(fields[mate, 8] - fields[row, 8] == sign * 3)
    swapped = g.gates[8][0] @ launch
    # Columns 0 and 1 keep both actual outcomes of the first binary sign.
    # Column 2 is a separate calibration with no first sign measurement.
    x = np.column_stack(
        ((launch + swapped) / 2, (launch - swapped) / 2, (launch + target) / np.sqrt(2))
    )
    freq = (abs(x) ** 2).sum(0)
    assert abs(sum(freq[:2]) - 1) < 1e-12 and abs(freq[2] - 1) < 1e-12
    x = np.tile(x.reshape(-1, 5, 3), (1, 1, 2))
    shifts = np.repeat(BIASES, 3)
    pulse = np.exp(1j * fields[:, None, 8, None] * shifts / 3)
    local = [(np.eye(5) + j - 1j * (np.eye(5) - j)) / 2 for j in g.signs]
    gates = [s.p.e.m.gate(k, g.data, local) for k in range(8)]
    drift = np.exp(-1j * g.d.sum(1))[:, None, None]
    reports = []
    for n in range(max(STOPS) + 1):
        if n in STOPS:
            a, b = x[row], x[mate]
            # Apply 0 or -sign*pi/6 times cut 8. The relative factor is 1 or -i.
            reports.append(
                [
                    [
                        (abs(a + last * phase * b) ** 2).sum((0, 1)) / 2
                        for last in (1, -1)
                    ]
                    for phase in (1, -1j)
                ]
            )
            assert np.max(abs((abs(x) ** 2).sum((0, 1)) - np.tile(freq, 2))) < 1e-10
        if n < max(STOPS):
            for layer in m.LAYERS:
                x *= drift
                for edge in layer:
                    gates[edge](x)
            x *= pulse
    # Rows: bias, stop, quadrature, first outcome/calibration, last outcome.
    return freq[:2], np.array(reports).reshape(len(STOPS), 2, 2, 2, 3).transpose(
        3, 0, 1, 4, 2
    )


def compare(g, initial, final, sign):
    x, _, _, z0, first, internal = initial
    _, mask, v, z, least, _ = final
    delta = -np.angle(z / z0[first])
    j = np.argsort(abs(delta))
    amplitude = v.conj().T @ (g.gates[8][0] @ x)[mask]
    weights = abs(amplitude) ** 2
    at = j[0]
    target = np.zeros_like(x)
    target[mask] = v[:, at] * amplitude[at] / abs(amplitude[at])
    freq, reports = signed_reports(g, x, target, sign)
    points = reports[..., 0] - reports[..., 1]
    points = points[:, :, 0] + 1j * points[:, :, 1]
    out = []
    for i, u in enumerate(BIASES):
        angle = np.angle(np.exp(1j * (delta - sign * u)))
        k, second = np.argsort(abs(angle))[:2]
        assert k == at and abs(angle[second]) - abs(angle[k]) > 1e-5
        phase = np.exp(-1j * np.outer(STOPS, angle))
        pred = phase @ weights
        measured = points[i, :, 0] - points[i, :, 1]
        assert max(abs(measured - pred)) < 1e-9
        assert max(abs(points[i, :, 2] - phase[:, at] * abs(amplitude[at]))) < 1e-9
        out.append(
            dict(
                first=m.record(angle[at]),
                next_folded=m.record(abs(angle[second])),
                predicted=m.record(np.column_stack((pred.real, pred.imag))),
                reports=m.record(reports[i]),
            )
        )
    return dict(
        internal=internal,
        initial_signs=m.record(freq),
        least_duration_angle=m.record(delta[least]),
        least_duration_rank=j.tolist().index(least) + 1,
        least_duration_weight=m.record(weights[least]),
        lowest_weight=m.record(weights[at]),
        trials=out,
    )


def read(mounted=False):
    chart = s.wiring(mounted)
    sources = {}
    for module in (action, m):
        path = Path(module.__file__).with_suffix(".json")
        raw = path.read_bytes()
        sources[path.name] = sha256(raw).hexdigest()
        rec = json.loads(raw)
        assert all(rec[k] == v for k, v in chart.items())
    g = s.Guide()
    n, p = [
        sector(g, i, rec[k]["phase"] / rec["unit"]) for i, k in ((4, "N"), (5, "P"))
    ]
    return dict(
        **chart,
        sources=sources,
        unit=s.UNIT,
        biases=m.record(BIASES),
        stops=list(STOPS),
        N=compare(g, n, p, 1),
        P=compare(g, p, n, -1),
    )


verify = s.replay("N", "P")
if __name__ == "__main__":
    s.p.e.cli(read, __file__, verify=verify)
