"""Independent range probes and local phase calibration on the same guide."""

import json

import numpy as np

from .flight import apparatus, firsts, guide, reports, spectrum
from .registration import GUIDE
from .survey import ranges, read, recover
from .tracks import one_contact


def clocks():
    # On the isolated contact dephase the lower-price placement in
    # the measured two-line basis, using fresh copies. This calibrates
    # one local active comparison, not a proper duration across stations.
    p, r, _ = one_contact()
    g = np.pi / 4
    d = g * (r - 0.5) / p
    w = np.hypot(g, d)
    ham = np.array([[-d, -g], [-g, d]])
    energies, v = np.linalg.eigh(ham)
    weights = abs(v[1]) ** 2
    gap = np.log(weights[0] / weights[1])
    u = -(energies[1] - energies[0]) / gap
    proj = (v * np.exp(1j * u * np.log(weights))) @ v.T
    # Heisenberg left factor modulo the unobservable common phase
    s = apparatus(152, 1)
    contact = s.edges.index((152, 288))
    w0 = s.owners.index(152)
    w1 = s.owners.index(288)
    ids = [next(i for i, word in enumerate(s.words) if word[a] == 1) for a in (w0, w1)]
    native = s._generator((contact,))[np.ix_(ids, ids)]
    e, b = np.linalg.eigh(native)
    direct = (b * np.exp(1j * e)) @ b.T
    phase = np.trace(direct.conj().T @ proj) / 2
    residual = np.max(abs(proj - phase * direct))
    assert residual < 1e-12 and abs(abs(phase) - 1) < 1e-12
    return {
        "low_high": weights.tolist(),
        "gap": float(gap),
        "relative_phase": float(2 * w),
        "parameter": float(u),
        "residual": float(residual),
        "equal_weights_control_gap": 0,
    }


def prepare_filter(records, p, i, j):
    # Calibrate a receiver by the difference of its two local projectors.
    # The source prepares the extreme ray of the sum for a *new* trial.
    odd = p - p.conj()
    response = sum((odd[u] - odd[v]) / 2 for u, v in records["mouths"][i:j])
    vals, rays = np.linalg.eigh(response)
    return vals, rays[:, -1]


def signed(v, test):
    weight = np.vdot(v, v).real
    plus = np.vdot(v, test @ v).real
    minus = np.vdot(v, test.conj() @ v).real
    return np.array([weight, plus, minus])


def check_distances():
    p = spectrum()
    g = guide()
    d = ranges(recover(read(), 152)[0])
    data = {}
    for i in range(4):
        # Every receiver has its own copy at its own first detectable count.
        amplitudes, _ = reports(GUIDE[i], ticks=13)
        stopped = amplitudes[firsts(amplitudes), np.arange(len(GUIDE)), :]
        for j in range(i + 1, 5):
            vals, v = prepare_filter(g, p, i, j)
            rates = []
            for k in range(i, j):
                m, n = g["mouths"][k]
                rates.append(
                    [signed(v * stopped[k], p[m]), signed(v * stopped[k + 1], p[n])]
                )
            z = np.asarray(rates)
            local = (z[:, :, 1] - z[:, :, 2]) / z[:, :, 0]
            score = (local[:, 0] - local[:, 1]).sum() / 2
            np.testing.assert_allclose(vals, [-d[i, j], 0, d[i, j]], atol=1e-12, rtol=0)
            data[f"{GUIDE[i]}>{GUIDE[j]}"] = {
                "predicted": float(d[i, j]),
                "measured": float(score),
                "rates": z.round(14).tolist(),
                "minimum_arrival": float(z[:, :, 0].min()),
            }
    return data


def motion():
    # Compare recovered ranges with maximal polarisation contrast.
    costs = check_distances()
    return {
        "clock": clocks(),
        "optimal": costs,
        "largest_error": max(
            abs(row["measured"] - row["predicted"]) for row in costs.values()
        ),
    }


if __name__ == "__main__":
    print(json.dumps(motion(), indent=1, allow_nan=False))
