"""Direct pulse trains on four clocks. No reflector and no assumed tick rate."""

from hashlib import sha256
from itertools import product
import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import hadamard
from scipy.sparse import csr_matrix

from . import centre_beacons as b
from ..row_26 import flux_pair as f

OUT = Path(__file__).with_suffix(".json")
NEAR = [36, 59, 82, 71]
FAR = [243, 248, 260, 324]
STARTS = sorted(set(range(0, 30, 3)) | set(range(0, 30, 5)))
LABELS = list(product(STARTS, range(4)))
SIGNS = hadamard(64)[1 : 1 + len(LABELS)].astype(float)
STOPS = [23, 28, 30]
THRESHOLD = 5e-6


def launch(lap, area, sites, background):
    """Retain every sign arm. Each stop uses a fresh terminal measurement."""
    shape = (len(area), len(SIGNS[0]))
    q = np.zeros(shape)
    p = np.broadcast_to(background[:, None], shape).copy()
    raw = []
    for tick in range(max(STARTS) + 6):
        if tick in STARTS:
            idx = 4 * STARTS.index(tick)
            q[sites] += 0.1 * SIGNS[idx : idx + 4]
        p -= lap @ q / 3
        q += p / (3 * area[:, None])
        raw.append(p[sites].copy())
    return np.array(raw)


def firsts(raw):
    """All receiver contrasts, including checks before release of each tag."""
    signal = raw @ SIGNS.T / (len(SIGNS[0]) * 0.1)
    rows = []
    for c, (n, i) in enumerate(LABELS):
        for j in range(4):
            if i == j:
                continue
            data = signal[:, j, c]
            t = np.flatnonzero(abs(data) > THRESHOLD)[0]
            assert t >= n and np.max(abs(data[:t]), initial=0) < 1e-12
            rows.append((int(t + 1 - n), float(data[t])))
    return rows, signal


def summarize(raw, sites):
    # Pool only after checking every relative arrival and amplitude separately.
    rows, signal = firsts(raw)
    table = np.array(rows).reshape(len(STARTS), 4, 3, 2)
    np.testing.assert_allclose(
        table, np.broadcast_to(table[:1], table.shape), atol=1e-12, rtol=0
    )
    out = []
    for i, entries in enumerate(table[0]):
        receivers = [j for j in range(4) if i != j]
        for j, (d, amp) in zip(receivers, entries, strict=True):
            out.append(
                dict(
                    sender=sites[i],
                    receiver=sites[j],
                    first=int(d),
                    contrast=round(amp, 14),
                )
            )
    return out, signal


def station_readout(lap, area, impulses, coefficients, blank, ref):
    # Independently apply each unit impulse with no coded tags for calibration.
    p = impulses.astype(float)
    q = np.zeros_like(p)
    taps = []
    for n in range(1, 31):
        p -= lap @ q / 3
        q += p / (3 * area[:, None])
        if n in STOPS:
            taps.append(p[NEAR[0]].copy())
    x, y = np.array(taps).T
    reader = np.linalg.inv(np.stack([x * x, y * y, 2 * x * y], axis=1))
    weights = coefficients @ reader
    # Total error per excess square plus uncertainty of the two transfer gains.
    tol = 1e-5 + 4e-7 * (abs(x) + abs(y)) + 4e-14
    signed = np.array(STOPS) - 1
    trials = {}
    for name, (prob, amplitude) in f.TRIALS.items():
        squares = np.zeros(len(STOPS))
        for a, s in product((-1, 1), repeat=2):
            if (fraction := (prob if s == 1 else 1 - prob) / 2) == 0:
                continue
            prepared = impulses @ [a, a * s * amplitude]
            raw = launch(lap, area, NEAR, prepared)
            _, signal = firsts(raw)
            np.testing.assert_allclose(signal, ref, atol=1e-12, rtol=0)
            squares += fraction * (raw[signed, 0] ** 2 - blank[signed, 0] ** 2).mean(
                axis=1
            )
        trials[name] = dict(
            excess_squares=squares.tolist(),
            inferred_moments=(reader @ squares).tolist(),
            entropy_slope=float(weights @ squares),
        )
    return dict(
        face=NEAR[0],
        counts=STOPS,
        unit_flux_readings=np.array(taps).tolist(),
        weights=weights.tolist(),
        slope_error_bound=float(abs(weights) @ tol),
        trials=trials,
    )


def run():
    source, g, *_ = b.cap_mix.chart_data()
    chart, _, _, pinned = b.fc.echo.sphere_input.build(False)
    file = f.OUT.read_bytes()
    cap = json.loads(file)
    assert pinned == source and pinned["manifest_sha256"] == cap["manifest_sha256"]
    lap = csr_matrix(g["curl"])
    lap = (lap.T @ lap).tocsr()
    area = g["area"]
    groups = {}
    for name, sites in (("near", NEAR), ("far", FAR)):
        owners = [
            int(min(v for e in chart.curl[i] for v in chart.seams[e])) for i in sites
        ]
        blank = launch(lap, area, sites, np.zeros(len(area)))
        table, signal = summarize(blank, sites)
        groups[name] = dict(faces=sites, owners=owners, tags=table)
        if sites == NEAR:
            readout = station_readout(
                lap,
                area,
                g["curl"][f.SEAMS].T,
                np.array(cap["caps"][1]["coefficients"]),
                blank,
                signal,
            )
    return dict(
        source=source,
        flux_pair_sha256=sha256(file).hexdigest(),
        launches_per_sender=STARTS,
        arms=len(SIGNS[0]),
        threshold=THRESHOLD,
        groups=groups,
        source_measurement=readout,
        direct_flat_fractional_error_limit=(5 - 3 * sqrt(2)) / (5 + 3 * sqrt(2)),
        calibrated_flight_time=None,
        gravitational_curvature=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
