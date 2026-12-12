"""Two exterior illuminations of the four-stock doublet with no further drive."""

import argparse
from pathlib import Path
import json

import networkx as nx
import numpy as np
from scipy import sparse
from scipy.signal import fftconvolve

from .....receipts import matches
from ..measure import Detector, Survey, launch, require, receipt
from .line import PORTS, shell

HERE = Path(__file__).resolve().parent
N = 2**19
SCALE = 10**12
THETA = np.arccos(2 / 3)


def history(s, D, length):
    """All-face c2 recurrence for sum, difference, pilot and excess current."""
    n = len(s.dual)
    A = nx.to_scipy_sparse_array(s.dual, nodelist=range(n), format="csr", dtype=float)
    deg = A.sum(axis=1)
    step = (sparse.diags(2 / (3 * deg)) @ A + 4 / 3 * sparse.eye(n)).tocsr()
    seed = np.zeros((n, 4))
    seed[PORTS[:2], :2] = [[1, 1], [1, -1]]
    initial = deg[:, None] * seed - A @ seed
    initial[[0, 289], 2] = [-4, 4]
    x = (-2 / deg)[:, None] * initial
    inject = x[[0, 289], 2].copy()
    prev = np.zeros_like(x)
    records = np.zeros((length, 4, 4))
    for t in range(1, length):
        records[t] = x[PORTS]
        y = step @ x - prev
        # Sum of the high-minus-low contributions at every possible exposure.
        # Divide by the number of possible slots only at the detector.
        current = -D * np.sin((x[10, 2] + x[14, 2]) / 18)
        y[[0, 289], 3] += current * inject
        prev, x = x, y
    return records


def setup():
    s = Survey(4)
    active = Detector(s)
    paths = []
    for f in PORTS[:2]:
        walk, _ = launch(active, f)
        paths.append(list(map(int, walk)))
    chart = receipt(s)
    prior = json.loads((HERE.parent / "readings.json").read_text())
    require(prior["run"] == chart, "Chart")
    D = (prior["odd"][0] - prior["odd"][1]) / prior["scale"]
    V = shell(s)
    deg = np.array([s.dual.degree(i) for i in range(len(V))])
    require(np.array_equal((V.T * deg) @ V, np.diag([11520, 5760])), "Normalization")
    require((4 * (V[289] - V[0])).tolist() == [12, 0], "Seam")
    record = HERE.parents[3] / "row_26/vacuum_release/resonant/readings.json"
    cal = json.loads(record.read_text())
    require(all(chart[k] == v for k, v in cal["run"].items()), "Weighing mismatch")
    measured = cal["calibration"]["stationary"]["4"]["gap"]
    require(measured[0] < D < measured[1], "Work")
    return s, dict(chart=chart, paths=paths, gap=D, measured_gap=measured)


def predict(X, D):
    """Independent signed response calculated from the recorded pilots."""
    pilot = X[:, :, 2]
    require(np.max(np.abs(pilot[:, 0] - pilot[:, 1])) < 1e-9, "Broken symmetry")
    p = pilot[:, 0] + pilot[:, 1]

    def out(w):
        return np.array([fftconvolve(-D * w, g)[: len(X)] for g in pilot[:, 2:].T]).T

    unit = out(np.sin(p / 18))
    require(np.max(np.abs(X[:, 2:, 3] - unit)) < 1e-7, "Retarded comparison")
    return out(p / 18)


def phases(z, t):
    """Demodulate two windows of the same freely returning line."""
    n = len(z)
    angle = np.exp(-1j * t * THETA)
    results = []
    for centre in [n // 4, 3 * n // 4]:
        w = np.exp(-0.5 * ((t - centre) / (n / 22)) ** 2)
        results.append((2 / np.sum(w)) * ((w * angle) @ z))
    return np.stack(results)


def rate(high, low):
    """Angular difference times the number of comparisons. Constant phases cancel."""
    change = high * low.conj()
    return 2 * np.angle(change[1] * change[0].conj())


def drift(signal, blank):
    """Linear response with fixed reference phases and amplitudes."""
    x = (signal / blank).imag
    return 2 * (x[1] - x[0]) / N


def ticks(x, scale=SCALE):
    return np.rint(np.asarray(x) * scale).astype(np.int64)


def results(meta, X):
    t = np.arange(N)
    D = meta["gap"]
    clock = t * (1 + 2.0**-32)
    weak = predict(X, D)
    bright = X[:, 2:, 0]
    dark = X[:, 2:, 1]
    delta = X[:, 2:, 3]
    # Four fresh trials on the same exterior apparatus.
    signals = np.stack(
        [bright + delta / (2 * N), bright - delta / (2 * N), dark, dark], axis=1
    )
    raw = ticks(signals)
    B = raw / SCALE
    measured = phases(B.reshape(N, -1), t).reshape(2, 4, 2)
    faster = phases(B[:, ::2].reshape(N, -1), clock).reshape(2, 2, 2)
    normal = rate(measured[:, ::2], measured[:, 1::2])
    control = rate(faster, measured[:, 1::2])
    off = phases(bright, t)
    require(abs(off).min() > 0.00279, "Blank")
    small = drift(phases(weak, t), off)
    primary = drift(phases(delta, t), off)
    theory = -D / (2880 * np.sqrt(5))
    require(max(abs(small - theory)) < 1e-10, "Weak limit")
    require(max(abs(primary - theory)) < 2e-9, "Finite window")
    require(
        max(abs(normal[0] - primary)) < 1e-9 and np.max(abs(normal[1])) < 1e-18, "Clock"
    )
    require(
        np.max(abs(control - normal + N * THETA * 2.0**-32)) < 1e-9, "Scale control"
    )
    # A finite phase comparison can be re-read from the real and imaginary
    # quadratures alone, independently of local clock zeros.
    moments = np.stack([measured.real, measured.imag], axis=-1)
    planted = np.stack([faster.real, faster.imag], axis=-1)
    samples = np.r_[6:15, N // 4 - 1 : N // 4 + 2, 3 * N // 4 - 1 : 3 * N // 4 + 2]
    return dict(
        **meta,
        links=N,
        bins=SCALE,
        ports=PORTS,
        samples=samples.tolist(),
        samples_raw=raw[samples].tolist(),
        two_windows=ticks(moments, 10**14).tolist(),
        control_high=ticks(planted, 10**14).tolist(),
        moment_scale=10**14,
        bright_dark_normal=normal.round(11).tolist(),
        bright_dark_control=control.round(11).tolist(),
        differential=primary.round(11).tolist(),
        weak=small.round(11).tolist(),
        exact=round(float(theory), 13),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    s, meta = setup()
    record = results(meta, history(s, meta["gap"], N))
    if p.parse_args().verify:
        require(matches(HERE / "readings.json", record), "Changed clock readings")
        print("Verified line doublet, transfer and clock discrimination.")
    else:
        print(json.dumps(record, indent=2))
