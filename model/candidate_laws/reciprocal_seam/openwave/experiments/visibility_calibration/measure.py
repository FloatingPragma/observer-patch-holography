"""Acquire echo magnitudes in real quadratures, then open the held signed readings."""

from hashlib import sha256
import json
from pathlib import Path
import argparse

import numpy as np
from scipy.optimize import brentq

from ....electric import swap_term
from ...row_04.quantum_flight.launch import RUNS, PIN
from ...row_29.forced_step.forced_step import archive, sphere_chart
from .infer import gram, Inference, scale

HERE = Path(__file__).resolve().parent
TARGET = HERE.parents[1] / "row_23/released_onset/records.json"
DIGITS = 10**12
OWNERS = [[1, 3], [10, 11], [25, 66]]
N = 1025


def prepare():
    assert sha256((RUNS / "manifest.json").read_bytes()).hexdigest() == PIN
    s = sphere_chart("level1", "c2", *archive(1))
    assert len(s.owners) == 80 and len(s.seams) == 105
    c = np.zeros((len(s.seams), s.faces))
    for j, col in enumerate(s.curl):
        for i, v in col.items():
            c[i, j] = v
    d = np.zeros((len(s.owners), len(s.seams)))
    for k, (a, b) in enumerate(s.seams):
        d[a, k] = 1
        d[b, k] = -1
    assert np.all(d @ c == 0)
    return s, c, d


def operations(edges):
    # Every arm is a lower-to-vacancy swap or the idle operation.
    right, left = swap_term(5, 0), swap_term(0, 5)
    assert right.flux == 3 and left.flux == -3
    for x in (right, left):
        y = swap_term(x.left, x.right, x.flux)
        assert y.flux == 0
    out = []
    for i, j in zip(*np.triu_indices(len(edges), 1)):
        a, b = edges[i], edges[j]
        shared = set(a) & set(b)
        if not shared:
            out.append(1)
        else:
            (u,) = shared
            out.append(-1 if a.index(u) == b.index(u) else 1)
    return np.array(out)


def acquire(s, c):
    # Reconstruct physical quadratures, ignore oscillator phases in the readout.
    h = 1 / 3
    kappa = 18
    m = c / np.sqrt(np.array(s.areas, float))
    k, v = np.linalg.eigh(m.T @ m)
    assert abs(k[0]) < 1e-10 and k[1] > 0
    k = k[1:, None]
    nu = np.sqrt(k - h * h * k * k / 4)
    x0 = 3 * (m @ v[:, 1:]).T / k
    x = x0.copy()
    p = np.zeros_like(x)
    signs = operations(s.seams)
    i, j = np.triu_indices(len(s.seams), 1)

    def norm2(u):
        return np.sum(u * u, axis=0)

    out = {}
    for t in range(1, 5):
        p -= h * k * x
        x += h * p
        if t == 3:
            continue
        diff = x - x0
        r = np.vstack(
            [np.sqrt(nu) * diff, (p - h * k * diff / 2) / np.sqrt(nu)]
        ) / np.sqrt(4 * kappa)

        def vis(squared):
            return np.rint(DIGITS * np.exp(-squared)).astype(np.int64).tolist()

        out[str(t)] = [vis(norm2(r)), vis(norm2(r[:, i] + signs * r[:, j]))]
    return dict(
        catalogue=PIN,
        seams=s.seams,
        denominator=DIGITS,
        orientation=signs.tolist(),
        readings=out,
    )


def matrices(data):
    bank = data["readings"]

    def read(t):
        a, b = bank[str(t)]
        return gram(
            np.array(a) / DIGITS, np.array(b) / DIGITS, np.array(data["orientation"])
        )

    return [read(t) for t in (1, 2, 4)]


def match(z):
    # First open the held bank here, after prediction.
    bank = json.loads(TARGET.read_text())
    assert (
        bank["manifest_sha256"]
        == "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
    )
    observed = np.empty_like(z)
    for a in bank["arms"]:
        i = OWNERS.index(a["owners"])
        x, y = a["other_words"]
        raw = np.array(a["counts"]) / bank["divisions"]
        observed[i, :, x + 2 * y] = 2 * raw[:, 0] - 1 - 1j * (raw[:, 1] - raw[:, 2])
    return observed, np.array(bank["fields"]) / bank["divisions"] / 3


def crossings(z):
    roots = []
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            b = 1 if j == min(set(range(3)) - {i}) else 2
            y = (z[i, :, b] + z[i, :, 3] - z[i, :, 0] - z[i, :, 3 - b]).imag / 8
            root = brentq(lambda s: np.exp(-s * np.arange(N)) @ y, 0.045, 0.095)
            roots.append([OWNERS[j][0], OWNERS[i][0], round(root, 9)])
    return roots


def maxdiff(a, b):
    return float("%.5g" % np.max(abs(a - b)))


def evaluate(data, d):
    x, y, w = matrices(data)
    # From rounding to 1e-12 in visibility, use a conservative error in operator norm.
    assert (
        min(min(col) for pair in data["readings"].values() for col in pair)
        > DIGITS * 0.75
    )
    error = len(x) * 1.1e-12
    model = Inference(x, np.trace(y), error)
    ids = [list(map(list, data["seams"])).index(pair) for pair in OWNERS]
    predicted, z = model.response(ids, N)
    expected = crossings(z)
    observed, pulses = match(z)
    dc = d[1:].T @ np.linalg.solve(d[1:] @ d[1:].T, d[1:])
    skip = Inference(y, np.trace(w), error)
    warm = Inference(1.25 * x, np.trace(1.25 * y), error * 1.25)
    first = next(i for i in range(len(x)) if x[i, i] > error)
    one = scale(model.x, y[first, first], model.basis[first] ** 2)
    # Enclose the true trace solution, allowing every unresolved eigenvalue.
    values = np.maximum(0, np.linalg.eigvalsh(x))
    high = scale(np.maximum(0, values - error), np.trace(y) + error)
    low = scale(values + error, np.trace(y) - error)
    assert max(values) + error < low
    return dict(
        target=sha256(TARGET.read_bytes()).hexdigest(),
        angles=len(model.x),
        scale=round(model.scale, 12),
        scale_interval=[
            float(np.floor(low * 1e11) / 1e11),
            float(np.ceil(high * 1e11) / 1e11),
        ],
        first_active_edge=data["seams"][first],
        single_scale=round(one, 11),
        smallest_signal=round(float(model.x.min()), 10),
        max_second_matrix_error=maxdiff(model.next, y),
        max_static_error=maxdiff(model.dc, dc),
        max_normalized_pulse_error=maxdiff(predicted, pulses),
        max_complex_overlap_error=maxdiff(z, observed),
        predicted=expected,
        observed=crossings(observed),
        skipped_scale=round(skip.scale, 10),
        skipped_second_error=maxdiff(skip.next, w),
        warm_scale=round(warm.scale, 10),
        warm_second_error=maxdiff(warm.next, 1.25 * y),
        warm_phase_error=maxdiff(warm.response(ids, N)[1], observed),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    write = parser.parse_args().write
    s, c, d = prepare()
    data = acquire(s, c)
    for name, result in [("visibility", data), ("assessment", evaluate(data, d))]:
        path = HERE / (name + ".json")
        if write:
            path.write_text(
                json.dumps(result, indent=2 if name == "assessment" else None) + "\n"
            )
        else:
            if name == "visibility":
                assert json.loads(path.read_text()) == json.loads(json.dumps(result))
            else:
                saved = json.loads(path.read_text())
                for key, val in result.items():
                    if isinstance(val, float):
                        np.testing.assert_allclose(val, saved[key], atol=1e-11)
                    else:
                        assert json.loads(json.dumps(val)) == saved[key]
    print(result)
