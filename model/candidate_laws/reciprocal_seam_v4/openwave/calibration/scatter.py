"""Infer a separated, phase-sensitive return from earlier contact comparisons."""

from math import pi
from pathlib import Path
import json

import numpy as np

from ...research.free_records.box import cli
from ..local_energy.binding import apparatus
from ..consensus.flight import pulse

SOURCE = Path(__file__).resolve().parents[1] / "consensus" / "headon.json"
SETTINGS = np.array([1, -1, 1j, -1j])
ERROR = 1e-5


def step(v, layer, *, free=False, backward=False):
    """Ordered-index representation, extended antisymmetrically for calculation."""
    n = v.shape[-1]
    e = np.asarray(layer)
    u = np.eye(n, dtype=complex)
    i = -1j if backward else 1j
    u[e, e] = u[e + 1, e + 1] = (1 - i) / 2
    u[e + 1, e] = u[e, e + 1] = (1 + i) / 2
    out = u @ v @ u.T
    if not free:
        out[..., e, e + 1] *= i
        out[..., e + 1, e] *= i
    return out


def prepare(launch):
    n = launch.shape[-1]
    ref = np.triu(np.ones((n, n)), 1)
    ref = (ref - ref.T) / np.sqrt(ref.sum())
    raw = ref + SETTINGS[:, None, None, None] * launch
    weights = np.sum(np.abs(raw) ** 2, axis=(-2, -1)) / 2
    return raw / np.sqrt(weights[:, :, None, None]), weights


def recover(freq, weights, size):
    plus, minus, i, j = weights[:, :, None] * freq
    return (plus - minus - 1j * (i - j)) * np.sqrt(size) / 4


def pair(z):
    return [float(z.real), float(z.imag)]


def compare(data, stop, minimum):
    n = len(data["sites"])
    x, y = np.triu_indices(n, 1)
    size = len(x)
    q = np.array(
        [
            pi / r["denominator"] * (1 if r["direction"] == "inward" else -1)
            for r in data["runs"]
        ]
    )
    v = np.zeros((len(q), n, n), complex)
    v[:, x, y] = pulse(x - 15) * pulse(y - 28) * np.exp(1j * np.outer(q, x - y + 13))
    v -= v.transpose(0, 2, 1).copy()
    shots, weights = prepare(v)
    banks = data["layers"]
    contacts = []
    free = v.copy()
    for t in range(stop):
        layer = banks[t % len(banks)]
        e = np.array(layer)
        # Only the probability of occupying both ends of each about-to-act
        # contact is used from this terminal measurement on separate copies.
        contacts.append(recover(abs(shots[:, :, e, e + 1]) ** 2, weights, size))
        shots = step(shots, layer)
        free = step(free, layer, free=True)
    freq = abs(shots[:, :, x, y]) ** 2
    np.testing.assert_allclose(freq.sum(axis=2), 1, rtol=0, atol=1e-12)
    detected = recover(freq, weights, size)
    np.testing.assert_allclose(
        np.sum(abs(detected) ** 2, axis=1), 1, rtol=0, atol=1e-12
    )
    far = y - x >= minimum
    f = free[:, x, y]
    agreed = (f[:, far].conj() * detected[:, far]).sum(axis=1)
    ref_weight = np.sum(abs(f[:, far]) ** 2, axis=1)
    shape_only = (abs(f[:, far]) * abs(detected[:, far])).sum(axis=1)
    observed_weight = np.sum(abs(detected[:, far]) ** 2, axis=1)
    # Propagate the terminal linear functional backwards with the free gates.
    witness = free.copy()
    witness[:, x[~far], y[~far]] = 0
    witness[:, y[~far], x[~far]] = 0
    terms = []
    error = np.zeros(len(q))
    for t in reversed(range(stop)):
        layer = banks[t % len(banks)]
        e = np.asarray(layer)
        witness = step(witness, layer, free=True, backward=True)
        w = witness[:, e, e + 1]
        terms.append((1j - 1) * np.sum(w.conj() * contacts[t], axis=1))
        error += 2 * np.sqrt(size) * np.sum(abs(w), axis=1) * ERROR
    predicted = ref_weight + np.sum(terms, axis=0)
    np.testing.assert_allclose(predicted, agreed, rtol=0, atol=3e-13)
    direct_error = np.sqrt(2 * size) * np.sum(abs(f[:, far]), axis=1) * ERROR
    anchor = int(np.flatnonzero((x == 15) & (y == 28))[0])
    runs = []
    for k, run in enumerate(data["runs"]):
        saved = next(r for r in run["records"] if r["count"] == stop)
        for label, p in [("free", f[k]), ("registered", detected[k])]:
            assert abs(abs(p) ** 2 @ (y - x) - saved[label]["gap"]) < 1e-11
        runs.append(
            dict(
                denominator=run["denominator"],
                direction=run["direction"],
                example_15_28=freq[:, k, anchor].tolist(),
                weights=weights[:, k].tolist(),
                free_weight=float(ref_weight[k]),
                weight=float(observed_weight[k]),
                matched_density_null=float(shape_only[k]),
                prediction=pair(predicted[k]),
                reading=pair(agreed[k]),
                radians=float(np.angle(agreed[k])),
                direct_bound=float(direct_error[k]),
                prediction_bound=float(error[k]),
                contact_terms_by_sweep=[
                    pair(z)
                    for z in np.array(terms)[::-1, k]
                    .reshape(-1, len(banks))
                    .sum(axis=1)
                ],
            )
        )
    return dict(count=stop, runs=runs)


def read(mounted=False):
    source = json.loads(SOURCE.read_bytes())
    chart = apparatus(mounted)
    for k in ("sites", "priority"):
        assert source[k] == chart[k][: len(source[k])]
    assert source["manifest_sha256"] == chart["manifest_sha256"]
    return dict(
        release=source["release"],
        manifest_sha256=source["manifest_sha256"],
        sites=source["sites"],
        min_gap=7,
        probability_error=ERROR,
        comparisons=[compare(source, n, 7) for n in (10, 60)],
    )


if __name__ == "__main__":
    cli(read, __file__)
