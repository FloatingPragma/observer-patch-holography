"""Acquire independent signed energy and exterior-population readings on the same radial preparation."""

import argparse
import json
import sys

import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

from check import CANDIDATE, CUTS, G, HERE, KICKS, M, T, TAU, decode, inspect, original

sys.path.insert(0, str(CANDIDATE / "experiments/outer_binding"))
from carrier import capture  # noqa: E402


def original_radial():
    """Commissioned p-mode chamber with the original midpoint flux and wall."""
    h = 1 / 16
    r = h * np.arange(1, 4096)
    step = h / 1024
    offsets = step * (np.arange(1024) + 0.5)
    drops = np.empty_like(r)
    for i in range(0, len(r), 128):
        midpoints = r[i : i + 128, None] + offsets
        drops[i : i + 128] = np.sum(step / midpoints**2, axis=1)
    potential = -np.cumsum(drops[::-1])[::-1]
    diagonal = 1 / h**2 + 1 / r**2 + potential
    return r, diagonal, -1 / (2 * h**2)


def columns(vector, radii, wave_numbers):
    return np.column_stack([vector * np.exp(1j * q * radii) for q in wave_numbers])


def propagate(matrix, states, delay):
    step = matrix * (-1j * float(delay))
    computed = expm_multiply(step, states)
    # Cross-check the propagator, including both new detector amplitudes before quantization.
    term = states.copy()
    check = term.copy()
    for n in range(1, 15):
        term = step @ term / n
        check += term
    assert np.max(np.linalg.norm(computed - check, axis=0)) < 2e-13
    return computed


def sense(vector, radii, matrix):
    wave_numbers = [0, 8, -8, 64, -64]
    states = columns(vector, radii, wave_numbers)
    energies = []
    for delay in (T, T / 2):
        advanced = propagate(matrix, states, delay)
        energies.append(-np.sum(states.conj() * advanced, axis=0).imag)
    # Independent spatial sensor. Compare the probability left outside each cut,
    # without using work values, a derivative, an energy fit or a velocity operator.
    population = {}
    for delay in (TAU, TAU / 2):
        advanced = propagate(matrix, states[:, 1:], delay)
        for cut in CUTS:
            population[cut, delay] = np.sum(abs(advanced[cut:]) ** 2, axis=0)
    signals = list(np.array(energies).T.flat)
    for cut in CUTS:
        for i in range(len(KICKS)):
            signals.extend(population[cut, t][i] for t in (TAU, TAU / 2))
    scaled = G * np.array(signals)
    assert np.max(abs(scaled)) <= G
    codes = np.rint(scaled).astype(int)
    margin = float(np.min(0.5 - abs(codes - scaled)))
    assert margin > 1e-6
    return codes.tolist()


def acquire():
    earlier = original()
    r, d, hop = original_radial()
    assert np.max(abs(d)) + 2 * abs(hop) < M
    links = np.full(len(r) - 1, hop)
    _, modes = eigh_tridiagonal(d, links, select="i", select_range=(0, 0))
    matrix = diags([links, d, links], [-1, 0, 1], format="csr")
    vector = modes[:, 0]
    # Confirm the sender's older energy preparation before acquiring new observations.
    old_states = columns(vector, r, [0, 8, -8, 16, -16, 24, -24])
    responses = []
    for delay in (T, T / 2):
        evolved = propagate(matrix, old_states, delay)
        responses.append(-np.sum(old_states.conj() * evolved, axis=0).imag)
    predicted_codes = np.rint(G * np.array(responses).T).astype(int).ravel().tolist()
    assert all(
        decode(b)[: len(predicted_codes)] == predicted_codes
        for b in earlier["books"].values()
    )
    signed = vector.copy()
    signed[1::2] *= -1
    assert np.array_equal(vector**2, signed**2)
    output = {}
    shifted = diags([links, d + 3, links], [-1, 0, 1], format="csr")
    assert np.max(abs(d + 3)) + 2 * abs(hop) < M
    for name, state, generator in [
        ("original", vector, matrix),
        ("alternating", signed, matrix),
        ("shifted +3", vector, shifted),
    ]:
        codes = sense(state, r, generator)
        arm = capture(202, codes, earlier["books"])
        output[name] = arm
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    books = acquire()
    results = inspect(books)
    for name, data in [("books.json", books), ("readings.json", results)]:
        p = HERE / name
        if args.record:
            p.write_text(json.dumps(data, indent=2) + "\n")
        else:
            assert data == json.loads(p.read_bytes()), name
    for name, arm in results["arms"].items():
        print(
            name,
            arm["paid"],
            arm["work"]["64"],
            [(c, v["ratio"]) for c, v in arm["apertures"].items()],
        )
