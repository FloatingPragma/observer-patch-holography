"""Recombine opposite cyclic momenta of archived charged returns after a ring offer."""

import argparse
import gzip
import hashlib
import json
import math
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_04.sphere_coincidence import (
    measure as sphere,
)
from model.candidate_laws.mamenas_visser.openwave.row_02.charged_recoil.__main__ import (
    FORMATION,
    FOURIER,
    cycle,
    orbital_product,
)
from .read import analyze

HERE = Path(__file__).resolve().parent
SHOTS = 2**21
SEEDS = (986119, 986129)
WINDS = (-2, -1, 1, 2)
TAGS = ("matched", "plus", "minus")


def translated(stocks):
    return np.array([orbital_product(stocks[-j:] + stocks[:-j]) for j in range(5)])


def recovered(cell):
    word = sphere.clock.rest.sphere.first_word(cell)
    port = word.index(1)
    _, ring = cycle(law.LABELLING, port)
    tape = sphere.clock.rest.sphere.steps(cell)
    stocks = []
    for site in ring:
        sector = word[site]
        rotation, _ = sphere.clock.rest.material(tape, site, sector, math.sqrt(2))
        if np.max(abs(rotation.imag)) > 1e-12:
            raise ValueError("Source release is outside the real-polarization domain")
        stock = np.zeros(6)
        stock[3 * sector : 3 * sector + 3] = rotation[:, 0].real
        stocks.append(stock)
    return port, ring, stocks


def instruments(stocks):
    base = translated(stocks)
    u = stocks[0][3:]
    axis = np.eye(3)[np.argmin(abs(u))]
    v = axis - u * np.dot(axis, u)
    v /= np.linalg.norm(v)
    circular = np.r_[np.zeros(3), (u + 1j * v) / math.sqrt(2)]
    plus = translated([circular, *stocks[1:]])
    outputs = [FOURIER.T @ basis for basis in (base, plus, plus.conj())]
    return base, np.array(outputs)


def self_positive(stocks, weights, pos):
    local = sum(
        w * np.outer(stocks[(pos - j) % 5], stocks[(pos - j) % 5])
        for j, w in enumerate(weights)
    )
    return (1 + np.trace(local @ local)) / 2


def read_modes(outputs, state, wind):
    overlaps = outputs[:, [0, wind % 5], :].conj() @ state.reshape(-1)
    overlap_norm = np.sum(abs(overlaps) ** 2, axis=1)
    coherence = 2 * overlaps[:, 0].conj() * overlaps[:, 1]
    return np.column_stack((overlap_norm, coherence.real, coherence.imag))


def flight(stocks, ring, state, weights, wind, outputs, visibility):
    total = np.zeros((3, 3))
    for a in range(5):
        b = (a + 1) % 5
        seam = tuple(sorted((ring[a], ring[b])))
        local = np.moveaxis(state, (a, b), (0, 1))
        idle = (1 - self_positive(stocks, weights, a)) * (
            1 - self_positive(stocks, weights, b)
        )
        for sign in (1, -1):
            high, low = [math.sqrt((1 + s * sign * visibility) / 2) for s in (1, -1)]
            post = ((high + low) * local + (high - low) * local.swapaxes(0, 1)) / 2
            bookings = (
                ((0.0, 1.0),) if sign == 1 else ((0.0, idle), (math.sqrt(2), 1 - idle))
            )
            for contrast, weight in bookings:
                operators = law.seam_kraus(seam, contrast)
                for ca, cb in ((0, 0), (0, 1), (1, 0)):
                    sa, sb = slice(3 * ca, 3 * ca + 3), slice(3 * cb, 3 * cb + 3)
                    returned = np.zeros_like(post)
                    returned[sa, sb] = np.einsum(
                        "ij,kl,jl...->ik...",
                        operators[ca][sa, sa],
                        operators[cb][sb, sb],
                        post[sa, sb],
                        optimize=True,
                    )
                    back = np.moveaxis(returned, (0, 1), (a, b))
                    total += (weight / 5) * read_modes(outputs, back, wind)
    return total


def settings(cell):
    port, ring, stocks = recovered(cell)
    basis, outputs = instruments(stocks)
    for wind in WINDS:
        wave = (FOURIER[:, 0] + FOURIER[:, wind % 5]) / math.sqrt(2)
        state = (wave @ basis).reshape([6] * 5)
        measured = {}
        measured["parked"] = read_modes(outputs, state, wind)
        for name, visibility in (("native", 1), ("weak", 0.6)):
            measured[name] = flight(
                stocks, ring, state, abs(wave) ** 2, wind, outputs, visibility
            )
        plate = measured["native"].copy()
        plate[:, 1] = measured["native"][:, 2]
        plate[:, 2] = -measured["native"][:, 1]
        measured["plate"] = plate
        for arm, readings in measured.items():
            for tag, (keep, x, y) in zip(TAGS, readings, strict=True):
                for quadrature, signed in (("x", x), ("y", y)):
                    p = np.array(
                        [
                            0.6,
                            0.4 * (keep + signed) / 2,
                            0.4 * (keep - signed) / 2,
                            0.4 * (1 - keep),
                        ]
                    )
                    if p.min() < -1e-12 or abs(p.sum() - 1) > 1e-12:
                        raise ArithmeticError("Invalid four-outcome terminal law")
                    p = p.clip(0)
                    yield port, (wind, arm, tag, quadrature), p / p.sum()


def acquire(reference=None):
    raw = (sphere.HERE / "formation.json.gz").read_bytes()
    if hashlib.sha256(raw).hexdigest() != FORMATION:
        raise ValueError("Formation archive differs from registered sources")
    archive = json.loads(gzip.decompress(raw))
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    counts = {}
    responses = {}
    for level, region in archive["levels"].items():
        for cell in region["cells"]:
            if sum(sphere.clock.rest.sphere.first_word(cell)) != 1:
                continue
            for port, (wind, arm, tag, xy), probs in settings(cell):
                key = f"{level}/{cell['cell']}/{port}"
                setting = f"{arm}/{tag}/{wind}/{xy}"
                responses.setdefault(key, {})[setting] = probs.tolist()
                if reference is not None:
                    # Tiny probabilities at dark ports can change whether a
                    # multinomial sampler consumes the next pseudorandom draw.
                    original = reference[key][setting]
                    np.testing.assert_allclose(probs, original, rtol=0, atol=2e-13)
                    probs = original
                counts.setdefault(key, {})[setting] = [
                    rng.multinomial(SHOTS, probs).tolist() for rng in labs
                ]
    if reference is not None:
        assert reference.keys() == responses.keys()
        assert all(
            reference[key].keys() == values.keys() for key, values in responses.items()
        )
    return {
        "formation_sha256": FORMATION,
        "starts_per_lab_setting": SHOTS,
        "seeds": list(SEEDS),
        "order": ["aperture refusal", "plus", "minus", "outside"],
        "sources": counts,
    }, responses


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    response_path = HERE / "responses.json.gz"
    reference = None
    if response_path.exists() or not args.write:
        reference = json.loads(gzip.decompress(response_path.read_bytes()))
    data, generated = acquire(reference)
    if args.write and reference is None:
        response_path.write_bytes(
            gzip.compress(json.dumps(generated, sort_keys=True).encode(), mtime=0)
        )
    path = HERE / "counts.json.gz"
    result = analyze(data)
    if args.write:
        path.write_bytes(
            gzip.compress(json.dumps(data, sort_keys=True).encode(), mtime=0)
        )
        (HERE / "results.json").write_text(json.dumps(result, indent=2) + "\n")
    else:
        if data != json.loads(gzip.decompress(path.read_bytes())):
            raise ValueError("Acquisition differs from archived draws")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
