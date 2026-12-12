"""Change active star number at fixed source locations, total load and area."""

import argparse
import json
from math import sqrt

import numpy as np
from scipy.linalg import hadamard

from .star_response import (
    COUNT,
    HERE,
    RATE,
    T,
    chart,
    places,
    require,
    rounded,
    susceptibility,
    voltages,
)


def labels():
    """Multiplication by all 255 nonzero elements of the binary field."""
    data = np.arange(COUNT)
    out = []
    for _ in range(COUNT - 1):
        out.append(data)
        double = data << 1
        data = np.where(double & 256, double ^ 0x11D, double)
    sequences = np.array(out)
    require(
        np.all(np.sort(sequences, axis=1) == np.arange(COUNT))
        and np.all(np.sort(sequences[:, 1:], axis=0) == np.arange(1, COUNT)[:, None]),
        "Unbalanced relabeling",
    )
    return sequences


def trial(fields, volt, triples, labels, k):
    """Compare all block offsets and orientations, including the complement."""
    n = len(fields)
    codes = hadamard(k)[1:].astype(float)
    count = len(labels) * (COUNT // k) * (k - 1)
    occupancies = np.zeros((COUNT, COUNT), dtype=int)
    total = np.zeros((n, n))
    for i in range(0, len(labels), 8):
        # Only these k disjoint stars are charged. The omitted complement
        # yields the same work with both home and test branches reversed.
        blocks = labels[i : i + 8].reshape(-1, k)
        # Each pair occurs together equally often. On an active block the
        # off-diagonal sign covariance is -1/(k-1).
        np.add.at(occupancies, (blocks[:, :, None], blocks[:, None, :]), 1)
        f = (fields[:, :, blocks] @ codes.T).reshape(n, 3, -1)
        norms = np.linalg.norm(f, axis=1, keepdims=True)
        unit = np.divide(f, norms, out=np.zeros_like(f), where=norms > 1e-12)
        total += unit.reshape(n, -1) @ f.reshape(n, -1).T
    require(
        np.all(
            occupancies
            == np.full_like(occupancies, k - 1) + np.eye(COUNT, dtype=int) * (COUNT - k)
        ),
        "Not pair-uniform",
    )
    angular = T / sqrt(6) * total / count
    h, x, y, _ = triples.T
    contrast = angular[h, x] - angular[h, y]
    # Exact field covariance for this finite ensemble. The actual three
    # positive tips shift the compressed energy by -3 per positive hub.
    centered = fields.reshape(n, -1)
    weak = (k / (COUNT - 1)) * susceptibility() * T**2 / 6 * (centered @ centered.T)
    energy = RATE * (
        3 * k / (COUNT - 1) * (np.trace(volt) - volt.sum() / COUNT) - 3 * k / 2
    )
    require(energy > 0, "Negative electric energy")
    return dict(
        active=k,
        sign_cases_including_repetitions=2 * count,
        angular_mean=float(contrast.mean()),
        angular_mean_div_sqrt_k=float(contrast.mean() / sqrt(k)),
        within_sample_fraction_inward=float(np.mean(contrast > 1e-10)),
        weak_ground_mean=float((weak[h, x] - weak[h, y]).mean()),
        field_energy=float(energy),
        field_energy_per_active=float(energy / k),
    )


def run():
    g, m, sources, probes, arms, triples, _, _ = places()
    plan = labels()
    result = {}
    for name, mode in (("registered", m), ("full", np.ones_like(m))):
        v = voltages(g, mode, sources, probes, arms, complete=True)
        fields = v[probes, None, :] - v[arms]
        fields -= fields.mean(axis=2, keepdims=True)
        result[name] = [
            trial(fields, v[sources], triples, plan, k) for k in (2, 8, 32, 128, 256)
        ]
    return rounded(
        dict(
            manifest=chart.manifest(),
            source_bank="star-response.json",
            fixed_single_stock_load=len(g),
            panels=result,
        )
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if cli.parse_args().verify:
        require(
            data == (HERE / "sign-density.json").read_text(),
            "Different occupancy comparison",
        )
        print("Verified activating balanced subsets of the 256 stars")
    else:
        print(data, end="")
