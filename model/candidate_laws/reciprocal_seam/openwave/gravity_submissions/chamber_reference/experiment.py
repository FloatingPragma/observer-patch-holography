"""Certify two reachable thermal references and compare the same chamber at receiver 203."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np
import sympy as sp

from .certificate import certify
from ...row_26.tagged_mass_response.released_source import central_variance
from ...row_27.tagged_clock_survey.material_scattering import experiment as scattering

HERE = Path(__file__).resolve().parent
PIN = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"
Q = sp.Rational
COPIES = 2**26


def reference_readout(h, settings, recipes, marks, decoder):
    # Generate from the rounded preparation, independently of any target Gibbs populations.
    _, vectors = np.linalg.eigh(np.asarray(h, dtype=float))
    columns = []
    for setting in settings:
        if isinstance(setting, int):
            columns.append(vectors[setting] ** 2)
        else:
            _, i, j, sign = setting
            columns.append((vectors[i] + sign * vectors[j]) ** 2 / 2)
    bins = sorted(decoder)
    binning = np.array([[m == b for m in marks] for b in bins], dtype=float)
    scores = np.array([float(decoder[b]) / 18 for b in bins])
    rng = np.random.default_rng(20261209204)
    banks = {}
    for beta, recipe in recipes.items():
        distribution = np.array(recipe["quotas"]) / recipe["denominator"] @ columns
        probabilities = binning @ ((vectors**2) @ distribution)
        assert abs(1 - sum(probabilities)) < 1e-12
        counts = rng.multinomial(COPIES, probabilities)
        banks[beta] = dict(
            counts=counts.tolist(),
            estimated_square_score=float(
                sum(
                    Q(decoder[b], 18) * int(n)
                    for b, n in zip(bins, counts, strict=True)
                )
                / COPIES
            ),
        )
    difference = (
        banks["1/4"]["estimated_square_score"] - banks["1/8"]["estimated_square_score"]
    )
    radius = float(np.ptp(scores)) * (sqrt(log(200) / COPIES) + 2e-7)
    assert abs(difference) > radius
    return dict(
        seed=20261209204,
        banks=banks,
        contrast_99=[difference - radius, difference + radius],
    )


def receive(geometry, owners, edges, words, h, selectors, settings, recipes):
    higher, equal, energy, _, _ = scattering.source_mixtures(h, selectors)
    decoder, marks = central_variance.instrument(words, owners, edges, geometry)
    bins = sorted(decoder)
    scores = [Q(decoder[b], 18) for b in bins]
    rng = np.random.Generator(np.random.PCG64(20261209203))
    radius = float(max(scores) - min(scores)) * (sqrt(log(400) / COPIES) + 2.0e-7)
    comparisons = {}
    for name, pair, predicted in (
        ("weighed", higher, energy),
        ("equal_energy", equal, 0),
    ):
        counts = []
        means = []
        for arm in pair:
            probabilities = [
                sum(w for w, b in zip(arm, marks, strict=True) if b == v) for v in bins
            ]
            assert min(probabilities) >= 0 and sum(probabilities) == 1
            means.append(sum(w * s for w, s in zip(probabilities, scores, strict=True)))
            counts.append(
                rng.multinomial(COPIES, [float(w) for w in probabilities]).tolist()
            )
        assert means[0] - means[1] == predicted
        estimate = sum(
            s * (a - b) / COPIES for s, a, b in zip(scores, *counts, strict=True)
        )
        assert abs(float(estimate - predicted)) < radius
        comparisons[name] = dict(
            source_energy=float(predicted),
            counts=counts,
            estimated=float(estimate),
            simultaneous_99=[float(estimate) - radius, float(estimate) + radius],
            ideal_entropy_slope={
                str(b): float(b * predicted) for b in (Q(1, 8), Q(1, 4))
            },
        )
    return dict(
        observer=203,
        local_mark=5,
        bins=[str(b) for b in bins],
        scores=[str(s) for s in scores],
        virtual_copies_per_arm=COPIES,
        seed=20261209203,
        comparisons=comparisons,
        reference_readout=reference_readout(h, settings, recipes, marks, decoder),
    )


def run(archive=None):
    if not __debug__:
        raise ValueError("Enable assertions for the exact certificate")
    geometry, owners, edges, words, h, swaps, selectors = scattering.meter.chamber(
        archive
    )
    assert geometry["manifest_sha256"] == PIN
    if archive:
        manifest = (
            archive
            / geometry["release"]
            / "observations"
            / geometry["run"]
            / "manifest.json"
        )
        assert sha256(manifest.read_bytes()).hexdigest() == PIN
    settings = json.loads((HERE / "settings.json").read_bytes())
    assert len(settings) == len(words) == 30
    references, bound = certify(h, swaps, settings)
    return dict(
        release=geometry["release"],
        run=geometry["run"],
        manifest_sha256=PIN,
        owners=owners,
        contacts=[[owners[i], owners[j]] for i, j in edges],
        centered_generator_norm_bound=bound,
        reference_settings_sha256=sha256(
            (HERE / "settings.json").read_bytes()
        ).hexdigest(),
        references=references,
        receiver=receive(
            geometry, owners, edges, words, h, selectors, settings, references
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.archive)
    output = HERE / "result.json"
    if args.verify:
        if result != json.loads(output.read_bytes()):
            raise ValueError(
                "Reference quotas or observer readings differ from the receipt"
            )
    else:
        output.write_text(json.dumps(result, indent=2) + "\n")
    print(
        {
            k: v["ideal_entropy_slope"]
            for k, v in result["receiver"]["comparisons"].items()
        }
    )
