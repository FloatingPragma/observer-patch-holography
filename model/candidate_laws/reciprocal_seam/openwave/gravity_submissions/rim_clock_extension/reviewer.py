"""Cross-check the rim clock with direct evolution and the independent native chamber implementation."""

import argparse
from fractions import Fraction
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
import sympy as sp

from ...row_27.tagged_clock_survey.material_scattering import experiment as scattering


def verify(archive=None):
    if not __debug__:
        raise ValueError("replay requires assertions")
    here = Path(__file__).resolve().parent
    doc = json.loads((here / "result.json").read_bytes())
    fixture, owners, edges, words, h, _, selectors = scattering.meter.chamber(archive)
    assert (
        fixture["manifest_sha256"] == doc["manifest_sha256"]
        and owners[2:] == doc["guarded_owners"]
    )
    n = len(words)
    action = np.array(h, dtype=float)
    rim = action[:2, :2]
    gap = np.ptp(np.linalg.eigvalsh(rim))
    turn = expm(-1j * np.pi * rim / gap)
    beta0 = np.log((1 + 1 / np.sqrt(5)) / (1 - 1 / np.sqrt(5))) / gap
    isolated = expm(-beta0 * rim)
    isolated /= isolated.trace()
    assert np.allclose(isolated, [[0.4, 0.2], [0.2, 0.6]]) and np.allclose(
        turn @ isolated @ turn.conj().T, isolated
    )
    for key, beta in (("1/8", 1 / 8), ("1/4", 1 / 4), ("isolated_thermometer", beta0)):
        whole = expm(-beta * action)
        conditional = whole[:2, :2]
        probability = conditional.trace() / whole.trace()
        conditional = conditional / conditional.trace()
        diff = (turn @ conditional @ turn.conj().T - conditional)[0, 0].real
        read = doc["example_guarded_readouts"][key]
        assert abs(probability - read["acceptance"]) < 1e-9
        assert abs(diff - read["change_in_opening_A_after_half_turn"]) < 1e-9
    selector_doc = json.loads(
        (
            scattering.meter.HERE.parent / "released_source/central-variance.json"
        ).read_bytes()
    )
    totals = []
    for source in (selector_doc, selector_doc["independent_comparison"]):
        signed = sp.Matrix(
            [
                sp.Rational(source["selector_weights"].get(str(i), "0"))
                for i in range(selectors.cols)
            ]
        )
        totals.append(
            [
                float(
                    (
                        h.diagonal()
                        * selectors
                        * signed.applyfunc(lambda x: max(sign * x, 0))
                    )[0]
                )
                for sign in (1, -1)
            ]
        )
    levels, frame = np.linalg.eigh(action)
    detector = np.array([float(Fraction(int(flux[0]) ** 2, 18)) for _, flux in words])
    scores = (frame**2).T @ detector
    bank = json.loads((here.parent / "chamber_reference/result.json").read_bytes())[
        "receiver"
    ]
    for i, read in enumerate(doc["energy_matched_receiver"]):
        energy = (totals[0][i] + 2 * totals[1][i]) / 3
        assert abs(energy - read["mean_action"]) < 1e-9 and len(levels) == n

        def thermal(beta):
            p = np.exp(-beta * (levels - levels[0]))
            return p / p.sum()

        beta = brentq(lambda b: thermal(b) @ levels - energy, -1, 1)
        assert read["beta_interval"][0] < beta < read["beta_interval"][1]
        prediction = thermal(beta) @ scores
        counts = bank["comparisons"]["weighed"]["counts"][i]
        observed = sum(
            Fraction(s) * k for s, k in zip(bank["scores"], counts, strict=True)
        ) / sum(counts)
        assert (
            read["gibbs_score_interval"][0]
            < prediction
            < read["gibbs_score_interval"][1]
        )
        low, high = read["held_score_99"]
        assert low < observed < high and prediction < low
    print(
        "Native action, guarded half-turn, isolated null, energy thermometers and both held receiver discrepancies reproduced."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    verify(parser.parse_args().archive)
