import json

import numpy as np
import pytest

from model.experiments.mamenas_visser_family_measurements.family_hypotheses.charged_leptons import (
    __main__ as source,
    detector,
)
from ...observer_metrology.decay_products.__main__ import completions
from .__main__ import HERE, CHARTS, Service, calibrations
from .verify import verify


def test_one_visit_against_the_source_with_complete_refusals():
    returns = source.source_words(json.loads(source.PRIOR.read_bytes()))
    for donor in CHARTS:
        menu, _ = detector.mode_menu(returns[donor], source.source.OMEGA, True)
        starts = [(2, 0), (1, 0), (1, 259)]
        for receiver in CHARTS:
            old, _ = detector.passive(returns[receiver], menu, starts)
            new = Service(returns[receiver], menu)
            for exposure, panel in old.items():
                for col, start in enumerate(starts):
                    outcome = new.outcomes(*start, exposure)
                    for flag, column in (("K", panel.kept), ("R", panel.refused)):
                        table = np.zeros_like(column[:, :, col])
                        for (f, q, b), p in outcome.items():
                            if flag == f:
                                table[q, b] = p
                        np.testing.assert_allclose(table, column[:, :, col], atol=1e-10, rtol=0)


def test_particle_charge_and_mass_alternatives_admit_the_same_coherent_branch():
    for energy in (0.040164480355, 0.040189943174):
        models = completions(energy)
        measured = []
        for position, particles in enumerate(models.values(), start=1):
            # The shared vacuum and four alternative physical product labels
            # furnish isometries of the same two accessible source channels.
            embedding = np.eye(5, dtype=complex)[:, [0, position]]
            np.testing.assert_array_equal(embedding.conj().T @ embedding, np.eye(2))
            angles = (0.13, -0.29, 0.41)
            branches = [(np.cos(a)*np.eye(2) + 1j*np.sin(a)*np.array([[0, 1], [1, 0]]))
                        for a in angles]
            branches.insert(1, np.diag([0.0, 1.0]))
            original = np.array([1, 0], dtype=complex)
            extended = embedding @ original
            for k in branches:
                original = k @ original
                extended = embedding @ k @ embedding.conj().T @ extended
                np.testing.assert_allclose(extended, embedding @ original, rtol=0, atol=1e-15)
            assert abs(sum(x[0] for x in particles)-energy) < 1e-15
            measured.append((len(particles), max(x[2] for x in particles),
                             max(abs(x[3]) for x in particles)))
        assert len(set(measured)) == 4


def test_clocks_must_resolve_the_difference_and_share_the_local_tape():
    archive = json.loads((source.HERE / "results.json").read_bytes())
    lines = {"L12": 259, "L13": 259}
    calibrations(archive, lines)
    labs = archive["readings"]["L12"]["stations"]
    labs[0]["accepted_clock_opportunities"]["192"] += 1
    with pytest.raises(ValueError, match="reference tape"):
        calibrations(archive, lines)
    labs[0]["accepted_clock_opportunities"]["192"] -= 1
    labs[0]["standing"] = archive["readings"]["L13"]["stations"][0]["standing"]
    with pytest.raises(ValueError, match="separation"):
        calibrations(archive, lines)


def test_detector_has_two_clicks_on_a_second_material_input():
    count, error = verify()
    assert count > 100 and error < 4e-6
    receipt = json.loads((HERE / "results.json").read_bytes())
    for chart in CHARTS:
        base = f"{chart}/{chart}/{chart}/192/"
        assert receipt["panels"][base+"reload"]["events"]["both_up"]["p"] > 0.008
        assert receipt["panels"][base+"retained"]["events"]["both_up"]["p"] == 0.0
