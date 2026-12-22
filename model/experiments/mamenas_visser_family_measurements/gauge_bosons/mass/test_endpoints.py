"""Independent energy-variance and reading checks for the two native endpoints."""
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_family_measurements.gauge_bosons.mass import multiplicity as experiment

R = json.loads((Path(__file__).with_name("endpoint_weights.json")).read_bytes())


def test_product_and_coherent_records_resolve_distinct_hypotheses():
    measured = R["PDG"]["held_W_GeV"]
    for row in R["rows"]:
        for sector, readings in enumerate(row["records_by_sector"]):
            p, p_independent, p_coherent = experiment.probabilities(row["booked_phi"], sector)
            np.testing.assert_allclose(p_independent, p*p, atol=2e-12)
            np.testing.assert_allclose(p_coherent, (2*p-1)**2, atol=2e-12)
            g = 2*np.arccos(np.sqrt(p))
            for arm, multiplier in zip(experiment.ARMS, (1, np.sqrt(2), 2), strict=True):
                _, lo, hi = readings[arm]["twice_rms_energy_spread"]
                assert lo <= multiplier*g <= hi
        hypotheses = row["assignments_strong__weak"]
        h = hypotheses["one_endpoint__independent_pair"]["W_GeV_central_Z"]
        assert 80.22 < h[1] <= R["geometric_Z_anchored_W_GeV"]["single_independent"] <= h[2] < 80.24
        assert h[2] < measured-5*R["PDG"]["held_W_one_sigma_GeV"]
        for case in ("independent_pair__independent_pair", "one_endpoint__one_endpoint"):
            assert hypotheses[case]["W_GeV_central_Z"][1] > 85


def test_sum_variance_in_product_and_cat():
    # In this two-level subspace, E|0>=0, E|1>=1; all moments below are exact in gap units.
    h = np.diag([0, 1, 1, 2])
    single = np.array([1, 0, 1, 0])/np.sqrt(2)
    independent = np.ones(4)/2
    coherent = np.array([1, 0, 0, 1])/np.sqrt(2)
    for state, variance in zip((single, independent, coherent), (.25, .5, 1), strict=True):
        assert abs(np.vdot(state, h@h@state)-np.vdot(state, h@state)**2-variance) < 1e-12

