import gzip
import json
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from . import __main__ as meter


def test_all_inputs_and_effects_are_informationally_complete():
    names, rays = meter.preparations()
    gram = meter.probabilities(rays, [np.eye(6)])
    assert len(set(names)) == 36
    assert np.linalg.matrix_rank(gram, tol=1e-10) == 36
    operators = law.seam_kraus((0, 1), math.sqrt(2))
    reads = meter.probabilities(rays, operators)
    for i, j in ((0, 10), (15, 14), (12, 26), (28, 31), (25, 21)):
        specimen = np.outer(rays[i], rays[i].conj())
        receiver = np.outer(rays[j], rays[j].conj())
        direct = law.probability(law.channel(operators, specimen), receiver)
        np.testing.assert_allclose(reads[i, j], direct, atol=6e-14)


def test_shared_sector_meters_and_port_witnesses():
    _, rays = meter.preparations()
    baseline = meter.probabilities(rays, [np.eye(6)])
    geometry = meter.exact_cell()
    for p, (a, b) in enumerate(geometry["two_same_orientation_neighbours_per_port"]):
        assert a != b and (a < p) == (b < p)
        for neighbor in (a, b):
            edge = tuple(sorted((p, neighbor)))
            for s in (0.0, 0.33, math.sqrt(2)):
                response = meter.probabilities(rays, law.seam_kraus(edge, s))
                for receiver in (slice(0, 3), slice(3, 6)):
                    np.testing.assert_allclose(response[:, receiver].sum(1),
                                               baseline[:, receiver].sum(1), atol=2e-13)


def test_port_reduction_from_every_saved_binomial_bank():
    results = json.loads((meter.HERE / "results.json").read_bytes())
    data = json.loads(gzip.decompress((meter.HERE / "counts.json.gz").read_bytes()))
    assert data["edge_order"] == [list(e) for e in meter.EDGES]
    for lab, raw in zip(results["labs"], data["labs"], strict=True):
        assert lab["booking"]["admitted"] + lab["booking"]["refused"] == meter.SHOTS
        assert lab["opposite_sector_yes"] == 0
        idle = np.array(raw["idle"])
        for i, port in enumerate(lab["ports"]):
            banks = [np.array(a) for e, a in zip(data["edge_order"], raw["native_by_edge"], strict=True)
                     if i in e]
            assert meter.spectrum(banks, idle)["rank_lower"] == port["full"]["rank_lower"] == 34
            assert port["one_seam"]["rank_lower"] == 30
            assert port["turn_disabled"]["rank_lower"] == 18
