"""Check the topology compiler against archived geometry and observer records."""

import itertools
import json
import random

import numpy as np
import pytest

from model.experiments.mamenas_visser_formation import dynamic_slice
from model.experiments.mamenas_visser_formation.sphere_slice import certified_gateways
from model.experiments.mamenas_visser_formation.lss202_geometry.topology import (
    LEVEL,
    GatewaySphere,
    Topology,
    build_topology,
    check,
    prove_ports,
)


CENTER = 56601947985446557142046047589214066294664252941931586740751162929564500292164119447400570899889168912278343529357548623758


@pytest.fixture
def protocol():
    # Geometry only consumes the registered face and reciprocal-slot tables.
    geometry = json.loads((check.HERE / "inputs.json").read_bytes())
    return {
        "root_neighbor": geometry["root_neighbors"],
        "root_reciprocal_slot": geometry["root_reverse_slots"],
    }


def test_distinct_ports_matches_interval_exhaustion():
    rng = random.Random(202)
    for _ in range(200):
        scores = []
        for _ in range(3):
            lows = [rng.randrange(40) for _ in range(12)]
            scores.append([(lo, lo + rng.randrange(9)) for lo in lows])
        totals = []
        for labels in itertools.permutations(range(12), 3):
            weights = [scores[row][label] for row, label in enumerate(labels)]
            totals.append(
                (sum(lo for lo, _ in weights), sum(hi for _, hi in weights), labels)
            )
        barrier = max(lo for lo, _, _ in totals)
        possible = [labels for _, hi, labels in totals if hi >= barrier]
        if len(possible) > 1:
            with pytest.raises(ArithmeticError):
                prove_ports(scores)
        else:
            labels, gap = prove_ports(scores)
            assert labels == possible[0]
            assert (
                0
                < gap
                <= barrier - max(hi for _, hi, other in totals if other != labels)
            )


def test_score_intervals_match_archive(protocol):
    inputs = json.loads((check.HERE / "inputs.json").read_bytes())
    archived = check.Sphere(inputs)
    accelerated = GatewaySphere(protocol)
    for owner in (0, CENTER, CENTER + 1, 20 * 4**LEVEL - 1):
        reference = archived.assign(LEVEL, owner)
        rows = accelerated.score_intervals(owner)
        assert [list(row) for row in rows] == reference["score_matrix"]
        if reference["assignment_count"] == 1:
            assert prove_ports(rows)[0] == tuple(p[0] for p in reference["possible"])
        else:
            with pytest.raises(ArithmeticError):
                prove_ports(rows)


def test_saved_extension_preserves_observer_records(tmp_path, protocol):
    small, _ = build_topology(protocol, CENTER, 2)
    receipt = tmp_path / "topology.npz"
    small.save(receipt)
    from_disk = Topology.load(receipt)
    extended, info = build_topology(protocol, CENTER, 5, previous=from_disk)
    rebuilt, _ = build_topology(protocol, CENTER, 5)
    assert info["reused_certificates"] == len(from_disk.owners)
    assert extended.digest() == rebuilt.digest()
    layout = extended.as_slice()
    reference = dynamic_slice.build_slice(
        protocol, LEVEL, CENTER, 5, certified_gateways(protocol, LEVEL)
    )
    assert layout.owners == reference.owners
    np.testing.assert_array_equal(layout.distance, reference.distance)
    assert layout.links.keys() == reference.links.keys()
    for key in layout.links:
        np.testing.assert_array_equal(layout.links[key], reference.links[key])
    draw = dynamic_slice.wide_draws(LEVEL)
    for arm in dynamic_slice.ARMS:
        expected = dynamic_slice.evolve(reference, LEVEL, 2, 3, draw, arm)
        actual = dynamic_slice.evolve(layout, LEVEL, 2, 3, draw, arm)
        assert actual["owners"] == expected["owners"]
        for field in ("words", "sign_banks", "click_words"):
            np.testing.assert_array_equal(actual[field], expected[field])
