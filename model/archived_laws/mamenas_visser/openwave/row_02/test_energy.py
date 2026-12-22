import copy
import json
from itertools import product

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser import candidate as mv
from model.candidate_laws.mamenas_visser.openwave.row_02.__main__ import HERE, checks, main
from model.candidate_laws.mamenas_visser.openwave.row_02.acquisition import (
    SHOTS, analyzers, geometry, mode_frame, projector,
)
from model.candidate_laws.mamenas_visser.openwave.row_02.spectroscopy import GOLDEN_SQUARE


@pytest.fixture(scope="module")
def receipt():
    return json.loads((HERE / "results.json").read_text())


def test_source_address_selection_is_native_on_an_actual_coherent_source(receipt):
    # Use a two-port subexperiment where a full coherent input fits without compression.
    zero, one = np.eye(6)[[0, 3]]
    launch = (np.kron(zero, one) + np.kron(one, zero)) / np.sqrt(2)
    density = projector(launch)
    joint = mv.pair_kraus(mv.seam_kraus((0, 1), 1.25))
    chances = [np.trace(op @ density @ op.conj().T).real for op in joint]
    np.testing.assert_allclose(chances, [0, .5, .5, 0], atol=1e-13)
    output = mv.channel(joint, density)
    coherence = np.kron(mv.SECTORS[0], mv.SECTORS[1]) @ output @ np.kron(mv.SECTORS[1], mv.SECTORS[0])
    np.testing.assert_allclose(coherence, 0, atol=1e-13)
    mixed = np.kron(np.eye(6)/6, np.eye(6)/6)
    np.testing.assert_allclose([np.trace(op @ mixed @ op.conj().T).real for op in joint], [.25]*4)
    tables = receipt["return"]["source_tables"]
    for name, weight in (("one_excess", 1), ("one_vacancy", 11), ("two_independent_excesses", 2), ("bulk", 0)):
        words = tables[name]["words"]
        assert sum(w["draws"] for w in words) == SHOTS
        assert all(w["sector_word"].count("1") == weight and w["sector_word"] == w["repeat_word"] for w in words)
    assert receipt["return"]["two_source_placements_by_distance_1_2_3"] == [12, 18, 6]


def test_joint_receiver_matches_full_two_port_kraus_evolution(receipt):
    # Full joint density, common physical address frames, and four signed effects.
    # This route does not use the product of the two terminal histograms.
    edge = (0, 1)
    _, antipodes, _, _ = geometry()
    b = int(antipodes[0])
    other = (b, min(v for e in mv.LABELLING if b in e for v in e if v != b))
    s = np.sqrt(receipt["standard_swap_booking"]["phi_estimate"])
    a0, a1 = mode_frame(edge, 1, s)
    b0, b1 = mode_frame(other, 1, s)
    joint = projector(np.kron(a0 + a1, b0 + b1) / 2)
    operators = [np.kron(a, z) for a, z in product(mv.seam_kraus(edge, s), mv.seam_kraus(other, s))]
    for _ in range(4):
        joint = mv.channel(operators, joint)
    banks = receipt["labs"][0]["phase_banks"]["separated"]["appointments"]["4"]["banks"]
    for h, j in product("XY", repeat=2):
        probability = [[mv.probability(joint, np.kron(x, y)) for y in analyzers(b0, b1, j)]
                       for x in analyzers(a0, a1, h)]
        bank = banks[h+j]
        np.testing.assert_allclose(probability, bank["probability"], rtol=0, atol=1e-10)
        assert np.sum(bank["draws"]) + sum(bank["draws_at_distances_1_and_2_outside_antipodal_bank"]) == SHOTS


def test_all_physical_nonzero_seam_gaps_and_gauge():
    golden = np.sqrt(GOLDEN_SQUARE)
    for seam in mv.LABELLING:
        for edge in (seam, seam[::-1]):
            for s in (.125, 1, np.sqrt(2)):
                ops = mv.seam_kraus(edge, s)
                for k, eta in enumerate((golden, 1/golden)):
                    axial, circular = mode_frame(edge, k, s)
                    g = mv.THETA * eta * s * np.sqrt(1+s*s/4)/2
                    np.testing.assert_allclose(ops[k] @ axial, axial, atol=1e-12)
                    np.testing.assert_allclose(ops[k] @ circular, np.exp(1j*g)*circular, atol=1e-12)
                    np.testing.assert_allclose(ops[k] @ circular.conj(), np.exp(-1j*g)*circular.conj(), atol=1e-12)
                    # Equality of a complete branch superoperator, including reference extensions.
                    phase_shifted = np.exp(1j*(k+1)*.71) * ops[k]
                    np.testing.assert_allclose(np.kron(phase_shifted.conj(), phase_shifted),
                                               np.kron(ops[k].conj(), ops[k]), atol=1e-12)


def test_independent_readers_and_falsifiers(receipt, tmp_path, monkeypatch):
    assert checks(receipt) == []
    for lab in receipt["labs"]:
        lines = lab["comparisons"]
        assert not lines["vacancy"]["compatible_with_one_percent_conjugate_mass_band"]
        assert lines["vacancy_with_equal_gap_control"]["compatible_with_one_percent_conjugate_mass_band"]
        assert lines["one_stock_detuned"]["interval_keV"][0] > lines["separated"]["interval_keV"][1]
        low = lab["phase_banks"]["reverse_helicity"]["rate"]["4"]["interval"]
        assert low[0] <= -lab["phase_banks"]["excess"]["rate"]["4"]["computed_radians_per_tick"] <= low[1]
    failed = copy.deepcopy(receipt)
    failed["labs"][0]["comparisons"]["vacancy"]["computed_energy_keV"] = 511
    failed["formation"]["registered_quarter_turn"]["Y"]["probability"] = [[0, .5, 0], [0, .5, 0]]
    assert len(checks(failed)) >= 2
    monkeypatch.setattr(main.__module__ + ".run", lambda: failed)
    with pytest.raises(SystemExit) as exc:
        main(["--record", str(tmp_path / "rejected.json")])
    assert exc.value.code != 0 and not (tmp_path / "rejected.json").exists()
