import gzip
import hashlib
import json
from functools import reduce

import numpy as np

from . import __main__ as experiment
from . import instrument as m


def test_actual_five_port_product_restricts_to_the_measured_diagonal_code():
    stock = json.loads(experiment.SOURCES.read_bytes())
    selected = [row for _, _, row in m.select(stock["cells"]) if row]
    assert len(selected) == 36
    row, _, ports = selected[0]
    tape = m.sphere.steps(row)
    actual = [m.rest.material(tape, p, 0, np.sqrt(2))[0] for p in ports]
    frames = [m.rest.modes(w)[:2] for w in actual]
    background = [axis for axis, _ in frames]
    basis = [reduce(np.kron, background)]
    for site in range(m.N):
        for sign in range(2):
            local = background.copy()
            local[site] = frames[site][1][:, sign]
            basis.append(reduce(np.kron, local))
    isometry = np.column_stack(basis)
    turns, _ = m.material(row, ports)
    expected = np.diag(np.r_[1, turns.ravel()])
    np.testing.assert_allclose(
        reduce(np.kron, actual) @ isometry, isometry @ expected, atol=3e-13
    )


def test_different_windings_and_native_readings_at_arbitrary_times():
    phases = np.array([0.8, -0.1, 0.3, 2.1, 0.0])
    turns = np.exp(-1j * phases[:, None] * m.SIGNS)
    for arm in ("native", "shift"):
        step = m.coherent_word(turns, phases, arm)
        for t in (1, 2, 5, 17):
            for h, spin in enumerate((m.PLUS, m.MINUS)):
                reference = m.winding(0, spin)
                stationary = np.vdot(
                    reference, np.linalg.matrix_power(step, t) @ reference
                )
                for w in range(5):
                    src = m.winding(w, spin)
                    coeff = np.vdot(src, np.linalg.matrix_power(step, t) @ src)
                    phase = (
                        1
                        if arm == "native"
                        else np.exp(-2j * np.pi * w * t * m.SIGNS[h] / m.N)
                    )
                    np.testing.assert_allclose(coeff, phase * stationary, atol=2e-13)


def test_classical_shifts_copy_positions_and_erase_the_complementary_return():
    angles = np.arange(5) * 0.31
    step = m.coherent_word(
        np.exp(-1j * angles[:, None] * m.SIGNS), angles, "compensated"
    )
    source = m.winding(2, m.PLUS)
    coherent = m.output_word(step, 2, False, source)
    recorded = m.output_word(step, 2, True, source)
    np.testing.assert_allclose(recorded, np.diag(coherent.diagonal()), atol=1e-14)
    assert np.linalg.norm(coherent[1:, 0]) > 0.49
    localized = np.eye(10)[:, 0]
    assert (
        2 * m.output_word(step, 2, True, localized)[1:, 1:].diagonal().real
    ).argmax() == 4


def test_measured_gap_and_held_momentum_beat_are_joined_to_actual_counts():
    result = json.loads((experiment.HERE / "results.json").read_bytes())
    counts = gzip.decompress((experiment.HERE / "counts.json.gz").read_bytes())
    assert hashlib.sha256(counts).hexdigest() == result["histograms_sha256"]
    assert len(result["rings"]) + len(result["selection_refusals"]) == 40
    assert len(json.loads(counts)) == 36
    for ring in result["rings"]:
        for lab in ring["labs"]:
            native = lab["arms"]["native"]
            assert native["scheduled_local_spectrum"]["max_error_in_bounds"] < 1
            assert max(p["other_site"] for p in native["positions"]) == 0
            if ring["detailed"]:
                for arm, gap in (("compensated", 0.0), ("gapped", 0.23)):
                    row = lab["arms"][arm]["mass_in_seam_word_units"]
                    for interval in ("standing_interval", "moving_gap_interval"):
                        assert row[interval][0] <= gap <= row[interval][1]
                    assert row["held_agrees"]
