"""Independent raw-stock generator and finite-record checks for the released singlet."""

import json
from fractions import Fraction
from itertools import permutations

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS
from model.candidate_laws.reciprocal_seam.openwave.row_26.neutral_composite_release import composite as body


def test_equal_mean_source_work_on_the_disjoint_circuit():
    panels = json.loads((body.HERE / "source.json").read_bytes())["panels"]
    release = json.loads((body.HERE / "composite.json").read_bytes())["filtered_composite"]
    intervals = {}
    for circuit in ("rim", "reference"):
        work = [Fraction(panels[f"{circuit}/{f}"]["deposited_electric_work"]) for f in (1, -1)]
        assert sum(work) / 2 == Fraction(5, 9)
        assert (work[0] == work[1]) == (circuit == "rim")
        arms = [release[f"t8/{circuit}/g1/f{f:+d}"]["coherent_reread"]["translated_line"]
                for f in (1, -1)]
        intervals[circuit] = np.mean([a["mean_interval_trillionths"] for a in arms], axis=0)
    assert intervals["rim"][1] < intervals["reference"][0]

    # The disjoint writer brackets each target writer in bare work. Both
    # disjoint recoveries exceed both target recoveries, excluding a single
    # monotone function of bare work at these three measured energies.
    for f in (1, -1):
        target_work = panels[f"rim/{f}"]["work_interval_billionths"]
        assert panels["reference/-1"]["work_interval_billionths"][1] < target_work[0]
        assert target_work[1] < panels["reference/1"]["work_interval_billionths"][0]
        target = release[f"t8/rim/g1/f{f:+d}"]["coherent_reread"]["translated_line"]
        for g in (1, -1):
            reference = release[f"t8/reference/g1/f{g:+d}"]["coherent_reread"]["translated_line"]
            assert target["mean_interval_trillionths"][1] < reference["mean_interval_trillionths"][0]


def test_archived_acquisitions_require_integer_counts():
    for invalid in ([0.9, body.SHOTS], [False, body.SHOTS], ["0", body.SHOTS], [-1, body.SHOTS + 1]):
        with pytest.raises(ValueError, match="stock-count inventory"):
            body.stock_counts(invalid, 2)
    with pytest.raises(ValueError):
        body.check_record([1], [True], "receipt")
    assert body.stock_counts([0, body.SHOTS], 2).tolist() == [0, body.SHOTS]


def test_only_rounded_interval_endpoints_admit_one_last_place():
    path = "receipt/dipole/mean_interval_trillionths"
    body.check_record([-101, 205], [-100, 204], path)
    for invalid in ([-99, 205], [-101.0, 205], [205, -101], [-101]):
        with pytest.raises(ValueError):
            body.check_record([-101, 205], invalid, path)
    with pytest.raises(ValueError):
        body.check_record([101, 205], [100, 206], "receipt/counts")


def test_continuous_contiguity_monitor_prevents_translation():
    labels, prefix, base, launch = body.release_basis()
    width = len(body.filter_meter.SOURCE)
    dim = len(launch) // len(labels)
    blocks = [np.repeat((labels[:, j:j + width] != 0).all(axis=1), dim) for j in range(3)]
    # A nonuniform diagonal source exercises the shared open-path topology.
    h = body.release_hamiltonian(prefix, base, np.arange(body.WIDTH - 1), 1)
    for j in range(len(blocks)):
        for k in range(j):
            assert h[blocks[j]][:, blocks[k]].count_nonzero() == 0

    lines = body.translated_lines(labels, launch)
    occupied_sum = np.repeat((labels != 0) @ np.arange(body.WIDTH), dim)
    row, col = h.nonzero()
    assert np.abs(occupied_sum[row] - occupied_sum[col]).max() == 1
    home, = np.unique(occupied_sum[blocks[1]])
    for direction in (-1, 1):
        v = launch.copy()
        for step in range(1, width + 1):
            # Only paths displacing one stock index at every exchange can
            # reach the neighbouring block in exactly eight exchanges.
            v = h @ v
            v[occupied_sum != home + direction * step] = 0
        expected = (-0.5)**width * lines[1 + direction].ravel()
        np.testing.assert_allclose(v, expected, rtol=0, atol=1e-14)


def test_singlet_generator_against_all_113400_dressed_words():
    labels, prefix, base, initial = body.release_basis()
    _, _, _, _, _, lift, _, _ = body.filter_meter.make_registers()
    colour = lift[:90, :5].toarray()
    orders = np.array(sorted(set(permutations(body.INPUT))), dtype=np.int64)
    words = np.repeat(labels, len(orders), axis=0)
    words[words == 1] = np.tile(orders, (len(labels), 1)).ravel()
    # Every complete colour word has a distinct base-seven address.
    address_weights = 7 ** np.arange(body.WIDTH)
    addresses = words @ address_weights
    order = np.argsort(addresses)
    assert len(np.unique(addresses)) == 113400
    fields = np.array(CHARGE_THIRDS)[words].cumsum(axis=1)[:, :-1]
    reference = np.arange(9) - 4
    load = (words != 0).astype(int)
    diag = 8 * np.square(np.diff(load, axis=1)).sum(axis=1)
    diag = diag + np.square(fields + reference).sum(axis=1) / 18
    v = np.random.default_rng(26).normal(size=(len(labels), 5))
    full = (v @ colour.T).ravel()
    raw = diag * full
    for j in range(9):
        swapped = addresses + (words[:, j + 1] - words[:, j]) * (address_weights[j] - address_weights[j + 1])
        peers = order[np.searchsorted(addresses[order], swapped)]
        assert np.array_equal(addresses[peers], swapped)
        raw += (full - full[peers]) / 2
    projected = (base @ v.ravel()).reshape(v.shape)
    projected += np.square(prefix + reference).sum(axis=1)[:, None] * v / 18
    np.testing.assert_allclose(raw, (projected @ colour.T).ravel(), atol=1e-12)
    assert initial.size == 6300


def test_translated_filter_rejects_an_orthogonal_contiguous_singlet():
    labels, _, _, initial = body.release_basis()
    lines = body.translated_lines(labels, initial)
    first = lines[0]
    # Keep the occupied support and project out its entire accepted line.
    trial = np.zeros_like(first)
    trial[np.argmax(abs(first[:, 0])), 0] = 1
    trial -= np.vdot(first, trial) * first
    trial /= np.linalg.norm(trial)
    accepted = body.filter_readout(first, body.probabilities(first), labels, lines, "pure-line")
    rejected = body.filter_readout(trial, body.probabilities(trial), labels, lines, "other-line")
    assert accepted["counts"] == [body.SHOTS, 0, 0, 0, 0, 0, 0]
    assert rejected["counts"] == [0, body.SHOTS, 0, 0, 0, 0, 0]


def test_held_releases_resolve_electric_response_and_leave_direction_open():
    data = json.loads((body.HERE / "composite.json").read_bytes())
    bank = data["filtered_composite"]
    for gain in (1, 0.5):
        section = f"t8/rim/g{gain}/"
        blank = bank[section + "f+0"]["coherent_reread"]["translated_line"]
        for polarity in ("f+1", "f-1"):
            observed = bank[section + polarity]["coherent_reread"]
            assert observed["translated_line"]["mean_interval_trillionths"][1] < blank["mean_interval_trillionths"][0]
            lo, hi = observed["signed_translated_line"]["mean_interval_trillionths"]
            assert lo < 0 < hi
    for f, sign in ((1, -1), (-1, 1)):
        meter = bank[f"t8/one_edge/g1/f{f:+d}"]["meters"]["occupied_sum_minus_launch"]
        assert all(sign * x > 0 for x in meter["mean_interval_trillionths"])
    labels, prefix, base, v = body.release_basis()
    blank = body.probabilities(body.evolved_amplitudes(prefix, base, v, 0, 0, 2))
    for _, _, field in body.source_settings():
        np.testing.assert_array_equal(blank, body.probabilities(body.evolved_amplitudes(prefix, base, v, field, 0, 2)))
    _, fields, h = body.point_basis()
    upper = np.eye(body.WIDTH)[4]
    bare = body.probabilities(body.evolved_amplitudes(fields, h, upper, 0, 1, 2))
    for _, gain, field in body.source_settings():
        pp = body.probabilities(body.evolved_amplitudes(fields, h, upper, field, gain, 2))
        np.testing.assert_allclose(pp, bare, atol=1e-14)
