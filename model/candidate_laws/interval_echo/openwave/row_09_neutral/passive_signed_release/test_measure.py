"""Independent small-clock and full archived receiver checks."""

import json

import numpy as np
import pytest
from scipy import sparse
from scipy.linalg import expm

from . import measure


def test_finite_clock_from_its_complete_delay_words(monkeypatch):
    period, labels, cutoff = 32, 64, 1.8
    monkeypatch.setattr(measure, "PERIOD", period)
    monkeypatch.setattr(measure, "LABELS", labels)
    h = np.diag([0.0, 0.6, 1.7, 2.8])
    h += np.array(
        [[0, -0.5, 0, 0], [-0.5, 0, -0.2, 0], [0, -0.2, 0, -0.5], [0, 0, -0.5, 0]]
    )
    port = np.array([0, 1, 0, 1])
    rho = np.random.default_rng(8128)
    state = rho.normal(size=(4, 2, 4)) + 1j * rho.normal(size=(4, 2, 4))
    state /= np.linalg.norm(state)
    core, _ = np.linalg.qr(rho.normal(size=(4, 4)))
    audit = measure.timing_effects(sparse.csr_matrix(h), port, cutoff)
    observed = measure.observe(audit, state.ravel(), core)

    values, vectors = np.linalg.eigh(h)
    reference = vectors[:, 0].conj() * (1 - 2 * port)
    bins = np.fft.fftfreq(labels) * period
    low = (bins > 0) & (bins < cutoff)
    explicit = np.zeros_like(observed)
    for i, a in enumerate(core.T):
        for pulse in range(2):
            stock = np.einsum("j,jk->k", a, state[:, pulse, :])
            histories = [
                reference
                @ expm(-2j * np.pi * j * (h - values[0] * np.eye(4)) / period)
                @ stock
                for j in range(labels)
            ]
            clock = abs(np.fft.ifft(histories)) ** 2
            explicit[i] += [
                clock[0],
                clock[low].sum(),
                clock[~low][1:].sum(),
                np.vdot(stock, stock).real - clock.sum(),
            ]
    np.testing.assert_allclose(observed, explicit, atol=5e-15)


@pytest.mark.parametrize("length", [6, 8])
def test_native_crossing_covers_both_signed_balances(length):
    b, d, h, width, boundary, outgoing, incoming = measure.receiver_mount(length)
    all_rails = tuple(sum(d, ()))
    outside, inside = map(all_rails.index, boundary)
    assert b.degree[boundary[0]] == 5
    assert boundary[1] in b.neighbours[boundary[0]]
    assert sorted(boundary) not in [list(p) for p in h]
    pack = {q: measure.load_words(len(d), outgoing, incoming, q) for q in measure.SIGNS}
    unlike, jumps = measure.aperture_maps(pack, d, boundary, outgoing, incoming)
    assert np.count_nonzero(unlike) == len(pack[0]) // 2
    for q, (dest, src) in jumps.items():
        for i, j in zip(src, dest, strict=True):
            before, after = pack[0][i], pack[q][j]
            assert before[outside] == after[inside]
            assert before[inside] == after[outside]
            assert set(np.flatnonzero(before != after)) == {outside, inside}
            assert sum(after[-2 * width :]) == width + q
            assert sum(after[: -2 * width]) == len(d) - width - q
            assert measure.receive_balance(q, -q) == q
    with pytest.raises(ValueError, match="Independent signed records disagree"):
        measure.receive_balance(0, 1)


def test_registered_banks_keep_active_changed_law_and_failed_positive_claim():
    with (measure.HERE / "results.json").open() as archive:
        records = json.load(archive)
    for row in records["panels"]:
        native, apart, altered, continuous = (
            row["cases"][k]
            for k in ("native", "source_cut", "doubled_exchange", "continuous_open")
        )
        assert native["clock_standards"]["0"]["affordable_lines"]
        assert not any(
            cal["affordable_lines"] for cal in altered["clock_standards"].values()
        )
        assert abs(altered["known_distal_orientation_contrast"]) > 0.01
        assert all(
            altered["clock_standards"][sign]["clock_acceptance_at_real_line"] > 0.2
            for sign in ("-1", "1")
        )
        covariate = native["banks"]["32"]["upper_inspected"]
        assert all(
            covariate["direct_aperture_calibration"][sign] > 1e-4
            for sign in ("-1", "1")
        )
        # The source cut retains an active receiver and the same cold stock.
        pulse, cold = (
            np.asarray(
                apart["banks"]["32"][arm]["charge_clock_and_parent_centers"]["0"]
            ).sum(axis=0)
            for arm in ("pulse", "idle")
        )
        np.testing.assert_allclose(pulse, cold, atol=2e-10)

        active = continuous["open"]["32"]["pulse"]
        idle = continuous["open"]["32"]["idle"]
        charged = np.asarray(idle["charge_clock_and_parent_centers"]["1"]).sum()
        assert charged > 0.9999
        pulse_soft, idle_soft = (
            np.asarray(arm["charge_clock_and_parent_centers"]["0"])[:, 1].sum()
            for arm in (active, idle)
        )
        assert abs(pulse_soft - idle_soft) < 2e-9


def test_probability_intervals_keep_the_signed_raw_complement():
    residual = -2e-16
    centers = {
        -1: np.array([[residual, 0.1]]),
        0: np.array([[0.2, 0.7]]),
        1: np.zeros((1, 2)),
    }
    observed = measure.record_intervals(centers, 0)
    assert observed["smallest_raw_center"] == residual
    enclosures = np.concatenate(
        [
            np.asarray(p).reshape(-1, 2)
            for p in observed["charge_clock_and_parent_intervals"].values()
        ]
    )
    assert np.all(enclosures[:, 0] >= 0)
    assert np.all(enclosures[:, 1] <= 1)
    assert np.sum(enclosures[:, 0]) <= 1 <= np.sum(enclosures[:, 1])


@pytest.mark.parametrize("length,lower,trial", [(6, 611, 537), (8, 765, 689)])
def test_continuous_open_native_cold_gap(length, lower, trial):
    board, dimers, heads, _, boundary, outgoing, incoming = measure.receiver_mount(
        length
    )
    stock = [measure.load_words(len(dimers), outgoing, incoming, q) for q in (0, -1, 1)]
    h = measure.sparse_generator(
        board,
        dimers,
        heads,
        np.concatenate(stock),
        (1,) * len(dimers),
        mesh=(boundary,),
    )
    np.testing.assert_array_equal(2 * h.data, np.rint(2 * h.data))
    cutoff = sum(len(x) for x in stock[:-1])
    non_surplus = h[:cutoff, :cutoff]
    gershgorin = (
        2 * non_surplus.diagonal() - np.asarray(abs(non_surplus).sum(axis=1)).ravel()
    )
    assert gershgorin.min() == lower
    assert h.diagonal()[cutoff:].min() == trial
    mixing = abs(h[:cutoff, cutoff:])
    assert mixing.sum(axis=0).max() == mixing.sum(axis=1).max() == 0.5
