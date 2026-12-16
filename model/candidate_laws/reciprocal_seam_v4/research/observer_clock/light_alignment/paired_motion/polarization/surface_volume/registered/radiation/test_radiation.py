"""Check the signed phase with Fock matrices, local stencils and charge counts."""

import numpy as np
import pytest
from scipy.linalg import expm

from . import bath, bounds, experiment, read, strokes


@pytest.fixture(scope="module")
def bank():
    return read.apparatus()[:2]


def test_two_transfers_in_number_basis():
    # Build individual creation operators and both controlled unitaries.
    a = np.diag(np.sqrt(np.arange(1, 13)), 1)
    osc = (np.kron(a, np.eye(13)), np.kron(np.eye(13), a))
    omega, kick = np.array([.18, 1.07]), np.array([.4, -.31])
    energy = sum(w*b.T @ b for w, b in zip(omega, osc, strict=True))
    w = expm(sum(z*(b.T-b) for z, b in zip(kick, osc, strict=True)))
    field = bath.Spectrum(omega, kick**2)
    identity = np.eye(len(w))
    e = .037
    for phase in (1, -1j):
        launch = np.block([[identity, w.T], [w, -identity]])/np.sqrt(2)
        close = np.block([[identity, phase*w.T], [w, -phase*identity]])/np.sqrt(2)
        h = np.kron(np.eye(2), energy)
        h[len(w):, len(w):] += e*identity
        v = launch[:, 0]
        u = np.exp(-3j*np.diag(h))*v
        out = close @ u
        left, right = np.split(out, 2)
        result = bath.analyser(field, e, 3, 3, phase)
        expected = [np.vdot(left, left).real, np.vdot(left, energy @ left).real,
                    np.vdot(right, energy @ right).real]
        actual = [result[k] for k in ("probability", "return_field", "target_field")]
        np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-12)
        works = np.add(result["charge_work"], result["field_work"])
        first = v @ h @ v
        np.testing.assert_allclose(works, [first, np.vdot(out, h @ out).real-first],
                                   rtol=0, atol=1e-12)
        centred = sum(np.sin(w)*b.T @ b for w, b in zip(omega, osc, strict=True))
        end = np.vdot(left, centred @ left).real+np.vdot(right, centred @ right).real
        start = np.split(v, 2)[1]
        initial = start @ centred @ start
        signal = phase*np.exp(-3j*e)*field.phase(3)
        np.testing.assert_allclose(strokes.switched_work(field, 0, signal, 3),
                                   [initial, end-initial], rtol=0, atol=1e-12)


@pytest.mark.parametrize("retain", [True, False])
def test_local_gram_and_modal_phase(bank, retain):
    chart, gates = bank
    modes = bath.resolve(chart, gates, retain)
    curl, drive = bath.incidence(chart, gates, retain)
    for name, j in read.LOAD.items():
        field = modes.spectrum(j)
        mu = bounds.moments(chart, gates, name, retain)
        x = drive @ j
        y = x.copy()
        for k in range(7):
            assert abs(float(mu[k])-x @ y) < 1e-12
            y = curl.T @ ((curl @ y)/chart.area)/9
        report = bounds.bounds(mu)
        ledger = field.report()
        for key, answer in (("work", ledger["log"]), ("elastic", ledger["elastic"])):
            lo, hi = report[key]
            assert float(lo) < answer < float(hi)
        for t in (1, 2, 3):
            local = float(np.dot(j, read.response(chart, gates, name, t)))/12
            for temperature in (0., .3):
                assert abs(np.angle(field.phase(t, temperature))-local) < 1e-12
            assert abs(field.phase(t, .3)) < abs(field.phase(t))


def test_boundary_contact_first_affects_the_sixth_moment():
    record = bounds.run()
    for name in read.LOAD:
        whole = record["moments"][name]
        cut = record["omitted"][name]
        assert whole[:6] == cut[:6]
        if name == "add":
            assert whole[6] == cut[6]
        else:
            assert 4.7e-7 < whole[6]-cut[6] < 4.71e-7


def test_frozen_intervals_and_failed_separate_wakes():
    result = experiment.run()
    assert result["faces"] == 123
    reference = [-.728249, -.725420, -.957702, -.739338]
    for model in result["models"].values():
        assert len(model["homes"]) == 2
        for home in model["homes"].values():
            for value in home["first"].values():
                assert abs(value["energy"]-.02774907) < value["radius"] < .00000064
                assert value["raw"] > .058
            for row, expected in zip(home["tests"], reference, strict=True):
                assert row["error"] < row["allowance"] < .000030
                assert abs(row["observed"]-expected) < .000030
                if row["load"] == "pair":
                    assert row["independent_error"] > .018 > row["independent_allowance"]


def test_reject_incomplete_controls(bank):
    with pytest.raises(ValueError):
        read.read([read.TRIALS//2]*2)
    with pytest.raises(ValueError):
        read.read([-1, 0])
    with pytest.raises(ValueError):
        read.calibrate([read.TRIALS]*3)
    with pytest.raises(ValueError):
        read.response(*bank, "add", 4)
    with pytest.raises(ValueError):
        read.infer(np.array([.25, .75])*read.TRIALS, (0., 0.))
