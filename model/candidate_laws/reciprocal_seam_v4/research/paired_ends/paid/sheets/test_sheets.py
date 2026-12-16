"""Cross-check the compressed work spectra with all charged seats present."""

import json
from copy import deepcopy

import numpy as np
import pytest

from ... import guide
from .. import spatial
from ..packet.bank import profile
from ..read import Unresolved, intersects
from . import DIAL, FIT, HELD, Q, T, bench, independent, reader
from .__main__ import run


@pytest.fixture(scope="module")
def panels():
    return json.loads(json.dumps(run(raw=True), allow_nan=False))


@pytest.mark.parametrize("side", [1, -1])
@pytest.mark.parametrize("word", (FIT[0], HELD[2], HELD[3]))
def test_complete_filled_generator(side, word):
    array = bench.Array()
    a, b, c = word
    alpha = DIAL*c+Q*np.dot(array.shift, [a, b])
    p = (alpha+2*np.pi*np.arange(array.period))/array.period
    full = [spatial.spatial(8, [Q*a, Q*b, z], spatial.SLOPE) for z in p]
    eigen, modes = np.linalg.eigh(np.array(full))
    price = side*(T*eigen+array.fee)
    mask = side*eigen > 0
    w = profile(8)
    port = np.kron(np.r_[w, side*w[::-1]]/np.sqrt(2), [1., 0.])
    weights = abs(port @ modes.conj())**2/len(p)
    admitted = np.sum(weights[mask])
    debit = np.sum((weights*price)[mask])
    # The blocked branch has an unchanged component and a neutral disturbance.
    failed = debit*(1-admitted)-admitted*np.sum((weights*price)[~mask])
    scores, bill = bench.work(array, word, side, "common")
    np.testing.assert_allclose(bill, [admitted, (1-admitted)**2, admitted*(1-admitted),
                                     debit, failed, debit+failed], rtol=0, atol=1e-10)
    # Independent quadrature of the translated work pointer and finite delay sum.
    x, g = np.polynomial.legendre.leggauss(24)
    g *= np.cos(np.pi*x/2)**2
    loss = price[mask, None]+bench.WIDTH*x
    kernel = (np.sin(loss)/(T*np.sin(loss/T)))**16
    signal = np.zeros_like(price, dtype=complex)
    signal[mask] = (kernel*np.exp(1j*loss)) @ g
    trace = (weights*signal).sum(axis=1)
    expected = [trace.sum().real, trace.sum().imag, np.sin(array.separation*p) @ trace.real]
    for axis in guide.SPIN:
        _, vectors = np.linalg.eigh(axis)
        for spin in vectors.T[::-1]:
            selector = np.kron(np.r_[w, 0*w], spin)
            spin_weights = abs(selector @ modes.conj())**2/len(p)
            expected.append(np.sum(spin_weights*signal.real))
    np.testing.assert_allclose(scores, expected, rtol=0, atol=2e-13)


def test_same_price_on_disjoint_records(panels):
    exact = T*float(guide.modes(8)[2][0][0])
    for label, panel in panels["common"].items():
        frame, fit = panel["frame"], panel["fit"]
        assert frame["period"] == 124 and frame["shift"] == [51, -34]
        assert frame["separation"] == 47 and panel["third"] > .20
        assert intersects(frame["speed"], [spatial.SLOPE]*2)
        assert intersects(fit["rest"], [exact]*2)
        assert intersects(fit["fee"], [.09 if label == "L" else -.09]*2)
        assert fit["fee_allowed"] and panel["balance"]["neutral_minimum"] > 37
        assert all(t["work"] and all(t["spin"]) and t["fringe"] for t in panel["tests"])


def test_falsifiers(panels):
    for bank in ("L", "R"):
        baseline = panels["common"][bank]
        for name in ("slip", "slow", "original", "flip"):
            panel = panels[name][bank]
            assert panel["frame"] == baseline["frame"]
            tests = panel["tests"]
            assert all(t["work"] == (name == "flip") for t in tests)
            assert sum(not t["fringe"] for t in tests) == (3 if name == "slip" else 0)
            if name == "flip":
                assert panel["fit"] == baseline["fit"]
                assert all(t["spin"] == [True, True, i == 0] for i, t in enumerate(tests))


def test_price_without_a_speed(panels):
    exact = T*float(guide.modes(8)[2][0][0])
    for change in bench.CHANGES:
        for panel in panels[change].values():
            trial = panel["independent"]
            assert intersects(trial["rest"], [exact]*2)
            assert intersects(trial["stationary"], panel["measured"][0][0])
            lateral, normal = trial["speeds"]
            ruler = panel["frame"]["speed"]
            assert intersects(lateral, ruler) == (change != "original")
            assert intersects(normal, ruler) == (change == "common")
    rng = np.random.default_rng(9077)
    for side in (-1, 1):
        source = bench.Array(fee=-.035, coupling=.75)
        records = independent.records(source, rng, side, "common")
        observed = independent.weigh(records, side)
        assert intersects(observed["rest"], [.75*exact]*2)
        assert not intersects(observed["rest"], [exact]*2)
        with pytest.raises(Unresolved):
            independent.weigh(records[::-1], side)


def test_other_registration_and_fees():
    rng = np.random.default_rng(1284)
    for array in (bench.Array(116, (-57, 48), 20, -.04),
                  bench.Array(136, (60, 42), 119, .05)):
        for side in (-1, 1):
            panel = reader.infer(bench.release(array, rng, side))
            assert panel["frame"]["separation"] == array.separation
            assert panel["frame"]["period"] == array.period
            assert panel["frame"]["shift"] == list(array.shift)
            assert intersects(panel["fit"]["fee"], [side*array.fee]*2)
            assert all(t["work"] and all(t["spin"]) and t["fringe"] for t in panel["tests"])


def test_corrupt_margins_and_unresolved_returns(panels):
    records = deepcopy(panels["common"]["L"]["records"])
    records["balance"][2][4][1] = bench.TRIALS//2
    with pytest.raises(Unresolved, match="switch"):
        reader.infer(records)
    records["survey"]["cross"][1][1] = bench.TRIALS//2
    with pytest.raises(Unresolved, match="registration"):
        reader.infer(records)
    records["survey"]["normal"][0][0][0] -= 1
    with pytest.raises(ValueError, match="trial"):
        reader.infer(records)


def test_compressed_recovery_and_registration(panels):
    from . import echo

    bank = panels["common"]["L"]
    report = bank["echo"]
    assert report["modes"] == 248
    assert report["smallest"] > .016 > report["radius"]
    assert report["recovered"] and report["arrival"]
    assert max(report["widths"]) < .015
    # The estimate has no access to the target, registration or flight code.
    records = report["records"]
    delayed = dict(local=records["local"], basis=records["basis"])
    _, _, _, predicted, _ = echo.reconstruct(delayed)
    np.testing.assert_allclose(predicted, np.array(report["observed"]) @ [1, 1j], atol=1e-6)
    assert not echo.infer(records, dict(bank["frame"], separation=46))["arrival"]
    wrong = deepcopy(records)
    wrong["other"][3][0][1] = bench.TRIALS//2
    assert not echo.infer(wrong, bank["frame"])["recovered"]


def test_crossing_signature_and_erasure(panels):
    from . import delivery

    for side, bank in zip((1, -1), panels["common"].values(), strict=True):
        result = bank["signature"]
        lo, hi = result["charge"]
        assert lo < -3*side < hi and hi-lo < .013
        assert result["timed"] and result["rotation"] and result["split"]
        records = deepcopy(result["records"])
        records[1] = records[0]
        records[2][1] = bench.TRIALS//2
        records[5] = records[6]
        records[8] = records[9]
        lost = delivery.infer(records, bank["frame"], bank["fit"])
        assert not lost["timed"] and not lost["rotation"] and not lost["split"]


def test_chart_covariance_on_twisted_array():
    from ..packet.rotation import axes
    from .delivery import WORD

    a, b, c = WORD
    array = bench.Array()
    # Reflect the transverse labels and transport the cut with the observer.
    for i, signs in enumerate(((1, -1), (-1, 1))):
        x, y = signs
        shifted = bench.Array(124, (-x*51, y*34), 77)
        phases = array.phases(WORD)
        turned = shifted.phases((x*a, y*b, -c))
        np.testing.assert_allclose(np.exp(1j*turned), np.exp(-1j*phases[(-np.arange(124)) % 124]))
        u = np.kron(np.eye(16), axes(8)[i])
        for p in phases[::17]:
            h = spatial.spatial(8, [Q*a, Q*b, p], spatial.SLOPE)
            mapped = spatial.spatial(8, [x*Q*a, y*Q*b, -p], spatial.SLOPE)
            np.testing.assert_allclose(u @ h @ u.conj().T, mapped, atol=1e-14)
            assert np.linalg.norm(h-mapped) > 1e-3


def test_two_copy_occupation_minors():
    # Beam splitter on two input modes per copy. Count one on each output.
    from itertools import combinations

    mixer = np.kron([[1, 1], [1, -1]], np.eye(2))/np.sqrt(2)
    for first, second in combinations(range(4), 2):
        if first >= 2 or second < 2:
            continue
        split = sum(abs(np.linalg.det(mixer[[i, j]][:, [first, second]]))**2
                    for i in range(2) for j in (2, 3))
        assert abs(split-(1 if second == first+2 else .5)) < 1e-12


def test_line_separation_and_price_error():
    for array in (bench.Array(), bench.Array(116, (64, -64), 1, -.125),
                  bench.Array(136, (-64, 64), 135, .125)):
        for word in FIT+HELD:
            for change in bench.CHANGES:
                _, _, modes, rest, _ = bench.bands(array, word, change)
                order = np.argsort(modes, axis=None)
                assert modes.ravel()[order[1]]-.125 > 3.08
                assert modes.max()+.125 < 256
                assert bench.window(modes.ravel()[order[1:]]-.125).max() < 1e-9
                ref = T*float(guide.modes(8)[2][0][0])
                assert abs(rest.ravel()[order[0]]-ref) < reader.DRIFT


def test_local_clock_gain_and_origin(panels):
    from . import clocks

    report = panels["clocks"]
    assert report["matched"] and not report["unstable"] and not report["unchanged"]
    assert [s["raw"] for s in report["timing"]] == [132, 135, 133]
    for expected, data in zip(report["timing"], report["records"]["time"], strict=True):
        assert expected["intervals"] == [14, 7, 14] and expected["corrected"] == 132
        moved = deepcopy(data)
        moved["send"] = [s+317 for s in data["send"]]
        moved["l_start"] += 317
        moved["turn"] = [s-59 for s in data["turn"]]
        moved["r_start"] -= 59
        assert clocks.intervals(moved) == expected
        moved["turn"][1] += 1
        with pytest.raises(Unresolved, match="turnaround"):
            clocks.intervals(moved)


def test_joint_budget(panels):
    def count(value):
        if isinstance(value, dict):
            return sum(map(count, value.values()))
        if isinstance(value, list):
            if len(value) == 2 and value[0] == bench.TRIALS:
                return 1
            return sum(map(count, value))
        return 0

    assert 65000 < count(panels) <= 65536


def test_unwrapped_work_and_identical_integer_propagators(panels):
    from . import store

    for label, panel in panels["common"].items():
        check = panel["store"]
        assert check["agrees"] and check["lifted_maximum"] < 9.1e-8
        assert intersects(check["rest"], panel["independent"]["rest"])
        assert intersects(check["rest"], panel["fit"]["rest"])
        assert intersects(check["stationary"], panel["measured"][0][0])
        with pytest.raises(Unresolved):
            store.infer(check["records"]["shifted"], panel["frame"])
        side = 1 if label == "L" else -1
        for word in (*FIT, HELD[0]):
            _, weight, energy, rest, _ = bench.bands(bench.Array(), word, "common")
            debit = energy+side*bench.Array().fee
            moved = debit+store.LIFT
            np.testing.assert_allclose(np.exp(1j*debit/T), np.exp(1j*moved/T), atol=1e-14)
            np.testing.assert_allclose(bench.meter(debit)[1], bench.meter(moved)[1],
                                       rtol=0, atol=1e-11)
            mass = weight*(1+rest/energy)/2
            assert np.sum(mass[debit < 1]) > .0059 and not np.any(moved < 1)
            assert np.sum(mass[debit < 1]) == pytest.approx(mass.ravel()[np.argmin(energy)])
