"""Check charged readings against independent matrices and changed instruments."""

import numpy as np
import pytest
from scipy.linalg import expm

from .. import motion, transport
from . import balance, experiment, fork, spatial, spine


def close(got, expected, tol=2e-12):
    np.testing.assert_allclose(got, expected, rtol=0, atol=tol)


def test_full_path_and_transit_reserves():
    graph = spine.Spine(3, 15)
    receipt = graph.audit()
    assert receipt["words"] == 70 and receipt["exchanges"] == 490
    assert receipt["credit"] == 153
    # With all seats on the right full, an intermediate transfer needs
    # one more slot even when both endpoints finish occupied.
    graph.limit[2, 3] = 9
    with pytest.raises(ValueError, match="transit"):
        graph.exchange((0, 5, 6, 7), 5, 6)


def test_integer_partition_and_cap():
    a, b = fork.partition()
    assert a+b == -3 and a < b
    assert all(f*f+(-3-f)**2 >= a*a+b*b for f in range(-20, 20))
    for scale in (.01, .5, 1., 1.18):
        edges, strength = fork.capacity(scale)
        assert 9*(edges-1)/fork.UNIT < scale <= strength
    with pytest.raises(ValueError, match="Insufficient"):
        fork.Fork(2, 0).modes(.16, .17)


@pytest.mark.parametrize("links", [1, 5, 15, 17])
def test_all_occupations_and_changed_holding(links):
    device = fork.Fork(links, None)
    price = 9*links/108
    for s in (0., .3*price, price):
        gate = device.modes(price, s)
        close(gate-gate[0, 0]*np.eye(4),
              [[0, 0, 0, 0], [0, -3/108, s, 0],
               [0, s, 3/108, 0], [0, 0, 0, 0]])
        expected = np.hypot(s, 3/108)
        close(spatial.bills(device, price, s), [expected]*2)
        close(spatial.bills(device, price+.01, s), [expected-.01]*2)


def test_native_arrival_and_shorter_control():
    native = fork.Fork(15, None).native(8)
    assert native["edges"] == 18 and native["at_stop"] == 0
    assert .95 < native["forward"] < .96
    rate = np.pi/64
    result = balance.experiments(15, 1.25, rate, np.random.default_rng(128))
    assert min(row["margin"] for row in result["control"].values()) > .18
    for group, value in (("training", 3/108), ("shorter", -6/108)):
        for row in result[group]["singles"].values():
            assert row["price"][0] < value < row["price"][1]
    for name, value in zip(balance.ARMS, (2/108, 4/108), strict=True):
        low, high = result["shifted"]["singles"][name]["price"]
        assert low < value < high


@pytest.mark.parametrize("first", range(-3, 1))
def test_four_position_release_and_complete_work(first):
    device = fork.Fork(15, first)
    for stop in (5, 8, 16, 32, 64):
        gamma = np.pi/64
        result = balance.evolve(device, 1.25, gamma, balance.ARMS, stop)
        delta = (3+6*first+9)/108
        single = expm(-1j*stop*np.array([[0, -gamma], [-gamma, delta]]))[:, 0]
        x = 2*(single[0].conj()*single[1]).real
        close(result["populations"], abs(np.kron(single, single))**2)
        close(result["signs"], [(1+x)/2]*2)
        work = result["changes"]
        close(work["trunk"], -work["holding"])
        close(work["terminal"]+work["source"], 2*gamma*x)
        if first == -2 and stop == 32:
            close(work["source"], -6/108)
            close(work["terminal"], 6/108)
            close([work[name] for name in balance.ARMS], [0., 0.])
        if first == -2 and stop == 64:
            close(result["populations"], [1., 0., 0., 0.])


@pytest.mark.parametrize("offset", [-.076, -.01, 0., .033])
def test_continuations_resolve_sign_without_a_known_terminal_price(offset):
    delta = 3/108+offset
    rate = .048
    outputs = balance.evolve(fork.Fork(15, None), 1.25, rate, ["add"], 8, offset)
    p = outputs["populations"][1]
    twice, plus, minus = outputs["continued"]
    x = (plus-minus)/(2*np.sqrt(twice))
    close(rate*x, p*delta)
    close(x, 2*outputs["signs"][0]-1)
    reverse = balance.evolve(fork.Fork(15, None), 1.25, rate, ["add"], 8, -delta-3/108)
    close(reverse["populations"][1], p)
    close(reverse["continued"], [twice, minus, plus])
    counts = np.rint(motion.COPIES*np.array([p, twice, plus, minus])).astype(int)
    lo, hi = balance.signed_price([rate]*2, *counts)
    assert lo < delta < hi
    with pytest.raises(ValueError, match="resolved"):
        balance.signed_price([rate]*2, 0, *counts[1:])


def test_all_filled_and_added_or_removed_columns():
    ports = transport.single(transport.three())
    links, strength = fork.capacity(ports.limit)
    for k in (3, 4, 5):
        row = spatial.occupied(ports, links, strength, k)
        assert max(row["inverse"], row["error"]) < 1e-12


def test_free_packet_against_nonuniform_chart():
    ports = transport.three()
    q = ports.operator()
    v = ports.packet(2, tag=1, face=1)
    links, strength = fork.capacity(ports.limit)
    got = spatial.packet(q, v, ports.limit, fork.Fork(links, None), strength)
    xx = q.toarray() @ q.toarray().conj().T
    values, basis = np.linalg.eigh(xx)
    want = basis @ (np.exp(-1j*29*np.sqrt(values+1/36**2))*(basis.conj().T @ v))
    close(got, want)


def test_held_prediction_uses_single_counts_and_separates_only_the_parked_arm():
    ports = transport.three()
    ports.reports[-1] = 1631
    links, strength = fork.capacity(ports.limit)
    rng = np.random.default_rng(1284)
    measured = balance.measure(fork.Fork(links, None), strength, ports.weights.min(), rng)
    for row in measured["singles"].values():
        del row["readout"]
    result = spatial.trial(ports, links, strength, measured, rng)
    close(result["actual"][:2], result["control"][:2])
    assert max(result["error"]) < result["prediction"]["width"]
    assert max(abs(result["actual"][2:]-result["control"][2:])) > .01


def test_unsigned_compiler_recovers_all_inventory_amplitudes():
    from ..paid_path import compiler, path
    rng = np.random.default_rng(82)
    u, _ = np.linalg.qr(rng.normal(size=(6, 6))+1j*rng.normal(size=(6, 6)))
    for k in range(7):
        check = compiler.audit(u, path.Line(6, k))
        assert max(check["error"], check["defect"]) < 1e-12
        if k == 1:
            assert check["changed"] < 1e-12
        if k == 3:
            assert check["changed"] > .1


def test_both_registered_homes_from_counts_to_held_packet():
    replay = experiment.run()
    assert set(replay["homes"]) == {1597151118, 1597151106}
    for data in replay["homes"].values():
        assert data["links"] == 15
        assert data["native"]["at_stop"] == 0
        for result in data["pair"]["training"]["singles"].values():
            lo, hi = result["price"]
            assert 0 < lo < 3/fork.UNIT < hi and hi-lo < 7e-6
        matched = data["pair"]["scan"][-2]
        assert matched[32]["hits"][3] == matched[64]["hits"][0] == motion.COPIES
        held = data["held"]
        assert max(held["error"]) < held["prediction"]["width"] < .000202
        assert abs(held["control"][2]-held["actual"][2]) > .35
