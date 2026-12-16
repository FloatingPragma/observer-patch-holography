"""Check the charge experiments without assuming an occupied lift in the apparatus."""

from itertools import combinations

import numpy as np
import pytest
from scipy.linalg import expm, null_space

from .. import loop, motion, supply, transport
from . import compiler, crossing, experiment, history, path, shutter


def close(got, expected):
    np.testing.assert_allclose(got, expected, rtol=0, atol=2e-12)


def test_cut_limits_and_unchanged_contact():
    for n in range(2, 8):
        for k in range(n+1):
            line = path.Line(n, k)
            assert line.words == tuple(combinations(range(n), k))
            for i, cap in enumerate(line.total):
                values = [f[i] for f, b in line.records.values()]
                assert max(x*x for x in values) == cap
                span = max(values)-min(values)
                assert ((span+1)//2)**2 == cap
            if n > 4:
                continue
            start = dict(enumerate(5*line.flags[0]))
            sector = supply.dynamics.Sector(tuple((i, i+1) for i in range(n-1)),
                                            start, line.records[line.words[0]][0])
            order = [sector.words.index(tuple(5*row)) for row in line.flags]
            for i in range(n-1):
                native = sector._generator([i])[np.ix_(order, order)]
                close(line.visit(i, paid=False), expm(-1j*native))
                close(line.visit(i), expm(-1j*(native-np.diag(sector.electric[order]))))


def test_short_middle_never_funds_both_outputs():
    small = path.Line(4, 2, (4, 8, 4))
    assert small.words == ((0, 2), (0, 3), (1, 2), (1, 3))
    close(small.visit(1), np.eye(4))
    with pytest.raises(ValueError, match="fully funded"):
        compiler.execute(small, compiler.commands(np.eye(4)))
    with pytest.raises(ValueError, match="cannot fund"):
        path.Line(2, 1, (0,))
    with pytest.raises(ValueError, match="distinct"):
        path.terminal(4, (1, 1), 2)


@pytest.mark.parametrize("size,number,stores", [(4, 2, 0), (6, 3, 2), (8, 4, 0)])
def test_receipts_and_unloading(size, number, stores):
    rails = (size-stores)//2
    fixed = set()
    for p in (1, 2, 3):
        for w in combinations(range(size), number):
            item = path.terminal(size, w, p, stores)
            fixed.add(item["baseline"]-rails*loop.baseline(p))
            a, b = map(supply.bill, loop.fields(p))
            assert item["work"] == sum(a if j < rails else b for j in w if j < 2*rails)
            assert item["activity"] > 0
            assert item["switches"][0]+item["funding"] == item["work"]
            assert item["unswitched"] == sum(item["switches"]) == 0
    assert len(fixed) == 1
    with pytest.raises(ValueError, match="deliver"):
        path.terminal(size, (0,), 2, stores, credit=8)


@pytest.mark.parametrize("theta", [0., -.6, .9, np.pi/2])
def test_local_gate_and_occupied_sign(theta):
    c, s = np.cos(theta), np.sin(theta)
    for longer in (True, False):
        close(path.Line(2, 0).rotate(0, theta, longer=longer), [[1]])
        close(path.Line(2, 1).rotate(0, theta, longer=longer), [[c, -s], [s, c]])
        close(path.Line(2, 2).rotate(0, theta, longer=longer), [[-1 if longer else 1]])
    close(crossing.reference(theta), [(1+c)**2/4, (1-c)**2/4, s*s/2])
    close(crossing.reference(theta, longer=True), [(1-c)**2/4, (1+c)**2/4, s*s/2])
    close(crossing.reference(theta, copied=True), [(1+c*c)/4, (1+c*c)/4, s*s/2])


def test_complex_release_and_all_inventories():
    rng = np.random.default_rng(128)
    u, _ = np.linalg.qr(rng.normal(size=(6, 6))+1j*rng.normal(size=(6, 6)))
    for k in range(7):
        result = compiler.audit(u, path.Line(6, k))
        assert max(result["error"], result["defect"]) < 1e-12
        if k == 1:
            assert result["changed"] < 1e-12
        if k == 3:
            assert result["changed"] > .1
    with pytest.raises(ValueError, match="unitary"):
        compiler.commands(2*u)


def test_identical_counters_and_wrong_routing():
    line = path.Line(4, 2)
    tag = np.ones((2, 2))/2
    other = np.eye(2)-tag
    for incoming, joined in [(tag, 0.), (other, .125)]:
        close(crossing.outputs(tag, incoming, crossing.splitter(line)),
              [joined, .25-joined, .75])
        for setting in (dict(longer=True), dict(matched=False)):
            close(crossing.outputs(tag, incoming, crossing.splitter(line, **setting)),
                  [.125-joined, .125+joined, .75])


def test_first_and_second_readings_by_actual_occupied_paths():
    # Eight seats. The first four filled columns and the extra B mode start
    # as a single sharp word. No exterior powers are used in this experiment.
    ports = experiment.single(loop.three())
    q = ports.operator()
    costs = shutter.wait_price(2)
    h = transport.hamiltonian(q, costs).toarray()
    release = expm(-1j*transport.hamiltonian(q, (0., 0.)).toarray())
    source, packet, u = shutter.launch(ports, 0, 0)
    k = np.eye(8)-2*np.outer(u, u.conj())
    close(k @ source, packet)
    occupied = np.column_stack((np.linalg.eigh(h)[1][:, :4], source))
    frame = np.column_stack((occupied, null_space(occupied.conj().T)))
    line = path.Line(8, 5)

    def run(matrix):
        return compiler.execute(line, compiler.commands(matrix))

    state = run(frame)[:, 0]
    read = run(k)
    mask = line.flags[:, np.argmax(abs(packet))]
    close(np.linalg.norm((1-mask)*(read @ state)), 0.)
    launch = run(release @ k)
    receipts = [path.terminal(8, w, 2) for w in line.words]
    work = np.array([item["work"] for item in receipts])/loop.UNIT
    wait = np.exp(-8j*work)
    unswitched = np.exp(-8j*np.array([r["unswitched"] for r in receipts])/loop.UNIT)
    closed = read @ run(k @ release.conj().T) @ (unswitched[:, None]*launch)
    close(np.linalg.norm((1-mask)*(closed @ state)), 0.)
    # Undo the field wait with a positive count on exchanged rails.
    swap = run(np.roll(np.eye(8), 4, axis=0))
    close(swap.conj().T @ (wait[:, None]*swap), np.diag(wait.conj()))
    detector = shutter.detectors(ports, q, 0, 0, costs)
    shots = shutter.observe(detector, 8, costs, np.random.default_rng(1))
    records = history.measure(detector, shots, costs, np.random.default_rng(2))
    for last, target in zip((release, release.conj().T), records["trials"], strict=True):
        forward = read @ run(k @ last) @ (wait[:, None]*launch)
        result = forward @ state
        counts = []
        for flag in (1-mask, mask):
            after = read @ (forward.conj().T @ (flag*result))
            counts.append([np.linalg.norm(f*after)**2 for f in (1-mask, mask)])
        close(counts, target["rates"])
        # An arbitrary coherent spectator preparation with the input S full.
        rng = np.random.default_rng(763)
        occupied = mask*(rng.normal(size=len(mask))+1j*rng.normal(size=len(mask)))
        alternate = read.conj().T @ (occupied/np.linalg.norm(occupied))
        post = (1-mask)*(forward @ alternate)
        p = np.linalg.norm(post)**2
        assert abs(p-sum(counts[0])) > 1e-3
        after = read @ (forward.conj().T @ post)
        close(np.linalg.norm(mask*after)**2/p, counts[0][1]/sum(counts[0]))
    raw = shutter.detectors(ports, q, 0, 0, np.add(costs, .04))
    close(raw["empty"], detector["empty"])
    shifted = shutter.observe(raw, 8, np.add(costs, .04), np.random.default_rng(1))
    close(shifted["rates"], shots["rates"])


def test_counts_only_inference_and_failure_conditions():
    tab = dict(empty=.45, stay=.1)
    rng = np.random.default_rng(91)
    for gap in (.029, .054, .081):
        costs = [-gap, gap]
        records = {j: shutter.observe(tab, j, costs, rng) for j in (1, 8)}
        second = {j: history.bands(history.measure(tab, rec, costs, rng))
                  for j, rec in records.items()}
        for rec in records.values():
            del rec["rates"]
        for fit in (shutter.infer(records), shutter.from_bands(second)):
            lo, hi = fit["interval"]
            assert lo < gap < hi
    with pytest.raises(ValueError, match="branch"):
        shutter.from_bands({1: np.array([[.4, .1], [.5, .2]]), 8: None})
    with pytest.raises(ValueError, match="first misses"):
        history.loss(np.array([[0, 0], [0, motion.COPIES]]))
    with pytest.raises(ValueError, match="common"):
        shutter.from_bands({1: np.array([[.5, .001], [.51, .002]]),
                            8: np.array([[.5, .001], [.51, .002]])})
