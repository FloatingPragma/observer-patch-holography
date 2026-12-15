"""Check the two receivers against the guide, explicit pointers and controls."""

from itertools import product
from math import sqrt

import numpy as np
import pytest

from ....openwave.row_26 import turn_pitch
from . import supplier as bank, transfer as t


@pytest.fixture(scope="module")
def links():
    return t.waves.wiring(False)


def near(left, right, tol=4e-13):
    np.testing.assert_allclose(left, right, atol=tol, rtol=0)


def test_qubit_store(links):
    guide = t.build(links, -1)
    prices, basis = guide.meter()
    h = guide.generator(0)[np.ix_(guide.ix, guide.ix)]
    combined = np.kron(h, np.eye(2))+np.kron(np.eye(10), np.diag(prices-prices[0]))
    unit = np.eye(20, dtype=complex)
    for cell in range(5):
        gate = np.stack([t.exchange(v.reshape(10, 2), basis, cell).ravel()
                         for v in unit], axis=1)
        near(gate @ gate, unit)
        near(gate.conj().T @ gate, unit)
        near(gate @ combined, combined @ gate)
    guide.sector.electric[guide.ix[0]] += .003
    with pytest.raises(ValueError):
        guide.meter()


@pytest.mark.parametrize("f,gain", [(-1, 1.), (0, 1.), (-2, 1.), (-1, .75)])
def test_end_account_and_currents(links, f, gain):
    guide = t.build(links, f, gain)
    lo, hi = guide.meter()[0]
    for k, sign in product(t.PITCHES, (1, -1)):
        rec = t.episode(guide, k, sign)
        ledgers = np.array(rec["bills"]).sum(axis=1)-lo
        near(ledgers[[0, 2, 4]], [rec["source"], ledgers[3], rec["deposited"]])
        near(ledgers[1], ledgers[0])
        near(ledgers[5], 0.)
        near(rec["source"]+sum(rec["switch"]), rec["deposited"])
        near(np.sum(rec["stores"], axis=1), 1.)
        near(np.sum(rec["stores"], axis=0)[2], 4.)
        forecast = rec["predicted"]
        near(forecast["gap"], hi-lo)
        for home, j in zip(rec["receivers"], t.HOMES, strict=True):
            near(home["velocity"], [forecast["velocity"]]*2)
            near(home["excess"], forecast["excess"])
            near(5*sum(home["field_exchange"])-(hi+lo)/2, home["excess"])
            near(5*rec["stores"][j][1]*(hi-lo), rec["source"])
        if gain == 1 and k in (.025, .1):
            # The original uses a spinor selected by the full two-write matrix.
            rates = np.array(turn_pitch.launch(guide.sector, guide.ix, k, sign))
            for j, home in enumerate(rec["receivers"]):
                near(home["cut"], rates[:, 2*j:2*j+2])
    if gain == 1:
        slow, fast = [t.episode(guide, k, 1) for k in (2.4, 1.)]
        assert slow["source"]-fast["source"] > .39
        for a, b in zip(slow["receivers"], fast["receivers"], strict=True):
            assert 0 < a["velocity"][0] < .18 < .32 < b["velocity"][1]


def test_receiver_disturbance_and_common_origin(links):
    guide = t.build(links, -1)
    original = t.episode(guide, 0., 1)
    marked = t.episode(guide, 0., 1, True)
    near(original["source"], marked["source"])
    assert marked["receivers"][0]["velocity"][1] > .0001
    assert abs(sum(original["switch"])-sum(marked["switch"])) > .003
    ordinary = bank.paid(guide, .125, 1, 5, 5)
    guide.sector.electric += .413
    shift = t.episode(guide, 0., 1)
    for key in ("source", "switch", "stores", "deposited"):
        near(shift[key], original[key])
    shifted = bank.paid(guide, .125, 1, 5, 5)
    for key in ordinary:
        near(ordinary[key], shifted[key])


def test_trace_out_explicit_finite_ladders(links):
    """Enumerate all joint rungs, independent of the overlap formula."""
    guide = t.build(links, -1)
    rng = np.random.default_rng(907)
    x = rng.normal(size=10)+1j*rng.normal(size=10)
    x /= np.linalg.norm(x)
    for n, step in product((0, 1), (-1, 1)):
        prices, blocks = spec = bank.resolve(guide.generator(n))
        assert len(blocks) == 2+2*n
        width = 3
        pointer = bank.ladder(width)
        full = np.zeros((10, len(pointer)**len(blocks)), complex)
        for i, block in enumerate(blocks):
            store = np.ones(1)
            for j in range(len(blocks)):
                store = np.kron(store, np.roll(pointer, step) if i == j else pointer)
            full += np.outer(block @ x, store)
        reduced, debit, meters = bank.translate(np.outer(x, x.conj()), spec, width, step)
        near(reduced, full @ full.conj().T)
        near(debit, step*np.vdot(x, guide.generator(n) @ x).real)
        joint = np.sum(abs(full)**2, axis=0).reshape((width+2,)*len(blocks))
        for i, row in enumerate(meters):
            near(row, np.moveaxis(joint, i, 0).reshape(width+2, -1).sum(axis=1))
    with pytest.raises(ValueError):
        bank.ladder(2)


def test_paid_receipts_and_unseen_bank(links):
    near([bank.overlap(n) for n in (1, 3, 5)], [0., .5, .75])
    for f, k, sign in product((-1, 0), t.PITCHES, (-1, 1)):
        guide = t.build(links, f)
        bare = t.episode(guide, k, sign)
        grid, clean, third = bank.series(guide, k, sign)
        gap = bare["predicted"]["gap"]
        check = bank.paid(guide, k, sign, 3, 3)
        for key in check:
            near(check[key], third[key])
        for rec in [*grid.values(), check, clean]:
            near(gap*sum(rec["stores"][:, 1]), bare["source"]+sum(rec["bills"]))
            near(rec["stores"].sum(axis=1), 1)
            near(rec["cuts"].sum(axis=2)[:, 0], rec["cuts"].sum(axis=2)[:, 1])
        near(clean["stores"], bare["stores"])
        near(clean["cuts"], [x["cut"] for x in bare["receivers"]])
        costs = np.array(bare["bills"]).sum(axis=1)
        near(clean["bills"], costs[[2, 4]]-costs[[1, 3]])
        near(grid[1, 1]["cuts"][:, 1], grid[1, 1]["cuts"][:, 0])


def test_neutral_probe(links):
    for cut in t.neutral(t.build(links, None)):
        near((cut[1][1]-cut[0][1])*2.5, sqrt(.125))
