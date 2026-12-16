"""Check the charged meter against explicit transfers of occupied fermion words."""

import numpy as np
import pytest
from scipy.linalg import expm
from scipy.sparse import csr_matrix

from .... import survey
from ... import transport
from ...fixed_fork import fork
from .. import wall
from . import comparison, forecast, meter, routing, spin, work


def close(x, y, tol=1e-10):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


def annihilate(j):
    """Two active pairs and one reference seat, in occupation order."""
    out = np.zeros((32, 32))
    for word in range(32):
        if word & (1 << j):
            rest = word ^ (1 << j)
            out[rest, word] = (-1)**(word & ((1 << j)-1)).bit_count()
    return out


class Rounded:
    @staticmethod
    def binomial(shots, p):
        return np.rint(shots*p).astype(np.int64)


@pytest.mark.parametrize("short,offset", [(False, 0.), (False, 1/fork.UNIT), (True, 0.)])
def test_local_swap_and_all_null_outcomes(short, offset):
    # A two-singular-value operator with the two rails in the same frame.
    bound = 3*np.pi/8
    s = np.array([.047, .51])
    probes = np.array([[1., 2j], [2j, 1.]])/np.sqrt(5)
    mus = meter.moments(csr_matrix(np.diag(s)), probes, bound)
    table = meter.price_table(bound, short, offset)
    hits = meter.records(mus, table, Rounded())
    fit = meter.decode(hits)
    if not short and not offset:
        bill = work.estimate(hits)
        components = work.independent(mus, bound)
        close(bill["active"], components["active"])
    base = 1/36-int(short)*9/fork.UNIT
    for name, value in (("bias", 1/36), ("offset", offset), ("add", base+offset),
                        ("hole", base-offset), ("imbalance", base-1/36)):
        assert fit[name][0] <= value <= fit[name][1]
    # Evolve all 32 words. Two charges remain in the reference preparation.
    # An empty or full store changes the total word weight by one.
    links, gain = fork.capacity(bound)
    tree = fork.Fork(links-int(short), None)
    a, b = [tree.modes(gain, q, offset) for q in s]
    order = np.arange(32)
    ref = annihilate(4)
    h = np.kron(np.eye(8), a)+np.kron(np.eye(2), np.kron(b, np.eye(4)))
    number = np.array([int(x).bit_count() for x in order])
    close(h*(number[:, None]-number), 0.)
    initial = np.zeros(32, complex)
    for filled in (0, 1):
        ground = np.kron(*[np.r_[0., np.linalg.eigh(x[1:3, 1:3])[1][:, 0], 0.] for x in (b, a)])
        initial[16*filled:16*(filled+1)] = ground
        initial[16*(1-filled):16*(2-filled)] = 0.
        energy = np.vdot(initial, h @ initial).real
        close(h @ initial, energy*initial)
        propagate = expm(-1j*(h-energy*np.eye(32)))
        for j, v in enumerate(probes.T):
            for rail in range(2):
                c = v[0].conj()*annihilate(rail)+v[1].conj()*annihilate(2+rail)
                swap = (np.eye(32)-ref.T @ ref-c.conj().T @ c
                        +ref.T @ c+c.conj().T @ ref)
                close(swap @ swap, np.eye(32))
                close(swap*(number[:, None]-number), 0.)
                state = swap @ initial
                if not short and not offset:
                    cost = np.vdot(state, h @ state).real-energy
                    close(cost, bill["active"][j, rail, 1-filled])
                marked = state*((order >> 4) != filled)
                actual = [np.vdot(marked, marked).real]
                for _ in range(meter.STOP):
                    marked = propagate @ marked
                    # Orthogonal no-transfer branch has zero path overlap.
                    z = np.vdot(initial, swap @ marked)
                    actual.append((1-z.imag)/2)
                close(hits[j, rail, 1-filled]/meter.TRIALS, actual)


def test_intervals_and_identifiability():
    x = np.linspace(-meter.BAND, meter.BAND, 500)
    t = np.arange(1, meter.STOP+1)
    close(np.sin(np.outer(x, t)) @ meter.sine_coefficients(), x, 2e-12)
    blank = np.full((2, 2, 2, meter.STOP+1), meter.TRIALS//2)
    with pytest.raises(ValueError, match="separate"):
        meter.decode(blank)
    with pytest.raises(ValueError, match="Incomplete"):
        meter.decode(blank[..., :-1])


def test_small_and_full_encodings_on_a_registered_component():
    data = survey.recover()
    parent = transport.build(data, False)
    part, images = routing.centred(parent)
    bank = routing.build(part)
    probes = meter.probes(bank)
    close(probes.reshape(2, bank.size, 2).sum(axis=1), 0.)
    assert np.count_nonzero(probes, axis=0).tolist() == [136, 752]
    costs = meter.scan(bank, data.homes)
    h = data.homes[0]
    direct = comparison.independent(bank, h, costs[h])
    assert direct["shorter_margin"] > .4
    turns = spin.compare(bank, routing.chart.GROUP, images, data.homes)
    for row in turns.values():
        assert row["price"]["price"][0] < 1/36 < row["price"]["price"][1]
        assert min(row["probabilities"][3:]) > .006
    # Test the detector reduction on the smaller chart before the reserved bank.
    mus = forecast.neutral(bank)
    fit = costs[h]["balanced"]["result"]
    prompt = forecast.predict(mus, part.limit, fit)
    measured = comparison.observe(bank)
    result = comparison.check_tag(measured, prompt, np.random.default_rng(42))
    close(measured["quadratures"][0], measured["quadratures"][1])
    assert max(abs(result["difference"])) <= prompt["difference_width"]
    naive = dict(fit, add=fit["add"]+.01)
    bad = forecast.predict(mus, part.limit, naive)
    with pytest.raises(ValueError, match="local forecast"):
        comparison.check_tag(measured, bad, np.random.default_rng(42))
    assert wall.PITCH == .25
