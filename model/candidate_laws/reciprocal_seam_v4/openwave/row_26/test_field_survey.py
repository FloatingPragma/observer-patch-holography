"""Exact colour blindness and a charged readout on each enrolled star."""

from fractions import Fraction
from itertools import combinations_with_replacement, product
import json

from flint import acb, arb, ctx
import numpy as np
from scipy.linalg import expm

from ... import dynamics
from . import matched_sources as src


def registration():
    n = src.n
    data = json.loads(n.reg.OUT.read_bytes())
    n.reg.verify(data)
    record = json.loads(n.OUT.read_bytes())
    assert record["manifest_sha256"] == n.reg.DIGEST
    assert tuple(record["visit_order"]) == n.VISITS
    names = record["holders"]
    assert [names[k] for k in n.reg.LABELS] == n.reg.KEYS
    assert [names["H"], names["I"]] == [1549354375, 1549354418]
    return names, dict(zip(n.reg.LABELS, data["records"], strict=True))


def test_untouched_field():
    registration()
    # Each local basis word interchanges with exactly zero electric kick.
    # Hence every matrix unit |ab><cd| keeps both flux indices.
    assert dynamics.CHARGE_THIRDS[1:4] == (1, 1, 1)
    for a, b in product((1, 2, 3), repeat=2):
        for flux in (-3, 0, 1):
            out = dynamics.swap_term(a, b, flux)
            assert (out.left, out.right, out.flux) == (b, a, flux)
    # The two directions do change both switches independently, with every
    # simultaneous pair marginal held. This recalculates all five layers.
    replay = src.report()
    assert replay["determinant"] != 0
    assert json.loads(json.dumps(replay, default=str)) == json.loads(
        src.OUT.read_bytes()
    )


def star_rates(names, sites, inputs=None):
    # Use all 27 inputs. Form the central derivative independently from the
    # symmetric and alternating projectors on three distinguishable sites.
    ops = np.eye(27).reshape((3,) * 6)
    x = ops.swapaxes(0, 1).reshape(27, 27)
    y = ops.swapaxes(1, 2).reshape(27, 27)
    diag = np.eye(27)
    even = diag + x @ y + y @ x
    odd = x + y + x @ y @ x
    derivative = diag / 12 - (even + odd) / 40 - (even - odd) / 8
    for j in range(3):
        assert (
            np.max(abs(np.trace(derivative.reshape((3,) * 6), axis1=j, axis2=j + 3)))
            < 1e-15
        )
    probe, hub, left, right = [names[k] for k in sites]
    edges = [(probe, hub), (hub, left), (hub, right)]
    # GI precedes DG in the native sort. Include that extra visit on G's star.
    offset = int(sites == "DGHI")
    order = [(i - offset) % 3 for i in range(3)]
    if inputs is None:
        inputs = np.stack([diag / 27, derivative])
    out = np.zeros((4, 4, len(inputs)))
    dephased = np.zeros(len(inputs))
    for stock in combinations_with_replacement((1, 2, 3), 3):
        labels = {probe: 5, **dict(zip((left, hub, right), stock, strict=True))}
        sec = dynamics.Sector(
            [edges[i] for i in order], labels, [(-3, -1, -1)[i] for i in order]
        )
        assert sec.exterior == (0,) * 4 and sec.layers == ((0,), (1,), (2,))
        side = [sec.owners.index(i) for i in (probe, hub, left, right)]
        positions = np.array([side.index(w.index(5)) for w in sec.words])
        returns = positions == 0
        assert np.array_equal(returns, np.array(sec.fluxes)[:, offset] == -3)
        ix = [
            sum(
                (w[i] - 1) * k
                for i, k in zip([side[2], side[1], side[3]], (9, 3, 1), strict=True)
            )
            for w in sec.words
            if w[side[0]] == 5
        ]
        rho = inputs[:, ix, :][:, :, ix]
        v = np.eye(len(sec.words))[:, returns]
        turns = [expm(-1j * sec._generator(k)) for k in sec.layers]
        if offset:
            v = turns[0] @ v
        for j in range(4):
            turn = turns[(j + offset) % 3]
            v = turn @ v
            if j == 0:
                split = np.array([v * returns[:, None], v * (~returns)[:, None]])
            else:
                split = turn @ split
            for k in range(4):
                z = v[positions == k]
                out[j, k] += np.trace(rho @ (z.conj().T @ z), axis1=1, axis2=2).real
        for z in split[:, returns]:
            dephased += np.trace(rho @ (z.conj().T @ z), axis1=1, axis2=2).real
    return out, dephased


def test_same_source_charged_control():
    names, rows = registration()
    with ctx.workprec(128):
        g, x = arb.pi() / 4, arb(1) / 27
        v = (g * g + x * x).sqrt()
        a, b = acb(v.cos(), -x * v.sin() / v), acb(0, g * v.sin() / v)
        left = a * a * acb(0, 2 * (g - x)).exp()
        right = b * b * a.conjugate() ** 2
        cross = left * right.conjugate()
        j = 2 * cross.imag
        plain = abs(left) ** 2 + abs(right) ** 2
        p = plain + 2 * (cross * acb(arb(1) / 3, -arb(4) / 9)).real
        assert abs(j + arb("0.2415393873774")) < 1e-13
        assert abs(p - arb("0.1837381439496")) < 1e-13
        data = json.loads(src.OUT.read_bytes())
        dw = list(map(Fraction, data["trials"]["opposite"]["high_minus_low"]["switch"]))
        assert dw[0] == -dw[1] == Fraction(900029, 972238848)
        assert (
            abs(j * dw[0].numerator / dw[0].denominator + arb(".0002235998425")) < 1e-13
        )
    for sites, order in (("DGHI", [10, 11, 9]), ("CBFA", [4, 15, 26])):
        row = rows[sites[1]]
        ranks = {}
        for i, slot in enumerate(row["slots"]):
            assert row["offers"] >> i & slot["other_offers"] >> slot["reply"] & 1
            assert slot["rank"] == slot["reverse"]
            ranks[slot["neighbour"]] = slot["rank"]
        assert [ranks[names[k]] for k in (sites[0], *sites[2:])] == order
        out, marked = star_rates(names, sites)
        np.testing.assert_allclose(out[:3, :, 1], 0, atol=1e-14)
        np.testing.assert_allclose(out[3, 0], [float(p), float(j)], rtol=0, atol=1e-14)
        np.testing.assert_allclose(marked, [float(plain), 0], rtol=0, atol=1e-14)


def test_registered_parity_branches_feed_the_charged_probe():
    # Four independent branch contributions. Use the native partial swaps
    # between the two parity records and never record the probe's route.
    from .flag_history import EYE, X, Y

    names, _ = registration()
    inputs = []
    for a, b in product((1, -1), repeat=2):
        branch = EYE / np.sqrt(27)
        for sign, swap in ((a, X), (b, Y)):
            branch = (EYE + 1j * swap) @ branch / (1 + 1j)
            branch = (EYE + sign * swap) @ branch / 2
        inputs.append(branch @ branch.conj().T)
    inputs = np.array(inputs)
    keep = np.array([0.6, 1, 0.8, 0])
    bins = np.stack([keep, 1 - keep])
    frequencies = inputs.trace(axis1=1, axis2=2).real
    rates = bins @ frequencies
    np.testing.assert_allclose(rates, [2 / 3, 1 / 3], atol=1e-14, rtol=0)
    for sites in ("DGHI", "CBFA"):
        out, marked = star_rates(names, sites, inputs)
        np.testing.assert_allclose(
            out.sum(axis=1), np.tile(frequencies, (4, 1)), atol=1e-14, rtol=0
        )
        by_bin = (out @ bins.T) / rates
        np.testing.assert_allclose(
            by_bin[:3, :, 0], by_bin[:3, :, 1], atol=1e-14, rtol=0
        )
        plus, minus = by_bin[3, 0]
        np.testing.assert_allclose(
            [plus, minus], [0.1703192890952765, 0.2105758536581771], atol=1e-14, rtol=0
        )
        assert abs(6 * (plus - minus) + 0.24153938737740352) < 1e-13
        np.testing.assert_allclose(
            bins @ marked / rates, 0.312738597456, atol=1e-12, rtol=0
        )
