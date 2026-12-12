"""Audit the entire two-slot effect, including phase, spectator and null controls."""

from math import sqrt

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_electric as e


def decoded(effects):
    return sum(weight*effects[i, 2*a+b] for i, (_, _, _, (a, b), weight)
               in enumerate(e.MENU))


def test_phase_and_whole_effect():
    # Build the target by antisymmetrizing each distinct pair independently.
    v = np.eye(16).reshape(4, 4, 16)
    odd = sum(np.outer(v[i, j]-v[j, i], v[i, j]-v[j, i])/2
              for i, j in zip(*np.triu_indices(4, k=1)))
    np.testing.assert_allclose(e.pulse("charge"), [1, 1, 1j, 1j], atol=1e-14)
    np.testing.assert_allclose(e.pulse("load"), [1, 1j, 1j, -1], atol=1e-14)
    for sign in (-1, 1):
        m = e.instruments(sign=sign)
        for setting in m:
            np.testing.assert_allclose(setting.sum(axis=0), np.eye(16), atol=1e-14)
            assert np.linalg.eigvalsh(setting).min() > -1e-14
        even = np.diag(np.ones(16)-np.eye(4).ravel())-odd
        np.testing.assert_allclose(decoded(m), odd if sign == 1 else even, atol=1e-14)
        # Each setting matters for a general two-letter distribution.
        for term in range(5):
            drop = m.copy()
            drop[term] *= 0
            assert np.linalg.norm(decoded(drop)-decoded(m)) > .1
    assert np.linalg.norm(decoded(e.instruments(gain=.5))-odd) > 1


def test_independent_reciprocal_outcomes():
    # All local inputs lead to orthogonal terminal records within each instrument.
    for name in ("swap", "find_D", "find_V"):
        peer = e.D if name == "find_V" else e.V
        seen = set()
        for x, chance in zip(e.LABELS, e.change(name), strict=True):
            terms = ([e.swap_term(x, peer, -6)] if name == "swap"
                     else e.repair_terms(x, peer, -6))
            p = total = 0.
            for t in terms:
                record = t.left, t.right, t.flux, t.collar
                assert record not in seen
                seen.add(record)
                diff = e.CHARGE_THIRDS[peer]-e.CHARGE_THIRDS[t.right]
                assert diff == t.flux+6 == e.CHARGE_THIRDS[t.left]-e.CHARGE_THIRDS[x]
                total += float(t.amplitude)**2
                if diff:
                    assert diff == (-3 if name == "find_V" else 3)
                    p += float(t.amplitude)**2
            assert abs(total-1) < 1e-14 and abs(p-chance) < 1e-14


def test_electric_decoder_including_contamination():
    price = 5-sqrt(10)/2
    last = (5-sqrt(5))/2
    copied = price+15*(2093/90+323/(30*sqrt(10)))/66
    expected = dict(zero=0., one=0., last=last, direct=price, prepared=price,
                    copied=copied, coherent=6.5, second=price)
    data = e.run()
    for name, result in data["panels"].items():
        lo, hi = e.read(result["counts"])
        assert lo < expected[name] < hi and hi-lo < .002
    for name, delta in (("zero", price), ("last", price-last)):
        lo, hi = data["excess"][name]
        assert lo < delta < hi
    assert data["panels"]["coherent"]["price"][1] < 155/23
    for control in data["controls"].values():
        assert control["price"][0] > price+2
    counts = data["panels"]["prepared"]["counts"]
    with pytest.raises(ValueError, match="Missing"):
        e.read(counts[1:])
    counts[0][0] -= 1
    with pytest.raises(ValueError, match="Incomplete"):
        e.read(counts)
