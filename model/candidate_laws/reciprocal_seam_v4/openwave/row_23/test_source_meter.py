"""Independent propagation on the packed and all four accessible transferred words."""

import json
from math import comb, hypot, pi

import numpy as np
import pytest
from scipy.linalg import expm

from . import mutual_price
from . import source_meter as s

DATA = json.loads(s.OUT.read_text())


def test_receiver_and_unseen_offsets():
    assert s.read()["loop"] == DATA["loop"]
    assert s.EDGE == (1950, 1938)
    for row in DATA["panels"]:
        f, j = row["field"], row["kick"]
        words = [(5,) * 8 + (0,) * 8]
        for k in (7, 6):
            for i in (8, 9):
                word = list(words[0])
                word[k], word[i] = 0, 5
                words.append(tuple(word))
        base = np.array([f, -3 - f] * 7 + [f])
        stock = np.array(words) == 5
        fields = base + 3 * np.cumsum(1 * stock[0] - stock, axis=1)[:, :-1]

        def gate(links, shift=0, fee=0, offset=0):
            electric = fields.copy()
            electric[:, 8] += shift
            h = np.diag((electric**2).sum(axis=1) / 108 + offset * stock.sum(axis=1))
            for k in links:
                for a, w in enumerate(words):
                    other = list(w)
                    other[k], other[k + 1] = w[k + 1], w[k]
                    # The initial bridge acts on the sharp launch only.
                    if tuple(other) not in words:
                        assert k == 7 and a > 1
                        continue
                    b = words.index(tuple(other))
                    if a == b:
                        h[a, a] += fee
                    else:
                        h[a, a] += pi / 4
                        h[a, b] -= pi / 4
            return expm(-1j * h)

        def delayed(u, rho):
            result = np.zeros_like(rho)
            for n in range(s.WAITS + 1):
                result += (comb(s.WAITS, n) / 2**s.WAITS) * rho
                rho = u @ rho @ u.conj().T
            return result

        v = gate([7])[:, 0]
        initial = np.outer(v, v.conj())
        for fee, offset in [(0, 0), (0.0002, 0), (0, 0.31)]:
            u, p = [gate(range(0, 15, 2), v, fee, offset) for v in (0, j)]
            first = u @ initial @ u.conj().T
            before = delayed(u, initial)
            out = p @ before @ p.conj().T
            rates = [
                np.diag(x).real @ stock[:, 8]
                for x in (
                    initial,
                    first,
                    u @ first @ u.conj().T,
                    before,
                    out,
                    delayed(u, out),
                )
            ]
            np.testing.assert_allclose(rates, row["inner"], atol=2e-12, rtol=0)


def test_lifts_and_control():
    records = DATA["panels"]
    unit = s.fit(records[:2])
    assert 0.00925917 < unit.a < 1 / 108 < unit.b < 0.00925935
    assert s.bounds(unit) == DATA["coefficient"]
    for row in records:
        expected = row["measured"]
        assert s.infer(row, unit) == expected
        assert expected["aliases"] == 54
        a, b = expected["detuning_in_squares"]
        v = 6 * row["field"] + 9
        assert v - 0.00028 < a < v < b < v + 0.00028
        h = hypot(pi / 4, v / 216)
        lo, hi = expected["gap_in_squares"]
        assert lo < 216 * h < hi
        x, y = expected["predicted_pair"]
        assert x < row["held_phase"][0] < row["held_phase"][1] < y
        assert x < 2 * h - pi / 2 < y and y - x < 1e-7
    pred = records[0]["measured"]["predicted_pair"]
    assert DATA["held_with_fee"][0] > pred[1] + 0.00039
    assert pred[0] < DATA["held_with_fee"][0] - 2 * DATA["equal_fee"] < pred[1]
    changed = s.trial(-1, pulse_multiplier=1.25)
    assert changed["inner"][:4] == records[0]["inner"][:4]
    with pytest.raises(ValueError, match="unique"):
        s.fit([changed, records[1]])


def test_held_overlap():
    held = json.loads(mutual_price.OUT.read_text())
    for field in (-1, 0):
        for changed in (False, True):
            rates = {
                panel["overlap"]: mutual_price.analyse(panel["rates"])[1]
                for panel in held["panels"]
                if panel["field"] == field and panel["changed"] == changed
            }
            n = np.array(held["stops"])[:, None]
            residual = np.angle(
                rates[7] / rates[4] * np.exp(6j * np.mean(DATA["coefficient"]) * n)
            )
            if changed:
                assert np.min(abs(residual) / n) > 0.0019
            else:
                assert np.max(abs(residual) / n) < 1e-9
