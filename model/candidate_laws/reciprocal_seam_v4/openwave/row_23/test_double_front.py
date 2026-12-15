"""Check the sharp two-colour onset independently on 66 antisymmetric positions."""

import json

import numpy as np
from flint import acb, arb, ctx

from . import double_front as d

DATA = json.loads(d.OUT.read_bytes())


def test_writes():
    s, ext = d.apparatus()
    assert d.CIRCUIT[:2] == d.pair.EDGES[5] and d.CIRCUIT[-1] == d.CIRCUIT[0]
    for word, flux in zip(s.words, s.fluxes, strict=True):
        total = {}
        for a, b, val in ext + [
            (*e, val) for e, val in zip(s.edges, flux, strict=True)
        ]:
            total[a] = total.get(a, 0) + val
            total[b] = total.get(b, 0) - val
        assert {k: v for k, v in total.items() if v} == {1: -3, 2: 1} | {
            h: 1 for h, v in zip(s.owners, word, strict=True) if v
        }
    assert len(s.words) == 132


def test_forward_and_dose_ratios():
    fresh = d.report()
    for name in ("holders", "circuit", "doses"):
        assert list(fresh[name]) == DATA[name]
    for name, onset in (("single", 7), ("double", 9), ("additive", 17)):
        yes = np.array(DATA[name])
        assert np.max(abs(yes - np.array(fresh[name]))) < 3e-12
        odd = d.odd(yes)
        assert np.max(abs(odd[: onset - 1])) < 1e-12
        if onset <= d.LAST:
            assert abs(odd[onset - 1, 0]) > 0.00025
    spectrum = d.bands(np.array(DATA["double"]))
    assert np.max(abs(abs(spectrum) - np.array(DATA["magnitudes"]))) < 2e-12
    assert min(abs(spectrum[:, 0])) > 0.000053
    x = spectrum[:, 1] / (2 * spectrum[:, 0])
    assert np.max(abs(np.arccos(x) / 36 - 1 / 108)) < 1e-9
    assert np.max(abs(spectrum[:, 2] - (4 * x**2 - 1) * spectrum[:, 0])) < 2e-12
    assert np.max(np.array(fresh["held"])) < 2e-12


def end_rate(second, dose, time):
    """Apply every edge separately, including the circulating field in the first A."""
    g = arb.pi() / 4
    state = {(4, 5): acb(1), second: acb(1)}
    for n in range(time):
        for k in range(11):
            active = (n - k) % 2 == 0
            y = {}
            for sites, z in state.items():
                e = sum(i <= k for i in sites) - 1 + int(k == 5 and n == 0) * dose
                a = arb(e**2) / 108
                left, right = k in sites, k + 1 in sites
                if not active or left == right:
                    weight = acb(0, -a).exp()
                    if active and left and right:
                        weight *= acb(0, -1)
                else:
                    diff = -1 if left else 1
                    h = (a - arb((e + diff) ** 2) / 108) / 2
                    w = (g * g + h * h).sqrt()
                    common = acb(0, -g - a + h).exp()
                    weight = common * acb(w.cos(), -h * w.sin() / w)
                    moved = tuple(i - diff if i in (k, k + 1) else i for i in sites)
                    y[moved] = y.get(moved, acb(0)) + z * common * acb(
                        0, g * w.sin() / w
                    )
                y[sites] = y.get(sites, acb(0)) + z * weight
            state = y
    assert abs(sum(abs(z) ** 2 for z in state.values()) - 2) < arb("1e-20")
    return sum(abs(z) ** 2 for (i, _), z in state.items() if i == 0) / 2


def test_front_certificates():
    with ctx.workprec(152):
        for key, second, time, lo, hi in (
            ("double", (6, 7), 9, "-.00025508", "-.00025506"),
            ("single", (4, 6), 7, ".0076554", ".0076556"),
        ):
            minus, plus = [end_rate(second, dose, time) for dose in (-9, 9)]
            difference = (minus - plus) / 2
            assert arb(lo) < difference < arb(hi)
            for j, r in ((2, minus), (4, plus)):
                assert abs(r - DATA[key][time - 1][j]) < arb("1e-12")
