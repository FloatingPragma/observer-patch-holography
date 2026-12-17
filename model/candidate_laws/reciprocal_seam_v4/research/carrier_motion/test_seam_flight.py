"""Independent checks of the causal inverse and its controls."""

import json
from fractions import Fraction as F

import pytest

from . import seam_flight as fit
from . import seam_flight_audit as audit
from . import seam_flight_source as source
from . import seam_flight_spin as spin


def test_receipts():
    for module in [source, fit, audit, spin]:
        assert module.make() == json.loads(
            (fit.HERE / f"{module.__name__.split('.')[-1]}.json").read_bytes()
        )


def test_cardinal():
    for x in [F(1, 8), F(-3, 17), F(1), F(3, 4)]:
        samples = {j: audit.cardinal(F(j) - x, F(j) - x)[0] for j in range(-8, 9)}
        assert sum(samples.values()) == 1
        assert sum(k * y for k, y in samples.items()) == x
        assert sum((k - x) ** 2 * y for k, y in samples.items()) == 1
    # One-way transverse moment identities on the exact trigger grid.
    for d in [F(3, 128), -F(1, 32)]:
        for r in [F(13, 4), F(4)]:
            y = {F(j, 8): audit.transverse(F(j, 8) - d, r) for j in range(19, 44)}
            assert sum(y.values()) == F(3) / r**5
            assert sum(k * v for k, v in y.items()) / sum(y.values()) == d
            var = sum((k - d) ** 2 * v for k, v in y.items()) / sum(y.values())
            assert 3 * (F(1, 64) - var) == r * r


def test_reference_free():
    data = json.loads(fit.DATA.read_bytes())

    def contained(interval, value):
        return interval[0] <= value * fit.SCALE <= interval[1]

    facts = fit.infer(data)
    for h, (d, r, _) in source.PAIRS.items():
        report = facts["links"][h]
        assert contained(report["local_one_way"]["range"], r)
        assert contained(report["local_one_way"]["lead"], d)
        assert contained(report["common_lead"], d)
        for key, target in report["predicted"].items():
            if key == "even":
                continue
            a, b = source.FILTERS[key]
            for bound in [target, report["inferred"][key]]:
                assert (
                    bound[0] ** 2
                    < (F(r) ** 2 + (F(a) - F(b)) ** 2) * fit.SCALE**2
                    < bound[1] ** 2
                )


def test_controls():
    for setting in ["no signed channel", "erase trigger", "one way clock"]:
        data = json.loads(fit.DATA.read_bytes())
        row = data["trials"]["S"]["L"]
        if setting == "no signed channel":
            row["means"]["flip"] = row["means"]["same"]
        elif setting == "erase trigger":
            row["means"]["plain"] = [0] * 25
        else:
            row["transverse"].insert(0, row["transverse"].pop())
        with pytest.raises(ValueError):
            fit.infer(data)


def test_unconditional_spin():
    w = spin.C.mpc(".8", "-.4")
    amp = spin.C.mpf(2) ** (-15)
    assert abs(spin.estimate(amp, w) - spin.C.mpf("3.7376")) < spin.C.mpf("1e-7")
    # Real overlap alone gives zero signed derivative.
    assert abs(spin.estimate(amp, spin.C.mpc(".8", 0))) < spin.C.mpf("1e-28")
