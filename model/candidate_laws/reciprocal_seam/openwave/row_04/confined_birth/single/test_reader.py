from model.candidate_laws.reciprocal_seam.openwave.row_04.confined_birth.single.read import (
    check,
    decode,
    OUTPUT,
    RAW,
    THRESHOLD,
)
from model.candidate_laws.reciprocal_seam.openwave.row_04.confined_birth.single.meter import (
    pulse,
)
from fractions import Fraction as Q
from itertools import product
import json
import sympy as sp
from scipy.stats import norm
import pytest


def test_windows():
    banks = json.loads(RAW.read_bytes())
    out = check(banks)
    assert out["rates"] == dict(flat=27, zero_beat=14, active_beat=41, held=660)
    assert out == json.loads(OUTPUT.read_bytes())
    assert [
        out[k] for k in ("raw_transfers", "raw_zero_oscillations", "windows", "words")
    ] == [14, 3, 1230, 82]
    for contact, bank in zip(out["contacts"], banks, strict=True):
        for (w, g, c), series in zip(contact["words"], bank, strict=True):
            assert decode(w, w, w) == (w, False)
            assert decode(*([Q(g)] * 3)) == (w, False)
            for n in range(15):
                for noise in product([-1, 1], repeat=3):
                    assert decode(
                        *(Q(series[n + j]) + Q(noise[j], 100) for j in range(3))
                    ) == (w, bool(Q(c)))
    banks[0][0][3] = "1"
    with pytest.raises(AssertionError):
        check(banks)


def test_meter():
    out = json.loads(OUTPUT.read_bytes())
    special = [
        x["faces"]
        for x in json.loads((OUTPUT.parent.parent / "records.json").read_bytes())[
            "records"
        ]
        if x["N"] == 6
    ]
    for b in out["meter"]:
        p = Q(b["p"])
        k = 42 * p
        t = sp.Matrix(pulse(p))
        J = sp.zeros(5)
        J[1, 2], J[2, 1], J[3, 4], J[4, 3] = k, -k, 1, -1
        assert t * J * t.T == J
        w = [Q(9, 7), -Q(11, 7), Q(9, 7)]
        assert (
            -k * (w[0] * w[1] + w[1] * w[2] + Q(11, 9) * w[0] * w[2])
            == t[3, 4]
            == Q(b["shear"])
        )
        patterns = [
            (v, float(Q(g)))
            for r in out["contacts"]
            if (r["faces"] in special) == (p == Q(3, 14))
            for v, g, _ in r["words"]
        ]
        assert len(patterns) == b["patterns"]
        h = float(THRESHOLD)
        for noise, label in [
            (0.25, "corrected_worst"),
            ((0.25**2 + 4 * float(t[3, 4]) ** 2) ** 0.5, "uncompensated_worst"),
        ]:
            rates = [
                norm.cdf(h, abs(g), noise)
                if v
                else norm.cdf(-h, g, noise) + norm.sf(h, g, noise)
                for v, g in patterns
            ]
            assert abs(max(rates) - b[label]) < 6e-11
