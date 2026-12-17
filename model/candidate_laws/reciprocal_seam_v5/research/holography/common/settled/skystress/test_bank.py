from fractions import Fraction as F

import numpy as np
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skystress import (
    bank,
)


def test_registered_switch():
    data = bank.run()
    assert data["exchange_k_from_fresh_sign_readers"] == [
        [1, 0],
        [1],
        [1, 1],
        [1],
        [1, 0],
    ]
    for key, expected in (("parked", 0), ("BA_load", 1)):
        f, r = (data["registered"][key + "_" + d] for d in ("forward", "reverse"))
        assert f["net_k"] == expected and r["net_k"] == -expected
        assert abs(2 * f["extra_B"] - expected) < 1e-12


def test_controller():
    rec = bank.finite_bank()
    assert rec["A_given_flag"] == {
        "controlled": 1,
        "loan_recorded": 0.5,
        "autonomous": 0,
    }
    # Returning a work bank for some inputs is weaker than implementing
    # the complete swap. Verify both eigenspaces using the native gate.
    U = bank.sky.product((2, 2))
    assert np.allclose(U[2:4, 2:4] / U[0, 0], bank.sky.PAULI[0], rtol=0, atol=1e-12)


def test_matched_prefixes():
    for i in range(33):
        s = F(i, 32)
        d = bank.prefix(s)
        assert sum(map(F, d["signed_per_AC_k"])) == 0
        assert F(d["r"]) - F(3, 4) == s / 8
        assert F(d["increment_k"]["BA_load"]) - 1 == 2 * F(
            d["extra_B_slope"]["BA_load"]
        )
        assert F(d["increment_k"]["parked"]) == 1
        assert F(d["r_marked"]) - F(3, 4) == s / 16
