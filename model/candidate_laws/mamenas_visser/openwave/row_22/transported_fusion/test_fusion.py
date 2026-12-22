import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser.openwave.row_22.transported_fusion import decode, measure

HERE = Path(__file__).parent


def test_full_permutation_witness_on_noncommuting_materials():
    # Independent of the commuting equilibrium stocks used for the actual runs.
    rng = np.random.default_rng(22721)
    mats = []
    for _ in (0,1):
        x = rng.normal(size=(3,3)) + 1j*rng.normal(size=(3,3))
        x = x@x.conj().T
        mats.append(x/np.trace(x))
    a, r = mats
    rows = measure.receiver_rows(a, r, "AB_then_BC")
    np.testing.assert_allclose(sum(rows), 1., atol=1e-13)
    np.testing.assert_allclose(rows @ [1,-1,-1,1], np.trace(a@r@r).real, atol=1e-13)
    anti = (measure.I27-measure.AB-measure.AC-measure.BC+measure.AB@measure.BC+measure.BC@measure.AB)/6
    np.testing.assert_allclose(anti@anti, anti, atol=1e-13)
    assert np.linalg.matrix_rank(anti) == 1
    expected = (1-2*np.trace(a@r).real-np.trace(r@r).real+2*np.trace(a@r@r).real)/6
    np.testing.assert_allclose(np.trace(anti@np.kron(a,np.kron(r,r))).real, expected, atol=1e-13)


def test_decoder_rejects_vacancy_in_place_of_arriving_pin():
    counts = json.loads((HERE/"counts.json").read_text())
    decode.decode(counts)
    b = next(iter(counts["stations"].values()))["counts"]
    b["13-12/pin/pin/AB_then_BC"] = b["13-12/vacancy/pin/AB_then_BC"]
    with pytest.raises(AssertionError):
        decode.decode(counts)
