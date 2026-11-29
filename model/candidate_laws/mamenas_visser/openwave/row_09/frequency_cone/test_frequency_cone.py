import copy
import json
import math
from pathlib import Path

import numpy as np
import pytest

from .experiment import code, emitted, evolve, modes, route
from .readout import reduce_arrivals, reduce_sector, speeds

HERE = Path(__file__).resolve().parent


@pytest.mark.parametrize("sector", [0, 1])
def test_opposite_half_zone_complements_for_any_emitted_spin(sector):
    rails, coin = code(sector)
    n = 16
    for i in range(n//2):
        q = math.tau*i/n
        pos, neg = [np.outer(x,x.conj()) for x in modes(coin,q)]
        opp, _ = modes(coin, q+math.pi)
        np.testing.assert_allclose(neg, np.outer(opp,opp.conj()), atol=1e-14)
        np.testing.assert_allclose(pos+neg, np.eye(2), atol=1e-14)
    _, rho = emitted(sector)
    wave = np.zeros((n,2), complex)
    vals, vecs = np.linalg.eigh(rails.conj().T @ rho @ rails)
    wave[0] = vecs[:,-1] * math.sqrt(vals[-1])
    after = evolve(wave, coin, route(1))
    np.testing.assert_allclose(np.linalg.norm(after)**2, 0.5/16, atol=1e-13)
    assert set(np.flatnonzero(np.linalg.norm(after,axis=1)>1e-12)) == {1,n-1}


def test_independent_flight_rejects_a_reversed_temporal_plate():
    board = json.loads((HERE/"records.json").read_text())[0]["boards"][0]
    data = copy.deepcopy(board["sectors"]["0"])
    data["calibrated_temporal"][1].reverse()
    with pytest.raises(ValueError, match="opposite calibrated frequency"):
        reduce_sector(data,board["spatial"],speeds(board["pulse"],8),8)


def test_reducer_rejects_substituted_parked_actual_emission():
    entry = json.loads((HERE/"records.json").read_text())
    arrivals = json.loads((HERE/"arrivals.json").read_text())
    arms = arrivals[0]["boards"][0]["sectors"][0]["upper"]
    arms["active"]["owner"] = arms["parked"]["owner"]
    with pytest.raises(ValueError, match="wrong emitted-packet position"):
        reduce_arrivals(arrivals,entry)
