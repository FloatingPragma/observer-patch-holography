"""Check the separate terms, the dependent case and a detectable positive control."""
from fractions import Fraction as F
import json

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.catalogue_balance import rest


def test_two_rims():
    receipt = json.loads((rest.listeners.HERE/'rest.json').read_text())
    cases = receipt['arms']
    assert receipt['matter_rest_energy'] is None
    # The common B-C side has a six-corner face and a twelve-corner face.
    # The one-hop reading on the latter isolates propagation.
    s, t = [F(21), F(3)], [F(3), F(0)]
    d = [F(7,9)*3, F(1,3)]
    assert rest.fit(s,t,d) == (F(1,9),0)
    assert rest.fit(s,t,[d[0]+F(1,3),d[1]]) == (F(1,9),F(1,9))
    with pytest.raises(ValueError):
        rest.fit([F(0)]*2,[F(0)]*2,[F(0)]*2)
    a = -F(cases['one']['after'][1])/3
    mu = (3 - F(cases['one']['after'][0])-21*a)/3
    assert (a,mu) == (F(1,9),0)
    for key in ('two','reversed','double'):
        assert list(map(F,cases[key]['after'])) == [6-6*mu-F(81,2)*a,-3+3*mu+15*a]
