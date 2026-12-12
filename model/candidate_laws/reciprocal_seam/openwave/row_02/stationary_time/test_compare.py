"""Sensitivity, held-out simultaneous reading and a one-step timing mismatch."""
from fractions import Fraction as F
import json
from pathlib import Path


def test_local_clock():
    folder = Path(__file__).parent
    r = json.loads((folder/'readings.json').read_bytes())
    supplier = json.loads((folder.parent/'catalogue_balance/supplier.json').read_bytes())
    assert r['manifest_sha256'] == supplier['manifest_sha256']
    assert r['first'] + r['second'] == supplier['sites']
    traces = {k: [[F(y) for y in x] for x in rows] for k, rows in r['responses'].items()}
    a, b = [p[0] for p in traces['10']], [p[1] for p in traces['01']]
    assert a == b == [0, F(1, 3), F(10, 27)]
    assert min(abs(x-y) for x in a for y in b if x != y) == F(1, 27)
    for left, right, both in zip(traces['10'], traces['01'], traces['11'], strict=True):
        assert [x+y for x, y in zip(left, right, strict=True)] == both
    # One record behind on the separate copies gives a detectable mismatch.
    assert a.index(a[2]) - b.index(b[1]) == 1
    # Simultaneous seeding ties B's first and second readings.
    assert traces['11'][1][1] == traces['11'][2][1]
    assert traces['11'][2][0] == F(8, 27)
    assert r['calibrated_proper_time_difference'] is None and r['rest_energy'] is None
