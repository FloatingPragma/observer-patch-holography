"""Recover the geometric contradiction and the held force result from the recorded bins."""
import json
from pathlib import Path

import numpy as np


def read_work(banks):
    total = 0.
    for key, bank in banks.items():
        sign, momentum = map(int, key.split('/'))
        counts = bank['draws']
        total += sign * np.sign(momentum) * np.dot(bank['E'],counts) / sum(counts) / 16
    return total


def test_ranges_and_work():
    data = json.loads(Path(__file__).with_name('records.json').read_text())
    for station in data['stations']:
        ranges = station['range_records']
        a,b,c = data['axes']
        assert [ranges['0'][v][0] for v in (a,b,c)] == [2,2,2]
        assert [ranges[str(a)][b][0],ranges[str(a)][c][0],ranges[str(b)][c][0]] == [2,4,4]
        held = {h['port']:h for h in station['held']}
        assert len(held) == 10
        for h in held.values():
            forward,reverse = map(read_work,h['work']['banks'])
            unit = station['positive_unit']['raw']['work_odd'][0]
            assert np.isclose((forward-reverse)/unit*data['ages']/16,h['work']['reading'][0])
            assert h['finite_residual'][1] <= 0 <= h['finite_residual'][2]
            assert h['inverse_residual'][1]*h['inverse_residual'][2] > 0
        assert [(held[p]['r'],held[p]['s']) for p in (25,50)] == [(6,12),(6,12)]
        assert held[50]['work']['reading'][1] - held[25]['work']['reading'][2] > .108
        assert station['cut']['reading'] == [0,0,0]
