"""Recount the other endpoint of every Loom contact."""
import numpy as np

from ..chime import sphere
from ..unison import pair_inventory
from . import inventory


def test_prices_and_witnesses():
    data = inventory.run()
    assert len(data) == 8
    for key, row in data.items():
        log = inventory.packet(key)[0]
        words = sphere._codes(log).reshape(row['homes'], -1, 3)
        i, k = np.nonzero(np.asarray(log['partners']) < np.arange(len(words))[:, None])
        local = words[i, :, k]
        reverse = np.stack([(local == c).sum(axis=1) for c in [58,22,40]], axis=1)
        assert all(row[k] == v for k, v in pair_inventory.exposure(reverse).items())
        remaining = row['pairs']-np.cumsum(((local == 58) | (local == 22)).sum(axis=0))
        assert np.all(remaining[:-1] > 0) and remaining[-1] == 0
    level2 = [v for k, v in data.items() if k.startswith('L2-')]
    assert sum(x['holds'] for x in level2) == 162013
    assert sum(x['pairs'] for x in level2) == 171
    assert max(float(x['stationary']) for x in level2) < 1.08e-10
    assert [x['rejected_through'] for x in level2] == [[1006,68], [495,37], [336,0], [214,0]]
