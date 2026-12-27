"""Index and multiplicity checks on deliberately converging contact paths."""
import json

import numpy as np
import pytest

from ...janus.fields.transit.erasure import contacts
from .detector import opposite
from .return_path import paths


@pytest.mark.parametrize("n,r", [(20, 2), (80, 2), (80, 3)])
def test_converging_choices(n, r):
    near = contacts(n)
    when = np.full((2, n), r)
    x = np.ones((2, 3*n), dtype=int)
    routes = np.zeros((2, n, r+4 if n == 20 else 7), dtype=int)
    switches = np.ones_like(routes)
    fresh = np.ones((2, 3*n, routes.shape[2]), dtype=int)
    sent = np.ones_like(fresh)
    # Three paths meet at home 0. Only two make the last turn. The two
    # releases have opposite switch signs at the same home and entry.
    routes[:, 1:, r+2] = 1
    switches[1, 0, r+2] = -1
    for i, j in enumerate(near[0]):
        k = near[j].index(0)
        direction = 1 if i == 0 else -1
        h = near[j][(k-direction) % 3]
        a = 3*h + near[h].index(j)
        b = 3*j + near[j].index(h)
        c = 3*j + k
        x[:, a] = (-1, 1)
        routes[:, j, r+1] = direction
        fresh[:, c, r+2] = 1
        fresh[:, c, r+3] = -1
        if i < 2:
            routes[:, j, r+3] = -direction
            sent[:, b, r+3] = -1

    panel = paths(opposite(near), when, x, routes, switches, fresh, sent)
    assert json.loads(json.dumps(panel)) == panel
    assert [row["r"] for row in panel] == ([2] if n == 20 else [2, 3])
    assert panel[r-2] == dict(
        r=r, paths=12*n, scheduled=12*n, eligible=12*n, turned=18, reflected=6,
        b_distinct=2, b_weight2=18, early_sum=-6, b_sum=6, sharp=4,
        sharp_distinct=2, sharp_weight2=8, sharp_plus=1, live_matches=4,
        fixed_matches=2, sharp_live_sum=4, sharp_fixed_sum=0)
    if n == 80:
        assert panel[3-r]["scheduled"] == panel[3-r]["sharp"] == 0
