import json

import numpy as np

from .survey import (
    HERE,
    SETTINGS,
    STOPS,
    evaluate,
    physical,
    region,
    response,
    transition,
)


def test_all_rims():
    result = evaluate()
    saved = json.loads((HERE / "result.json").read_text())
    assert result["pairs"] == 98
    for name, entry in result["settings"].items():
        prior = saved["settings"][name]
        assert entry["cases"] == prior["cases"]
        assert entry["visibility"] == prior["visibility"]
        assert all(beta > 0 for n, beta, *_ in entry["effects"])
        assert entry["effects"][1][-2:] == [True, True]
        assert [r[0] for r in entry["effects"]] == list(STOPS)


def test_hidden_positions_need_monitoring():
    reg, fields, _ = response.load()
    info = region(reg, SETTINGS[-1])
    inside = info[3]
    m = transition(info, fields[340], -4)[np.ix_(inside, inside)]
    u = physical(info, fields[340], -4)[np.ix_(inside, inside)]
    assert np.max(abs(m - abs(u) ** 2)) < 1e-12
    assert np.max(abs((m @ m) - abs(u @ u) ** 2)) > 1e-4
