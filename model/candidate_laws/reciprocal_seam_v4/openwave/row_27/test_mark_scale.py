"""Validate isolated sign and slot calibration against the held registration."""

from itertools import combinations
import json

import numpy as np
import pytest

from . import mark_scale as m


def test_all_ranges_against_withheld_routes():
    receipt = json.loads(m.OUT.read_text())
    assert receipt == json.loads(json.dumps(m.report()))
    names, links, parity = m.screen_patch.read()
    data = m.screen_inputs.read()
    routes = m.screen_inputs.routes(
        dict(
            names=names,
            versions=parity,
            ports=np.array([[3, 1, 10], [0, 2, 8]])[parity],
            adjacent=links,
        ),
        data["observers"][1],
    )
    assert all(routes[n] == tuple(counts) for n, *counts in data["routes"])
    assert not set(receipt["held"]["names"]) & {n for n, *_ in data["routes"]}
    for key, links, count in (("original", 65, 273), ("blind", 2, 3), ("held", 20, 49)):
        item = receipt[key]
        assert (item["links"], item["compared"]) == (links, count)
        for (a, b), v in zip(
            combinations(item["names"], 2), item["squares"], strict=True
        ):
            square = (
                sum((x - y) ** 2 for x, y in zip(routes[a], routes[b], strict=True))
                // 2
            )
            if v is not None:
                assert square == v
            else:
                assert square != 1
    assert receipt["blind"]["squares"] == [1, 3, 1]


def test_direct_signed_field_and_local_handedness():
    ports, areas = m.field.chart()
    names, _, p = m.screen_patch.read()
    ears = [int(n) for n, q in zip(names, p, strict=True) if q and n in ports]
    # One row per available odd slot. Unknown exterior flux stays zero.
    microphones = [
        (o, k) for o in ears for k, v in enumerate(ports[o]) if v is not None
    ]
    face = np.full((len(microphones), 2), len(areas), int)
    for j, (o, k) in enumerate(microphones):
        for f, s in ports[o][k].items():
            face[j, int(s < 0)] = f
    for key in ("original", "blind", "held"):
        item = json.loads(m.OUT.read_text())[key]
        senders = item["names"]
        panel = {}
        for n in senders:
            flux = np.zeros((len(areas) + 1, 3))
            for j, u in enumerate(ports[n]):
                for f, s in u.items():
                    assert areas[f] > 0
                    flux[f, j] = s / (3 * areas[f])
            raw = flux[face[:, 0]] - flux[face[:, 1]]
            assert np.all(np.abs(raw[raw != 0]) >= 1 / 18 - 1e-14)
            for i in np.flatnonzero(np.any(raw, axis=1)):
                panel[n, *microphones[i]] = tuple(np.sign(raw[i]).astype(int))
        assert panel == m.signs(senders, ears, ports, areas, lambda n: 0)
        g, _ = m.match(panel)
        norm, _ = m.squared(senders, g)
        assert [norm.get(pair) for pair in combinations(senders, 2)] == item["squares"]
        if key == "original":
            # A local reflection disagrees around an observed circuit.
            x = 1597166611
            g[x] = {o: -i % 3 for o, i in g[x].items()}
            with pytest.raises(ValueError, match="circuit"):
                m.squared(senders, g)
        if key == "blind":
            for x, expected in ((1597149668, 1), (1597149691, 4)):
                reflected = {**g, x: {o: -i % 3 for o, i in g[x].items()}}
                assert (
                    m.squared(senders, reflected)[0][m.BLIND[0], m.BLIND[-1]]
                    == expected
                )
