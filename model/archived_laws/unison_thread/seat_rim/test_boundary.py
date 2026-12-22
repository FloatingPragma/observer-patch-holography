"""Contrast three coarse observations on exactly the same delivered packets."""

from math import prod, log
import json
import numpy as np
from ...chime import delivery, sphere
from ..reading_check import check_readings
from . import front, pair, deadline, read, repeat_run, partition_run
from .front import SEATS, OBSERVERS


def test_fronts():
    r = front.report()
    assert r["joint_observed"] == [125, 126, 128]
    check_readings(
        json.loads(json.dumps(r, allow_nan=False)),
        json.loads((read.r.HERE / "front.json").read_bytes()),
    )
    results = {}
    for e in (read.r, repeat_run, partition_run):
        for key, settings, a in read.packets(e.VIEW, e):
            w = a["word"][4]
            groups = tuple(
                int(np.flatnonzero((w[list(G), 2] // 3 % 3) != 1)[0]) for G in SEATS
            )
            results[groups] = w
    fields = sorted(results)
    grid = np.stack([results[k] for k in fields])
    links = read.r.old.prior.read(read.r.old.KEY)[0]["neighbors"]
    assert np.array_equal(np.sort(links, axis=1), a["neighbors"])
    for h in OBSERVERS:
        _, routes = delivery.receive(
            dict(neighbors=links, flood=sphere._flood(links)),
            [dict(home=i, neighbors=link) for i, link in enumerate(links)],
            h,
        )
        for j, row in enumerate(r["fronts"][h]):
            inside = [o for o, v, _ in routes if v <= j]
            assert len(inside) == row["origins"]
            flat = grid[:, inside].reshape(128, -1)
            _, classes, N = np.unique(
                flat, axis=0, return_inverse=True, return_counts=True
            )
            count = N[classes.reshape(-1)]
            raw = [
                prod(row["completions"][g][x] for g, x in enumerate(k)) for k in fields
            ]
            assert np.array_equal(count, raw)
            logs = np.log(count)
            assert abs(logs[64:].mean() - logs[:64].mean() - row["slope"]) < 1e-12


def test_clock_bound():
    r = deadline.report()
    assert r["global_gap"] > 0.06
    assert r["upper"] < r["required"]
    for panel in r["panels"].values():
        assert panel["gate"] + panel["absent"] == panel["total"]
        assert panel["marks"] == sum(n for _, _, n in panel["seats"])
    assert json.dumps(r, indent=1) + "\n" == (read.r.HERE / "deadline.json").read_text()


def test_named_pairs():
    r = pair.report()
    assert json.dumps(r, indent=1) + "\n" == (read.r.HERE / "pair.json").read_text()
    expected = np.zeros((3, 4), dtype=int)
    for _, (m, g, axis, _, _), a in read.packets():
        end = a["word"][4, :, 2] // 3 % 3
        left = np.flatnonzero(end[list(read.FIRST)] == 0)
        right = np.flatnonzero(end[list(read.EXTERIOR)] == 2)

        def bit(i):
            return ((i & 1), (i >> 1), ((i & 1) ^ (i >> 1)))[axis]

        lbit = bit(int(left.item()))
        rbit = (
            bit(int(right.item())) if right.size else int(a["lo"][1, 0] > a["hi"][1, 0])
        )
        expected[m, 2 * lbit + (g ^ rbit)] += 1
    assert [v["ordered"] for v in r] == expected.tolist()
    assert all(abs(2 * v["coefficient"] - log(4) / (64 * np.pi)) < 1e-15 for v in r)
