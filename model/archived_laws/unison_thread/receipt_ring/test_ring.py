"""Compact checks. Rebuilding read.report also checks the raw archives."""

import json
from math import sqrt

import numpy as np

from ...chime import sphere
from . import geometry, read


def panels():
    return json.loads((read.HERE / "receipts.json").read_bytes())["panels"]


def test_measured_arrival_sets_and_private_seals():
    data = panels()
    assert set(data) == {
        f"L{level}-{arm}" for level in (2, 3) for arm in ("pp", "pm", "blank")
    }
    for level, stop, seal in ((2, 72, 96), (3, 70, 118)):
        faces = sphere.sphere(level).tolist()
        neighbors = sphere.adjacency(faces)
        ring = read.ring(faces)
        assert ring == [j * 4**level for j in range(5)]
        for arm in ("pp", "pm", "blank"):
            p = data[f"L{level}-{arm}"]
            assert p["stop"] == stop and p["homes"] == ring
            for i, row in enumerate(p["receipts"]):
                assert row["receiver"] == ring[i]
                assert row["seal"] == seal and row["last"] == seal - 1
                diff = np.array(row["arrivals"]) - stop
                np.testing.assert_array_equal(diff, np.roll([0, 1, 2, 2, 1], i))
                d = read.distances(neighbors, ring[i])
                assert row["arrivals"] == [stop + d[k] for k in ring]

                def seal_hash(times, sign):
                    return read.local_root(
                        row["origin_root"], times, sign, p["active_sha256"]
                    )

                sign = row["private_seal_sign"]
                assert seal_hash(d, sign) == row["local_root"]
                assert seal_hash(d, -sign) != row["local_root"]
                # Swap two origins while preserving every packet count and seal time.
                a, b = ring[(i + 1) % 5], ring[(i + 2) % 5]
                d[a], d[b] = d[b], d[a]
                assert seal_hash(d, sign) != row["local_root"]
            assert len(p["receipts"]) == 5


def test_direct_contact_precedes_full_version():
    data = panels()
    for level in (2, 3):
        trips = data[f"L{level}-pp"]["controlled"]
        assert len(trips) == 8
        for i, row in enumerate(trips):
            d, r, s, u = row["transfers"]
            assert d < r < s < u
            assert row["full_launch_at_2"] == d + 2 == r + int(i < 4)
            assert row["full_reply_at_0"] == s + 2 == u + int(i < 4)
    third = data["L3-pp"]["controlled"][2]
    assert third["transfers"] == [12, 13, 18, 19]
    assert third["intervening_contacts_at_3"] == [0, 0]


def test_bounds_and_indistinguishable_accounts():
    geometry.verify()
    p = panels()["L3-pp"]
    times = np.array([row["arrivals"] for row in p["receipts"]]) - p["stop"]
    # Position differences along a short line with arbitrary processing.
    where = np.arange(5) / 10
    line = np.abs(where[:, None] - where)
    assert (times - line >= 0).all()
    # No processing if these same five receivers exchange along unit arcs.
    hops = np.abs(np.arange(5)[:, None] - np.arange(5))
    np.testing.assert_array_equal(times, np.minimum(hops, 5 - hops))
    # Equal periods and offsets, regular unit pentagon, endpoint envelope.
    z = np.exp(2j * np.pi * np.arange(5) / 5)
    dist = np.abs(z[:, None] - z) / abs(z[1] - z[0])
    slack = 2 - (sqrt(5) + 1) / 2
    np.testing.assert_allclose(times - dist, slack * (times == 2), atol=1e-14)
    # Even one Euclidean axis with zero delays fits receiver 0 alone.
    x = np.array([0, 1, 2, -2, -1])
    np.testing.assert_array_equal(times[0], abs(x))
    assert abs(x[2] - x[3]) > times[2, 3]
