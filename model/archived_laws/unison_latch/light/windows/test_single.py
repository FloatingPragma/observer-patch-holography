"""Ordinary L1 controls, strictly earlier records and rival placements."""

import base64
import gzip
from hashlib import sha256
import json
import zlib

import numpy as np
import pytest

from ....chime import sphere
from ....unison_reply import packet
from ... import law
from ..refinement import chart
from . import held, response, schedule, single


@pytest.fixture(scope="module")
def records():
    return list(held.load())


@pytest.fixture(scope="module")
def scores():
    return single.report()


def test_all_six_are_unmodified_latch_runs(records, latch_archive_replay):
    header = json.loads(gzip.decompress(held.paths("held")[0].read_bytes()))
    assert [key for key, _ in records] == [
        (s, 0, -1, 0) for s in range(202612919, 202612925)
    ]
    for key, (_, tape, hand) in records:
        # No swap controller, custom hand stream, instrument or alternate law.
        replay = law.simulate(1, key[0], late=True)
        assert packet.full_digest(replay) == header["cases"][held.name(key)]["full"]
        for channel, array in tape.items():
            np.testing.assert_array_equal(replay[1][channel], array, strict=True)
        np.testing.assert_array_equal(replay[2]["hand"][: len(hand)], hand, strict=True)


def test_only_earlier_words_and_visits_survive_repacking(records, scores):
    for (key, (info, tape, _)), row in zip(records, scores["rows"], strict=True):
        assert row["seed"] == key[0]
        lag = response.shell(info)[1][:, 12]
        first = np.stack([tape[k][0] for k in ("lo", "hi")])
        words = sphere._codes(info)
        for t in range(row["writes"]):
            # Strip final loads, stop flags, length, every word starting at t,
            # and even the digest of the complete contact history.
            prefix = {k: info[k] for k in ("faces", "level", "partners")}
            raw = words[:, : 3 * t].tobytes()
            prefix["records"] = base64.b64encode(zlib.compress(raw)).decode()
            prefix["records_sha256"] = sha256(raw).hexdigest()
            data = single.prepare(prefix, first, tape["lab"][:t].copy())
            assert len(data.gains) == t
            for label, mask in (("mean", lag), ("delay", lag + (lag > 0))):
                estimate = single.local(data, mask, t)
                np.testing.assert_array_equal(estimate, row["local"][label][t])


def test_held_scores(scores):
    saved = json.loads(single.OUT.read_bytes())
    assert scores["receipt"] == saved["receipt"]
    assert [r["writes"] for r in scores["rows"]] == [37, 10, 8, 5, 4, 11]
    assert scores["fits"] == 75
    assert max(r["mask_error"] for r in scores["rows"]) < 1e-10
    for key, values, inside in (("active", 300, 289), ("survey", 12600, 11980)):
        actual, reference = scores[key], saved[key]
        assert actual["values"] == values and actual["inside_95"] == inside
        for name in ("z_mean", "z_rms"):
            assert actual[name] == pytest.approx(reference[name], abs=1e-10, rel=0)
        for label, diff in actual["against"].items():
            assert diff == pytest.approx(reference["against"][label], abs=1e-8, rel=0)
            # Independently sum the Gaussian score improvements by opening.
            total = sum(r[key]["against"][label]["nats"] for r in scores["rows"])
            assert total == pytest.approx(diff["nats"], abs=1e-9, rel=0)
    for row in scores["rows"]:
        local = {k: np.asarray(v) for k, v in row["local"].items()}
        y = local["samples"]
        local["zero"] = np.zeros_like(y)
        for label, diff in row["active"]["against"].items():
            residual = (y - local[label]) ** 2 - (y - local["mean"]) ** 2
            assert residual.sum() / 6 == pytest.approx(diff["nats"], abs=1e-10, rel=0)
    gains = scores["active"]["against"]
    assert gains["zero"]["nats"] > 93 and gains["no_current"]["nats"] > 21
    assert -0.42 < gains["delay"]["nats"] < -0.40
    assert gains["delay"]["expected_if_mean"] < 0.09


def test_stationary_sphere_with_surface_response(records):
    info = records[0][1][0]
    edges, n = chart.bearings(info)
    _, bins = response.shell(info)
    assert bins.shape == (120, 42)
    np.testing.assert_array_equal(bins, chart.maps(info)["ring"] - 1)

    def chord(points):
        return np.linalg.norm(points[:, None] - points[None, :], axis=2)

    def arc(points):
        return 2 * np.arcsin(np.clip(chord(points) / 2, 0, 1))

    # On the stationary round surface the slower response follows arcs.
    # Every one of the 5,040 opening and gain masks remains identical.
    nearest = arc(n)[edges].min(axis=1)
    for scale in (1 - response.EPS, 1.0, 1 + response.EPS):
        surface = np.ceil(scale * response.RHO * nearest / response.STEP)
        np.testing.assert_array_equal(surface, bins)

    # Independently price the fast appointments in Euclidean three-space.
    # At radius .995 the worst requirements over 75 writes are 4.32403026
    # by transparent chord and 4.34025969 by surface arc. The supplied
    # three-sphere gives 4.34009608. All three fit the same budget of 6.
    points = chart.unit(np.vstack([n[edges].sum(axis=1), n[info["faces"]].sum(axis=1)]))
    curved, slots = schedule.sites(info)
    for lengths, expected in (
        (response.RHO * chord(points), 4.32403025882),
        (response.RHO * arc(points), 4.34025968793),
        (curved, 4.34009608344),
    ):
        worst = max(
            schedule.solve(lengths, slots, q)["budget"]
            for _, (_, tape, _) in records
            for q in tape["lab"]
        )
        assert worst == pytest.approx(expected, abs=1e-10, rel=0)
        assert worst * (1 + response.EPS) <= response.LIGHT
