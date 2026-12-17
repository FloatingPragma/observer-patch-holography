"""Independent registered forward comparison, sign and scale controls."""

import json
from copy import deepcopy
from itertools import pairwise
from math import atanh, hypot, pi, sin, sqrt

import numpy as np
import pytest
from scipy.sparse import lil_matrix

from . import seam_ruler as s
from . import wave_source

RAW = json.loads(s.INPUT.read_bytes())
OUT = json.loads((s.HERE / "seam_ruler.json").read_bytes())
CHART = s.HERE / "outer_chart.json"


def test_replay(capsys):
    s.main()
    assert json.loads(capsys.readouterr().out) == OUT
    assert OUT["count_union_bound"] < 2.1e-11
    assert OUT["reverse"] < 1.4e-6
    assert s.digest(CHART) == OUT["registration_sha256"]
    assert (
        OUT["manifest_sha256"]
        == "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
    )


def test_full_registered_field():
    # Push each of the ten circuits forward on the archived support.
    # The independent check does not infer a regular lattice or use a gain.
    doc = json.loads(CHART.read_bytes())
    edges = doc["support"]["field"]
    areas = np.array(doc["support"]["areas"])
    C = lil_matrix((len(edges), len(areas)))
    lookup = {}
    for i, (a, _, b, _, j, k) in enumerate(edges):
        lookup[a, b] = i, -1
        lookup[b, a] = i, 1
        C[i, j] = 1
        if k >= 0:
            C[i, k] = -1
    C = C.tocsr()
    E = np.zeros((len(edges), 10))
    F = np.zeros((len(areas), 10))
    for k, cycle in enumerate(RAW["tours"]):
        for a, b in pairwise(cycle + cycle[:1]):
            row, sign = lookup[int(a), int(b)]
            E[row, k] += sign
    for j in range(4):
        for i, row in enumerate(OUT["estimates"]):
            edge, sign = lookup[int(row["home"]), int(OUT["estimates"][1 - i]["home"])]
            assert np.max(abs(row["responses"][j] + sign * E[edge])) < s.ERR
        F -= C.T @ E / 3
        E += C @ (F / areas[:, None]) / 3


def test_local_calibrations():
    doc = json.loads(CHART.read_bytes())
    lookup = wave_source.fork.cached(doc["ports"])
    g = pi / 4
    chi = 1 / 108
    omega = hypot(g, chi / 2)
    p = (g * sin(omega) / omega) ** 2
    duration = chi / (2 * atanh(1 - p))
    for raw, r, gain in zip(
        RAW["receivers"], OUT["estimates"], [0.125, 0.109375], strict=True
    ):
        a, b = raw["bridge"]
        (p,) = [k for k, v in lookup(a).items() if v == (b, True)]
        assert (b, wave_source.fork.OTHER[p]) in wave_source.fork.cells(lookup, (a, p))
        assert abs(gain - r["gain"]) < 9e-7
        assert r["passive_duration"][0] < duration < r["passive_duration"][1]
        assert len(r["third_resolved"]) == 5
        assert max(r["one_tap_max_residual"][1:3]) < 7.90e-6
        assert r["regular_residual"][3] > 0.00194
        assert r["stretched_first"] > 0.045
        assert np.max(abs(np.array(r["optical_gram"]) - [[6, 3], [3, 6]])) < 4e-5
        c = sqrt((1 + 1 / sqrt(5)) / 3)
        lo, hi = r["speed_per_mark"]
        assert 0.6933 < lo < c < hi < 0.6958
        assert lo / duration < c / duration < hi / duration
        assert 2 * lo < r["double_length"] < 2 * hi
        B = np.array(r["baselines"])
        assert np.allclose(s.weights(B, 1 / 9), s.weights(4 * B, 1 / 9))


def test_scramble_and_clock_failure():
    r = deepcopy(RAW["receivers"][0])
    reference = s.decode(r)
    r["series"].reverse()
    assert np.array_equal(s.decode(r)[0], reference[0])
    r["series"][0]["clock"] = r["series"][1]["clock"]
    with pytest.raises(ValueError, match="Clock"):
        s.decode(r)


def test_mismatched_flight():
    data = deepcopy(RAW)
    r = data["receivers"][0]
    q = max(
        r["series"],
        key=lambda t: s.ct.centre(
            s.ct.difference(t["clock"], r["calibration"]["passive"][0])
        ),
    )
    q["circuits"][3][0] = q["blank"]
    with pytest.raises(ValueError, match="Reversal"):
        s.decode(r)
    data = deepcopy(RAW)
    data["tours"][1], data["tours"][2] = data["tours"][2], data["tours"][1]
    with pytest.raises(ValueError, match="forecast"):
        s.compare(data, data["receivers"][0])


def test_anisotropic_stencil():
    keys = [tuple(x) for x in OUT["estimates"][0]["launch_sites"]]
    u, v, w = 0.083, 0.13, 0.17
    y = s.predict(keys, [u, v, w])
    m, k = s.inverse(y[1], keys)
    assert np.allclose(m, [[u + w, -w], [-w, v + w]])
    assert np.allclose([k[x] for x in s.D[:3]], [u, v, w])
    assert np.allclose(s.weights(np.linalg.inv(m), u), [u, v, w])
    assert abs(m[0, 0] - m[1, 1]) > 0.04
