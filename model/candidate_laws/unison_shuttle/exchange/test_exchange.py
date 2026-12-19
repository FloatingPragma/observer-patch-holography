"""Reconstruct one equal-length pair with derivatives of loop losses."""

import json
import numpy as np

from ...chime import sphere
from ...unison_loom import connection, reader
from .. import records
from . import read

DATA = json.loads((read.HERE / "result.json").read_bytes())
ROOT = read.RELAY / "sample"


def test_all_intervals():
    assert records.booking.digest(ROOT / "manifest.json") == DATA["manifest"]
    assert len(DATA["cases"]) == 8
    for row in DATA["cases"].values():
        release, split = row["release"], row["first_gain"]
        a, b, c = [np.array(row["arms"][k]["series"]) for k in ("a", "b", "sham")]
        np.testing.assert_array_equal(a, c)
        assert row["loop_error"] < 1e-7
        for panel in row["arms"].values():
            assert max(panel["errors"].values()) < 1e-7
            k, v, h, work, r = np.array(panel["series"]).T
            assert len(h) == split + 1
            assert (abs(h - (k + v)) <= (k + v) / np.sqrt(3)).all()
            np.testing.assert_allclose(h - h[0], (work + r).cumsum(), rtol=0, atol=1e-7)
        delta = a - b
        np.testing.assert_array_equal(delta[:release], 0)
        np.testing.assert_array_equal(delta[release], row["release_difference"])
        np.testing.assert_array_equal(delta[split - 1], row["last_equal_difference"])
        np.testing.assert_array_equal(delta[split], row["first_gain_difference"])
        assert np.min(abs(delta[release:split, 2])) > 1e-6
        assert abs(delta[release, :2].sum()) > 1e-6
        assert abs(delta[release, 3]) > 1e-6


def potential(chart, U):
    value = 0.0
    for _, edges, back in chart.rings:
        z = U[edges]
        z[back] = z[back].conj().swapaxes(1, 2)
        loop = np.eye(5)
        for link in z.transpose(1, 0, 2, 3):
            loop = link @ loop
        value += np.linalg.norm(loop - np.eye(5)) ** 2 / 10 * 6 / edges.shape[1]
    return value


def slope(chart, U, E):
    eps = 0.0002

    def p(n):
        return potential(chart, U @ reader.drift(n * eps * E / read.H))

    return (p(-2) - 8 * p(-1) + 8 * p(1) - p(2)) / (12 * eps)


def test_equal_length_from_high_ends():
    name = "L2-117093"
    pins = json.loads((ROOT / "manifest.json").read_bytes())["cases"]
    gains = []
    for arm in ("a", "b"):
        key = f"shuttle/{name}/{arm}"
        info, tape, _, _ = records.receive(ROOT, key, pins[key])
        chart = reader.layout(info)
        mesh = connection.Mesh(info)
        words = sphere._codes(info).reshape(chart.n, -1, 3).astype(int)
        lo, hi = chart.pair.T
        contrast = tape["lo"][0] - tape["hi"][0]
        U = reader.pulses(read.ports.H[chart.port], contrast / (2 * np.sqrt(3)))
        E = np.zeros_like(U)
        for t in (0, 1):
            j = (tape["lab"][t, hi] == lo[:, None]).argmax(1)
            v = words[hi, t, j]
            f = v // 27 - v // 3 % 3
            new, P = mesh.step(U, E, f)
            if t == 0:
                U, E = new, P
        gains.append(f)
        v = potential(chart, new)
        k = np.linalg.norm(P) ** 2 / 10
        last = slope(chart, new, P)
        h = k + v - read.H * last / 2
        remainder = v - potential(chart, U) - read.H * (last + slope(chart, U, P)) / 2
        work = np.vdot(P + E, f[:, None, None] * connection.Y).real / 10
        expected = DATA["cases"][name]["arms"][arm]["series"][2]
        np.testing.assert_allclose(
            [k, v, h, work, remainder], expected, rtol=0, atol=1e-7
        )
    a, b = gains
    assert np.count_nonzero(a != b) == 6
    assert np.count_nonzero(a) == np.count_nonzero(b)
