"""Rebuild both signed probabilities and the coherent charge conversion."""

from fractions import Fraction as Q
import json
from math import atanh, pi, sin, sqrt

import numpy as np

from . import read


def test_receipt_and_first_arrival():
    data = read.record()
    assert data == json.loads((read.HERE / "record.json").read_bytes())
    assert data["catalogue_sha256"] == (
        "1d6acfce6c8737f25bac08ac2dc4f076d37dc976b19a94d7018b66ce733d09c3"
    )
    signals = [list(map(Q, row)) for row in data["pulse_minus_blank"]]
    assert signals == [
        [0, 0, 0],
        [Q(4, 9), -Q(4, 9), 0],
        [Q(26, 27), -Q(406, 405), -Q(16, 405)],
    ]
    assert all(-x - y + z == 0 for x, y, z in signals)
    # Independently count the oriented common faces in the first response.
    _, cols, corners, *_ = read.pilot.geometry()
    for edge, first in zip(data["listeners"], signals[1], strict=True):
        terms = [
            Q(8, 3 * n) * face.get(tuple(data["source"]), 0) * face.get(tuple(edge), 0)
            for face, n in zip(cols, corners, strict=True)
        ]
        assert sum(terms) == first


def test_exact_conversion_on_original_colour_basis():
    # Independent 5 x 5 calculation. On one seam the weak location fixes
    # the final flux, so retaining that location also labels its field.
    phi = (1 + sqrt(5)) / 2
    plus = np.array([-phi, 1, 0, 0, 0]) / sqrt(1 + phi**2)
    minus = np.array([1, phi, 0, 0, 0]) / sqrt(1 + phi**2)
    weak = np.eye(5)[4]
    v = 2 * np.outer(minus, minus) - np.eye(5)
    swap = np.eye(25).reshape(5, 5, 25).transpose(1, 0, 2).reshape(25, 25)
    u = (np.eye(25) + 1j * swap) / sqrt(2)
    for colour, target in (
        (plus, -1j * np.kron(weak, plus)),
        (minus, np.kron(minus, weak)),
    ):
        start = np.kron(colour, weak)
        np.testing.assert_allclose(
            u @ np.kron(v, np.eye(5)) @ u @ start, target, atol=1e-14
        )
        np.testing.assert_allclose(u @ u @ start, 1j * swap @ start, atol=1e-14)


def test_receiver_without_an_announced_sign():
    data = json.loads((read.HERE / "record.json").read_bytes())
    assert len(data["visits"]) == 2
    for d, visit in zip((3, 5), data["visits"], strict=True):
        t = sin(pi / (2 * d))
        assert visit["angle"] == f"pi/{d}"
        for row, sign in zip(visit["trials"], (1, -1), strict=True):
            assert row["axis"] == ("+Z" if sign == 1 else "-Z")
            bias = sign * t
            target = (
                np.array(
                    [
                        [3 * (1 - bias), 1 + bias],
                        [3 * (1 + bias), 1 - bias],
                    ]
                )
                / 8
            )
            p = target[1].sum()
            received = row["pulse"]
            assert abs(received["emitted"] - p) < 1e-10
            assert abs(received["mean_increment"] - 4 * p / 9) < 1e-10
            np.testing.assert_allclose(
                received["received_Z"], target, atol=1e-10, rtol=0
            )
            np.testing.assert_allclose(received["steps"], atanh(t), atol=1e-10, rtol=0)
            assert row["omit_V"]["received_Z"] == [[0, 0], [0.75, 0.25]]
            assert row["omit_V"]["emitted"] == 1
            assert row["stopped"]["received_Z"] == [[0.75, 0.25], [0, 0]]
            assert row["stopped"]["emitted"] == received["emitted"]
            assert row["stopped"]["mean_increment"] == 0
