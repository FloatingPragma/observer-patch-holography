"""Independent pulse propagation and a positive-radius product control."""

import json
from fractions import Fraction as Q

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_28.central_ball import read

DATA = json.loads(read.PATH.read_bytes())


def test_receipt():
    read.spectrum.check(DATA, read.measure())


def test_forward_release():
    for p in DATA["panels"]:
        level = int(p["name"][5])
        kind = "full" if p["name"].endswith("full") else "registered"
        c, _, s, _ = read.spectrum.source.sphere(level, kind)
        for test in p["tests"]:
            for i, returns in zip(test["ids"], test["returns"], strict=True):
                for sign in [0, 1, -1]:
                    e = [Q(0)] * len(c.seams)
                    for link, v in c.curl[i].items():
                        e[link] = Q(sign * v)
                    b = [Q(0)] * len(c.areas)
                    for t, y in enumerate(returns):
                        assert e[s.seam] == Q(y) * sign
                        if t == 2:
                            break
                        for j, col in enumerate(c.curl):
                            b[j] -= sum(e[lane] * v for lane, v in col.items()) / (
                                3 * c.areas[j]
                            )
                        for w, col in zip(b, c.curl, strict=True):
                            if w:
                                for lane, v in col.items():
                                    e[lane] += w * v / 3


def test_product_and_centre_controls():
    # A noncentral receiver sees a latitude at common first contact.
    directions = (
        np.array([[3, 0, 4], [0, 3, 4], [-3, 0, 4], [0, -3, 4], [0, 0, -5]]) / 5
    )
    assert len(read.quartet(directions, range(4))) == 3
    # At a regular centre all points on an emitting orbit can arrive together.
    assert read.quartet(directions, range(5)) == [0, 1, 2, 4]
    for p in DATA["panels"]:
        assert (
            p["still_quiet"] + sum(t["active"] for t in p["tests"])
            == p["initially_quiet"]
        )
        for t in p["tests"]:
            g = np.array(t["gram"])
            centre = np.eye(4) - np.ones((4, 4)) / 4
            value = np.linalg.eigvalsh(centre @ g @ centre)[1]
            assert abs(value - 4 * t["min_rms_cosine"] ** 2) < 2e-10
