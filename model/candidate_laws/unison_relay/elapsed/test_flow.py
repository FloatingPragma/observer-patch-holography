"""Independent slot walk, angle certificate and timing controls."""

from itertools import product
from math import asin, ceil, degrees
from pathlib import Path
import json

import numpy as np
import pytest
from flint import ctx

from ...unison_reply import packet, front
from . import flow


@pytest.fixture(scope="module")
def report():
    result = flow.report()
    assert json.loads(json.dumps(result)) == json.loads(
        Path(__file__).with_name("flow.json").read_bytes()
    )
    return result


def test_closing_words(report):
    assert tuple(report["opposite_moves"]) == flow.OPPOSITE
    assert [r["moves"] for r in report["panels"].values()] == [122, 107, 744, 502]
    for leg in report["legs"]:
        assert all(w // 3 % 3 == leg["load"] for w in leg["deadline_codes"])
        assert leg["close"] + 1 < leg["first_read"]["write"] <= leg["settled"]
    assert report["legs"][0]["route"] == [4, 3, 8, 18, 13, 14]
    assert report["legs"][1]["route"] == [14, 19, 5, 15, 6, 16, 7, 4]
    bound = report["bounds"]["opposite"]
    assert 116.565 < bound["angle_lower"] < 116.566
    assert bound["triangle_margin_degrees"] > 32
    assert bound["common_lower"] > 2.7753
    assert 0.2793 < bound["differential_latency_lower"] < 0.2794


def test_local_walk(report):
    for observed in report["legs"]:
        key = observed["key"]
        if key > 1000:
            module = (
                flow.random_runs
                if key in flow.random_runs.SEEDS
                else flow.validation_runs
            )
        else:
            module = flow.interval_runs if key >= 115 else flow.mail_runs
        with np.load(module.DATA, allow_pickle=False) as data:
            info, t, h = packet.unpack(data, str(key))
        words = front._words(info)
        current = observed["origin"]
        for n, lab in enumerate(t["lab"], 1):
            route = [current]
            slot = 0
            while slot < 3:
                w = words[n - 1, current, slot]
                if w // 27 != w // 3 % 3:
                    other = int(lab[current, slot])
                    slot = lab[other].tolist().index(current)
                    current = other
                    route.append(current)
                slot += 1
            if n == observed["close"] + 1:
                assert route == observed["route"]
            if h[n - 1, current]:
                assert observed["first_read"] == dict(
                    write=n, home=current, sign=h[n - 1, current]
                )
                break
        else:
            pytest.fail("missing read")


def test_weighted_chords(report):
    source = report["bounds"]["release"]
    gram = np.array(json.loads(flow.patch.CHART.read_bytes())["gram"])
    with np.load(flow.patch.DATA, allow_pickle=False) as data:
        faces = packet.unpack(data, "sweep-0")[0]["faces"]
    seams = {0: [0, 1], 10: [2, 4], 7: [1, 8]}
    # Check every discrete corner placement in an independent coordinate frame.
    eig, basis = np.linalg.eigh(gram)
    vertices = basis[:, -3:] * np.sqrt(eig[-3:])
    nodes = sorted(int(a) for a in source["home_minima"])
    choices = np.array(list(product(*[faces[a] for a in nodes])))
    chords = np.zeros(len(choices))
    for a, b, _, _, _, w, _ in flow.RELEASE:
        x, y = (
            vertices[choices[:, nodes.index(a)]],
            vertices[choices[:, nodes.index(b)]],
        )
        chords += w * np.linalg.norm(x - y, axis=1)
    assert min(chords) / 9 >= source["chord_lower"] > 1.35
    assert source["tangent_max"] < 144
    assert (
        84.9089
        < source["mean_capped_angle_lower"]
        < degrees(2 * asin(source["chord_lower"] / 2)) + 1e-8
    )
    assert source["mean_periods_lower"] > 1.01
    with ctx.workprec(128):
        with pytest.raises(ValueError, match="unbalanced"):
            flow.geometry(faces, gram, seams, cycle=flow.RELEASE[:-1])
        changed = gram.copy()
        changed[0, 3] = changed[3, 0] = 0.5
        with pytest.raises(ValueError, match="opposite placement"):
            flow.geometry(faces, changed, seams)


def test_distinguishing_controls(report):
    # A new endpoint at each closing move evades the seven-leg comparison.
    assert report["bounds"]["release"]["independent_corner_upper"] < 71
    assert [ceil(a / 71) for a in (60, 144)] == [1, 3]
    # Angle-dependent radar latency can allow both opposite legs in one period.
    assert [ceil(a / 200 + delay) for a, delay in ((60, 0.3), (144, 1.4))] == [1, 3]
    assert 180 / 200 < 1
    # Even the 71-degree law fits the two opposite jumps separately if
    # the offset can differ between runs.
    assert 116.566 / 71 < 1 + 0.65 < 2
