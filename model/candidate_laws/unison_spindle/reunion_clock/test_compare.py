"""Check the phase formula on complete public signs independently of the polynomial."""

import json

import numpy as np

from ...chime import ports, sphere
from ...unison import candidate
from ...unison_loom.connection import Mesh, adj
from ...unison_weave.law import PLUS, TEST, setup
from .. import law
from ..reunion_stock import read
from . import compare


def included(key):
    folder = read.records.generate.HERE
    entries = json.loads((folder / "spindle.json").read_bytes())
    return "sample", key, folder / "sample" / "spindle", entries[key]


def direct(info, tape, data):
    """Use earliest service, native block exponential and unmodified reset hand."""
    mesh = Mesh(info)
    visits, order, indices, _, _ = candidate.appointments(info)
    steps = sphere._layers(order, visits)
    code = sphere._codes(info).reshape(len(visits), -1, 3).astype(int)
    _, _, _, port = setup(info)
    diff = (tape["lo"] - tape["hi"]) / np.sqrt(12)
    field = np.zeros((len(port), 5, 5), complex)
    previous_gain = previous_links = previous_field = None
    stop = int(data["t"].max() + 2)
    reference, alternatives = compare.forecasts(data)
    checks = [("true", 1, 1), ("omit", 0, 1), ("reverse", -1, 1), ("stopped", 1, 0)]
    checks.extend((f"{d:+}", 1, None) for d in compare.DELAYS)
    for t in range(stop):
        z = np.expm1(1j * diff[t])[:, None, None]
        pulse = np.eye(5) + z * ports.P[port] + z.conj() * ports.Q[port]
        if t == 0:
            links = pulse
        flux = np.empty(len(port))
        swap = np.zeros(len(port), bool)
        for ix, a, b, k, m in steps:
            word = code[b, t, m]
            flux[indices[ix]] = word // 27 - word // 3 % 3
            swap[indices[ix]] = (abs(word // 27 - word // 9 % 3) == 1) & (
                flux[indices[ix]] != 0
            )
        chosen = data["t"] + 1 == t
        if chosen.any():
            assert previous_gain is not None
            edges = data["edge"][chosen][::2]
            inputs = mesh.ends[edges].ravel()
            out = data["receive"][chosen]
            for name, factor, elapsed in checks:
                gain = previous_gain.copy()
                gain[edges] *= factor
                gate, _ = mesh.step(previous_links, previous_field, gain)
                if elapsed is None:
                    elapsed = 1 + float(name) * data["excess"][chosen]
                phase = (
                    -1j * law.THETA * np.asarray(elapsed)[..., None] * law.FREQUENCIES
                )
                hand = np.zeros((len(visits), 5), complex)
                hand[inputs] = (
                    np.exp(phase) * (law.BASIS.conj().T @ PLUS)
                ) @ law.BASIS.T
                for ix, a, b, _, _ in steps:
                    e = indices[ix]
                    hand[a] = (pulse[e] @ hand[a, :, None])[..., 0]
                    hand[b] = (adj(pulse[e]) @ hand[b, :, None])[..., 0]
                    i, j = mesh.ends[e[swap[e]]].T
                    u = gate[e[swap[e]]]
                    hand[i], hand[j] = (
                        (adj(u) @ hand[j, :, None])[..., 0],
                        (u @ hand[i, :, None])[..., 0],
                    )
                np.testing.assert_allclose(
                    np.linalg.norm(hand[out], axis=1), 1, atol=1e-10
                )
                p = abs(np.sum(TEST[out % 2].conj() * hand[out], axis=1)) ** 2
                target = reference if name == "true" else alternatives[name]
                np.testing.assert_allclose(p, target[chosen], rtol=0, atol=1e-8)
        previous_gain, previous_links, previous_field = flux, links, field
        links, field = mesh.step(links, field, flux)


def test_direct():
    _, info, tape, signs = compare.delivered(included("L2-826093"))
    mesh, gain, _, rows = read.collect(info, tape)
    data = compare.pairs(info, mesh, gain, rows, signs != 0, tape["lo"] - tape["hi"])
    assert np.any(data["excess"] != 0)
    direct(info, tape, data)
    p, rivals = compare.forecasts(data)
    assert np.max(abs(p - rivals["omit"])) > 0.001
    np.testing.assert_array_equal(
        p[data["excess"] == 0], rivals["+0.5"][data["excess"] == 0]
    )
    # A specific two-sign instrument can distinguish the two parameter
    # directions in the probability model. No probabilities are measured here.
    ix = (data["t"] == 19) & (data["edge"] == 140)
    np.testing.assert_array_equal(data["receive"][ix], [270, 258])
    assert data["clean"][ix].all() and (data["excess"][ix] == 1).all()
    h = 1e-5
    df = compare.probabilities(data, gain=1 + h) - compare.probabilities(
        data, gain=1 - h
    )
    du = compare.probabilities(data, elapsed=1 + h) - compare.probabilities(
        data, elapsed=1 - h
    )
    jacobian = np.column_stack((df[ix], du[ix])) / (2 * h)
    assert np.isclose(np.linalg.det(jacobian), 0.0367945381, atol=1e-7)


def test_evidence():
    p, q = np.array([0.2, 0.7]), np.array([0.3, 0.4])
    log, mean, variance = compare.score(p, {"null": q}, np.array([True, False]))[
        "scores"
    ]["null"]
    assert np.isclose(
        log, np.log(0.2 / (0.3 + compare.ERROR) * 0.3 / (0.6 + compare.ERROR))
    )
    assert mean > 0 and variance > 0
    for b in (-1, 1):
        r = q + b * compare.ERROR
        weight = r * p / (q + compare.ERROR) + (1 - r) * (1 - p) / (
            1 - q + compare.ERROR
        )
        assert np.prod(weight) <= 1 + 1e-14


def test_archive():
    out = json.loads((compare.HERE / "results.json").read_bytes())
    key, _, actual = compare.case(included("L2-826093"))
    for panel, row in actual.items():
        expected = out["cases"][key][panel]
        assert (row["signs"], row["plus"]) == (expected["signs"], expected["plus"])
        for name, stats in row["scores"].items():
            np.testing.assert_allclose(stats, expected["scores"][name], atol=1e-6)
    assert set(out["cases"]) == set(
        json.loads((read.HERE / "read.json").read_bytes())["cases"]
    )
    for level, saved in out["levels"].items():
        rows = [case for key, case in out["cases"].items() if key.startswith(level)]
        assert read.total(rows) == saved
        for case in rows:
            assert case["all"]["signs"] % 2 == 0
            assert case["all"]["signs"] >= case["sensitive"]["signs"]
            assert case["all"]["signs"] >= case["clean"]["signs"]
