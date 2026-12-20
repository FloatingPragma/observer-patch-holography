"""Check the first-read probabilities without accessing detector uniforms."""

import base64
from hashlib import sha256
import json
import zlib

import numpy as np
import pytest

from ....chime import ports
from ....unison_loom import reader
from ..refinement import read
from ..windows import held
from . import fresh, native


def independent(run, periods):
    """Late service layers, separate turns and links, and two Born marginals."""
    info, t, _ = run
    m = reader.layout(info)
    lo, hi = t["lo"][0], t["hi"][0]
    x, z = (lo + hi) / 2, (lo - hi) / 2
    codes = read.words(info)[0]
    words = codes[m.pair[:, 0], m.slot[:, 0]]
    gain = words // 3 % 3 - words // 27
    factor = 1 / (x * x + z * z)
    links = reader.pulses(ports.H[m.port], z * np.sqrt((1 + factor) / 3))
    turns = reader.pulses(
        ports.H[m.port], z * np.sqrt((1 + (1 - gain**2) * factor) / 3)
    )
    # Direct spectral construction of the free operator from the ports.
    generator = ports.H[1] + ports.H[ports.OPPOSITE[1]]
    generator[3:, 3:] += (1 + (3 + np.sqrt(5)) / 2) * np.eye(2)
    eig, basis = np.linalg.eigh(generator)
    tick = (basis * np.exp(-1j * periods * np.pi * eig / 6)) @ basis.conj().T
    frame = np.tile(tick[:, [0, 3]], (m.n, 1, 1))
    origins = np.arange(m.n)
    pairs = []
    for edges in m.visits:
        for e in edges:
            a, b = m.pair[e]
            if words[e] in (22, 58):
                pairs.append((origins[a], origins[b]))
            u, v = turns[e] @ frame[a], turns[e].conj().T @ frame[b]
            if gain[e]:
                frame[a], frame[b] = links[e].conj().T @ v, links[e] @ u
                origins[a], origins[b] = origins[b], origins[a]
            else:
                frame[a], frame[b] = u, v
    dest = np.argsort(origins)
    expectation = {}
    for x, y in pairs:
        a, b = sorted((dest[x], dest[y]))
        u = native.analyser(a).conj() @ frame[a]
        v = native.analyser(b).conj() @ frame[b]
        p, q = np.vdot(u, u).real / 2, np.vdot(v, v).real / 2
        both = abs(u[0] * sum(v) + u[1] * (v[0] - v[1])) ** 2 / 4
        expectation[a, b] = [both, p - both, q - both, 1 - p - q + both]
    paired = {a for group in expectation for a in group}
    asking = (codes[:, -1] // 3 % 3 == 1) & (codes // 3 % 3 != codes // 27).any(axis=1)
    for a in set(np.flatnonzero(asking)) - paired:
        p = abs(np.vdot(native.analyser(a), frame[a].sum(axis=1))) ** 2 / 2
        expectation[a,] = [p, 1 - p]
    return expectation


def test_every_distribution_and_joint_score():
    data = native.report()
    saved = json.loads(native.OUT.read_bytes())
    assert data["receipts"] == saved["receipts"]
    for label, reader_module in (("earlier", held), ("fresh", fresh)):
        trials = list(reader_module.load())
        assert len(trials) == 6
        for (key, run), row, other in zip(
            trials, data[label]["rows"], saved[label]["rows"], strict=True
        ):
            assert key[0] == row["seed"] == other["seed"]
            for clock, periods in native.TIMES.items():
                predicted = independent(run, periods)
                assert len(predicted) == len(row["groups"])
                joint = 1.0
                for g, ref in zip(row["groups"], other["groups"], strict=True):
                    sites = tuple(g["sites"])
                    probs = g["probabilities"][clock]
                    assert ref["sites"] == g["sites"] and ref["signs"] == g["signs"]
                    np.testing.assert_allclose(
                        probs, predicted.pop(sites), atol=1e-12, rtol=0
                    )
                    np.testing.assert_allclose(
                        probs, ref["probabilities"][clock], atol=1e-12, rtol=0
                    )
                    observed = tuple(int(run[2][0, a] < 0) for a in sites)
                    joint *= np.asarray(probs).reshape((2,) * len(sites))[observed]
                assert np.log(joint) == pytest.approx(
                    row["log_score"][clock], abs=1e-10, rel=0
                )


def test_only_first_contacts_with_reversed_signs():
    for module in (held, fresh):
        for _, (info, t, h) in module.load():
            if not len(h):
                continue
            words = read.words(info)[0].astype("u1").tobytes()
            prefix = {k: info[k] for k in ("faces", "partners", "level")}
            prefix.update(
                passes=1,
                records=base64.b64encode(zlib.compress(words)).decode(),
                records_sha256=sha256(words).hexdigest(),
            )
            tape = {k: t[k][:1] for k in ("lo", "hi", "lab", "view")}
            actual = native.opening(info, t, h)
            blind = native.opening(prefix, tape, -h[:1])
            for a, b in zip(actual, blind, strict=True):
                assert (
                    a["sites"] == b["sites"]
                    and a["probabilities"] == b["probabilities"]
                )
                np.testing.assert_array_equal(a["signs"], -np.array(b["signs"]))


def test_six_earlier_and_six_reserved_openings():
    data = native.report()
    for label, first, count, pairs, zero, fifth in (
        ("earlier", 202612919, 154, 24, 8.419571684, 4.615282698),
        ("fresh", 202612925, 157, 18, 15.160324228, 11.603358606),
    ):
        total = data[label]["total"]
        assert [r["seed"] for r in data[label]["rows"]] == list(range(first, first + 6))
        assert total["signs"] == count and total["pairs"] == pairs
        assert total["gain"] == pytest.approx(
            {"zero": zero, "fifth": fifth}, abs=1e-8, rel=0
        )
        assert total["singles"] + 2 * pairs == count
    assert max(data["earlier"]["rows"][-1]["gain"].values()) < 0
    assert all(min(r["gain"].values()) > 0 for r in data["fresh"]["rows"])
