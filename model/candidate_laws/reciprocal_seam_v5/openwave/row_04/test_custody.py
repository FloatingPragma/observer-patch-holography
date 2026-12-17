"""Independent counts, coherence and indistinguishable replacement controls."""

import json
from fractions import Fraction as Q
from hashlib import sha256
from math import sqrt

import numpy as np

from ... import candidate
from ... import dynamics as d
from . import custody as c
from .panel import ROOT, A, C, F, H, T, X, read_panel

P = Q(219, 8192)
FALSE = Q(21, 16384)


def test_primary_and_fresh_release():
    stored = json.loads(c.OUT.read_text())
    result = c.report()
    a, b = result.pop("release"), stored.pop("release")
    np.testing.assert_allclose(a, b, atol=3e-12, rtol=0)
    assert result == stored
    assert (result["homes"], result["contacts"]) == (22, 23)
    assert result["shot_zero"] == {
        "currents": [[H, T, 1], [H, F, -4]],
        "guard_C_A_F_H": [6, 2, 1, 6],
        "early": 1,
        "appointment_F_A": [9, 4],
    }

    # Independent compact publication of contacts in the central rings.
    run = json.loads((ROOT / "manifest.json").read_text())
    raw = (ROOT / "catalogue/central.json").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == run["files"][run["run"] + "/catalogue/central.json"]["sha256"]
    )
    central = {tuple(x["owners"]): x for x in json.loads(raw)}
    homes, edges, first = read_panel()
    for pair in ((H, T), (C, A), (F, A), (H, F)):
        i, j = pair
        assert pair in edges
        assert homes[i]["order"][j] == central[pair]["depth"]
        assert homes[i]["e"][homes[i]["neighbors"].index(j)] == central[pair]["flux"]
    assert first[C][0] == first[A][2] == 0
    assert (first[F][0], first[F][2]) == (2, 1)
    assert [b for a, b in edges if a == H] == [T, X, F]


def test_replacement_count_by_disjoint_arms():
    # Propagate sharp probabilities on the two branches entering 1161.
    single_1161 = 1 - Q(1, 2) * (1 - Q(1, 8))
    # At 1163 the distribution in label order 0,3,4,5,6 is (1,3,1,2,1)/8.
    single_x = single_1161 * Q(7, 8) + (1 - single_1161) * Q(1, 2)
    three_x = (1 - single_1161) * Q(3, 8) / 2
    assert (single_x, three_x) == (Q(91, 128), Q(21, 256))
    assert P == Q(1, 16) * (1 + single_x) / 4
    assert FALSE == Q(1, 16) * three_x / 4
    assert FALSE / (P + FALSE) == Q(7, 153)
    homes, edges, _ = read_panel()
    for colour in (1, 3):
        assert c.fresh(homes, edges, colour) == {
            (1, colour, 2): P,
            (0, 3, 2): FALSE,
        }


def test_arbitrary_age_and_replacement():
    # Unknown superposition in the two colours orthogonal to the partner.
    state = {}
    for colour, phase in ((1, 1), (3, 1j)):
        state[(colour, 2), (0,), ()] = phase / sqrt(2)
    for n in (0, 1, 2, 3, 4, 37, 1024, 1025, 1026):
        out = candidate.release(state, [(F, A)], n)
        z = (1j, -1, -1j, 1)[(n - 1) % 4]
        for (pair, e, tape), value in state.items():
            assert abs(out[pair, e, tape] - value * (1 + z.conjugate()) / 2) < 3e-12
            assert (
                abs(out[pair[::-1], e, tape] - value * (1 - z.conjugate()) / 2) < 3e-12
            )
        for tag in (1, 3):
            assert abs(c.reading(n, tag) - (0, 0.5, 1, 0.5)[n % 4]) < 3e-12
    # A second copy of the partner has identical electric and load answers.
    twin = d.launch((2, 2), (0,))
    assert d.distribution(candidate.release(twin, [(F, A)], 2)) == {((2, 2), (0,)): 1.0}


def test_odd_stop_coherence_with_the_last_free_visit():
    # A preceding order record is attached to each word and then ignored.
    initial = d.launch((1, 2), (0,))
    for n in (1, 3, 37):
        prior = candidate.release(initial, [(F, A)], n)
        copied = {(word, e, (word,)): v for (word, e, _), v in prior.items()}
        assert d.distribution(copied) == d.distribution(prior)
        for state, expected in ((prior, 1), (copied, 0)):
            law = d.distribution(candidate.release(state, [(F, A)], 1))
            contrast = law[((2, 1), (0,))] - law[((1, 2), (0,))]
            assert abs(abs(contrast) - expected) < 1e-12
            assert abs(float(P) * abs(contrast) - float(P * expected)) < 1e-12

    # Changed release law, fair whole exchange or hold on each visit.
    mix = np.full((2, 2), 0.5)
    for n in (1, 2, 3, 4):
        assert np.linalg.matrix_power(mix, n)[1, 0] == 0.5
