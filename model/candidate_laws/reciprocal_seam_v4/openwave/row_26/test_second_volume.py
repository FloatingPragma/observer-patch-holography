"""Independent path sums on two six-home paths and a fork, including intact stocks."""

from collections import defaultdict
from cmath import exp
import json
from math import cos, hypot, log, pi, sin

import numpy as np
import pytest

from . import second_volume as q

# Explicit canonical words, neutral positions, visits and oriented initial
# fluxes from the catalogue. Fields are listed in the order of these visits.
TRIALS = {
    4077605815: (
        "DADDAA",
        (0, 2, 3),
        ((2, 45), (1, 24, 35)),
        lambda f: (f, f, -f, -f, -f),
    ),
    4078072624: (
        "CBACDB",
        (1, 4, 5),
        ((1, 35), (2, 45), (24,)),
        lambda f: (-f - 3, -f - 3, f, f, f),
    ),
    4082808785: (
        "ADCBCB",
        (1, 3, 5),
        ((23,), (24,), (45,), (14,), (1,)),
        lambda f: (-f - 3, f, -f - 3, -f, f),
    ),
}


@pytest.fixture(scope="module")
def inputs():
    # Use only the three catalogue records. Never call the batch summary.
    groups, slots, keys = q.o.unpack()
    return {i: keys[slots[np.flatnonzero(groups["id"] == i).item()]] for i in TRIALS}


def paths(group, f, vacancy):
    """Sum amplitudes by final word AND electric reports after each native layer."""
    letters, neutral, visits, flux = TRIALS[group]
    word = tuple(
        "V" if j == vacancy else "U" if j in neutral else "L" for j in range(6)
    )
    assert all((w == "L") == (a in "AC") for w, a in zip(word, letters, strict=True))
    edges = [divmod(n, 10) for layer in visits for n in layer]
    state = {(word, flux(f)): 1 + 0j}
    g = pi / 4
    for layer in visits * 2:
        for k, (a, b) in enumerate(edges):
            out = defaultdict(complex)
            for (w, field), amplitude in state.items():
                e = field[k]
                if 10 * a + b not in layer or w[a] == w[b]:
                    out[w, field] += amplitude * exp(-1j * e**2 / 108)
                    continue
                moved = e + 3 * ((w[a] == "L") - (w[b] == "L"))
                d = (moved**2 - e**2) / 216
                h = hypot(g, d)
                common = amplitude * exp(-1j * (g + (e**2 + moved**2) / 216))
                out[w, field] += common * (cos(h) + 1j * d * sin(h) / h)
                v = list(w)
                v[a], v[b] = v[b], v[a]
                link = field[:k] + (moved,) + field[k + 1 :]
                out[tuple(v), link] += common * 1j * g * sin(h) / h
            state = out
        raw = defaultdict(float)
        for (w, _), z in state.items():
            raw[tuple(int(letter == "L") for letter in w)] += abs(z) ** 2
        assert abs(sum(raw.values()) - 1) < 1e-13
        yield raw


def readings(raw, strict):
    joint = np.zeros((3, 3, 3))
    gram = np.zeros((3, 3))
    for w, p in raw.items():
        joint[tuple(w[a] + w[b] for a, b in strict)] += p
        signed = [w[a] - w[b] for a, b in strict]
        gram += p * np.outer(signed, signed)
    freq = np.array([joint.sum(axis=axes) for axes in [(1, 2), (0, 2), (0, 1)]])
    entropy = np.array([-sum(x * log(x) for x in row if x > 0) for row in freq])
    volume = np.prod(np.linalg.svd(gram, compute_uv=False)) ** 0.5
    return joint, dict(gram=gram, freq=freq, entropy=entropy, volume=volume)


@pytest.mark.parametrize("group", TRIALS)
@pytest.mark.parametrize("f", [0, -1])
def test_direct_sweeps(inputs, group, f):
    key = inputs[group]
    letters, neutral, visits, _ = TRIALS[group]
    assert key[1] == letters
    assert [10 * key[0][k][0] + key[0][k][1] for k in key[2]] == [
        x for layer in visits for x in layer
    ]
    strict = (
        [[0, 1], [2, 3], [4, 5]] if group == 4082808785 else [[0, 1], [2, 4], [3, 5]]
    )
    assert key[0][:3] == strict
    first, second = q.steps(key, f)
    records = []
    for j, h in enumerate((None, *neutral)):
        r = list(paths(group, f, h))
        for t, stop in ((len(visits) - 1, first), (-1, second)):
            _, ref = readings(r[t], strict)
            for name, value in ref.items():
                np.testing.assert_allclose(value, stop[name][j], atol=2e-12, rtol=0)
            # The quoted upper volume uses the root on [0,2/3] of
            # H(1-x,x/2,x/2) = mean member entropy in nats.
            bound = stop["limit"][j]
            x = 1 - bound ** (2 / 3)
            assert -1e-12 <= x <= 2 / 3 + 1e-12 and bound >= ref["volume"] - 1e-12
            envelope = -sum(u * log(u) for u in (1 - x, x / 2, x / 2) if u > 0)
            assert abs(envelope - ref["entropy"].mean()) < 2e-12
        records.append(r)
    means, volumes = q.reads(key, f)
    np.testing.assert_allclose(means, second["entropy"].mean(1), atol=1e-12, rtol=0)
    np.testing.assert_allclose(volumes, second["volume"], atol=1e-12, rtol=0)
    if group == 4082808785:
        item = json.loads(q.OUT.read_bytes())["fields"][str(f)]["examples"]["both_up"]
        assert item["group"] == group
        j = item["member"] + 1
        for name, values in (("mean_entropy", means), ("volume", volumes)):
            np.testing.assert_allclose(values[[0, j]], item[name], rtol=0, atol=6e-10)
    if group == 4077605815:
        # Visit 3 leaves sites 1 and 3 alone. They fix the prior 0 and 5
        # through one lower per pair. Edge totals on 02,45 then fix 2,4.
        # The final strict visit preserves these *joint* pair counts while
        # allowing interference in the two positions within a pair.
        base = records[0][2]
        expected = readings(base, strict)[0]
        for j, r in enumerate(records):
            assert r[2] == pytest.approx(base, abs=1e-13, rel=0)
            np.testing.assert_allclose(
                readings(r[3], strict)[0], expected, atol=1e-13, rtol=0
            )
            if j:
                drift = second["gram"][j] - second["gram"][0]
                assert np.max(abs(drift.diagonal())) < 1e-13
                assert np.max(abs(drift)) > 0.05 and volumes[j] - volumes[0] > 0.014
