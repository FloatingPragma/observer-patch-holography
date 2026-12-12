"""Reconstruct capacity by explicitly mixing translated messages on small alphabets."""

import json
import numpy as np
from scipy.special import entr
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.capacity import (
    channel as c,
)


def test_receipt():
    assert c.run() == json.loads((c.HERE / "readings.json").read_bytes())
    assert c.one.route() == list(c.PAIR)


def test_separated_paths():
    patch, col, grad, j = c.launch()
    n = len(patch["corners"])
    left, right = np.array(patch["left"]), np.array(patch["right"])
    C = np.eye(n)[left] - (right[:, None] >= 0) * np.eye(n)[right]
    K = (6 * C / np.array(patch["corners"])) @ C.T
    src = np.eye(len(C))[6] * 3
    v = np.array(col)
    for h in (1 / 3, 1 / 6):
        transfer = np.eye(len(C)) - h * h * K
        for message in (-4096, -1, 0, 1, 4095):
            for w in (0, 1):
                electric = 57 * message * v + w * src + np.array(grad, float)
                expected = (68 if h == 1 / 3 else 17) * (message - w)
                np.testing.assert_allclose(
                    c.b.UNITS * (transfer @ electric)[[7, j, 11]],
                    expected,
                    rtol=0,
                    atol=1e-8,
                )


def test_capacity():
    # The concentrations and the unequal residue masses make this a
    # discriminating control, unlike a numerically uniform residue law.
    rng = np.random.default_rng(77341)
    n = 64
    p = rng.dirichlet(np.ones(n))
    channel = np.stack([np.roll(p, 68 * i) for i in range(n // 4)])
    optimum = entr(channel.mean(axis=0)).sum() - entr(channel).sum(axis=1).mean()
    target = np.log(n // 4) + entr(p.reshape(-1, 4).sum(axis=0)).sum()
    assert abs(optimum + entr(p).sum() - target) < 1e-13
    q = rng.dirichlet(np.ones(n // 4))
    assert entr(q @ channel).sum() - q @ entr(channel).sum(axis=1) < optimum - 1e-4

    # A changed transfer by just one bin breaks the fixed-residue inference.
    def ceiling(shift):
        noise = 0.8 * p + 0.2 * np.roll(p, shift)
        law = np.stack([np.roll(noise, 68 * i) for i in range(n // 4)])
        return entr(law.mean(axis=0)).sum()

    assert abs(ceiling(68) - target) < 1e-13
    assert abs(ceiling(67) - target) > 1e-5


def test_rate_response():
    for trial in c.run()["rates"].values():
        shifts = list(map(c.F, trial["shifts"]))
        indices, p, d = c.b.reference((-1, 0, 1), shifts)
        law = np.array([np.roll(c.b.folded(8), i) for i in indices])
        eps = float(c.b.r.EPS)

        def capacity(t):
            noise = (p + t * eps * d) @ law
            output = np.zeros_like(noise)
            # Repeated doubling averages over exactly 8192 shifts.
            output[:] = noise
            for k in range(13):
                output = (output + np.roll(output, 68 * 2**k)) / 2
            return entr(output).sum() - entr(noise).sum()

        h = 1 / 32
        slope = (capacity(h) - capacity(-h)) / (2 * h * eps)
        assert abs(slope - trial["cross"][1]["slope"]) < 1e-9
