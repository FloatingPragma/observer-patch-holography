"""Check the inference against direct complex amplitudes and a second reader."""

import numpy as np
import pytest

from .. import charged_flight, clock, split_clock
from . import certificate, measure, records


@pytest.fixture(scope="module")
def observed():
    info, tape, signs = charged_flight.delivery("L2-6093")
    data = records.route(info, tape, signs)
    return (info, tape, signs), data, records.spectrum(data[0], *data[3:])


def test_delivered(observed):
    (info, tape, signs), data, terms = observed
    rows, dep, arr, *_ = data
    assert len(rows) == 480
    assert rows["write"].min() == 2
    assert set(dep) == set(arr) == {0, 1, 2}
    for r, a, b in zip(rows, dep, arr, strict=True):
        assert info["partners"][r["origin"]][a] == r["end"]
        assert info["partners"][r["end"]][b] == r["origin"]
    _, delta = records.comparison(data, info, tape, signs)
    assert delta < measure.TOLERANCE / 32
    # Full path including previous reads, computed without selecting a journey.
    all_rows = clock.design(info, tape["lo"][:52] - tape["hi"][:52], signs[:52])
    lookup = {(r["write"], r["receiver"]): i for i, r in enumerate(all_rows)}
    keep = [lookup[w, j] for w, j in zip(rows["write"], rows["end"], strict=True)]
    assert len(set(keep)) == len(keep)
    for law in records.LAWS:
        theta = certificate.angles(4, law)
        actual = terms @ certificate.Spectrum(4).vector(theta)
        expected = clock.amplitude(all_rows[keep], theta[0], theta[-1])
        np.testing.assert_allclose(actual, expected, atol=1.0e-8, rtol=0)


def test_noncommuting_placement(observed):
    _, (rows, _, _, send, link, tail), terms = observed
    # Insert four explicit turns. Independent high angle, applied at the end.
    theta = np.array([-0.31, 0.7, 1.22, -0.56, 0.3])
    word = np.tile(clock.reader.RESET, (len(rows), 1))
    for angle, op in zip(theta[:4], (send, link, tail, None), strict=True):
        turn = clock.AXIS + np.exp(-1j * angle) * (np.eye(3) - clock.AXIS)
        word[:, :3] = word[:, :3] @ turn.T
        if op is not None:
            word = (op @ word[:, :, None])[:, :, 0]
    direct = (
        word[:, 0]
        + np.exp(-1j * theta[-1]) * word[:, 3] * np.where(rows["end"] % 2, -1j, 1)
    ) / np.sqrt(2)
    np.testing.assert_allclose(
        terms @ certificate.Spectrum(4).vector(theta), direct, atol=1e-13
    )
    # Replacing the order by its sum is observably different.
    theta[1:3] = [theta[1:3].sum(), 0.0]
    assert (
        np.max(
            abs(
                abs(direct) ** 2
                - abs(terms @ certificate.Spectrum(4).vector(theta)) ** 2
            )
        )
        > 0.05
    )


@pytest.mark.parametrize("stages", [3, 4])
def test_certificate_for_mixtures(observed, stages):
    _, _, terms = observed
    if stages == 3:
        terms = records.reduce_terms(terms)
    spec = certificate.Spectrum(stages)
    rng = np.random.default_rng(7451)
    theta = certificate.angles(stages, "spindle")
    design = certificate.Design(spec, terms, theta, measure.ALPHA)
    assert design.x.shape[1] == {3: 42, 4: 112}[stages]
    settings = np.vstack([theta, rng.normal(size=(21, len(theta))) * 20])
    z = np.array([spec.vector(t) for t in settings])
    p = abs(terms @ z.T) ** 2
    phi = settings @ spec.freq.T
    vec = np.c_[np.cos(phi), np.sin(phi)]
    np.testing.assert_allclose(
        p, np.sum(abs(terms) ** 2, axis=1)[:, None] + design.x @ vec.T, atol=1e-13
    )
    a = rng.normal(size=(len(spec.ix), 2)) + 1j * rng.normal(size=(len(spec.ix), 2))
    square = a @ a.conj().T
    v = rng.normal(size=design.x.shape[1])
    np.testing.assert_allclose(
        spec.harmonics(square) @ v, np.vdot(square, spec.adjoint(v)).real, atol=1e-12
    )
    queries = list(spec.targets())
    assert len(queries) == 9
    for label, field, offset, g in queries:
        x = dict(
            opening=settings[:, 0],
            link=settings[:, 1:-2].sum(axis=1),
            closing=settings[:, -2],
        )[label]
        direct = dict(sine=np.sin(x), negative_sine=-np.sin(x), deficit=1 - np.cos(x))[
            field
        ]
        np.testing.assert_allclose(offset + vec @ g, direct, atol=1e-13)
        witness = design.prepare(offset, g, measure.TOLERANCE)
        assert witness.residual < 1e-6
        # The linear certificate must dominate even before sampling.
        worst = (
            witness.allowance
            + witness.weight @ (p - witness.nominal[:, None])
            - measure.TOLERANCE * abs(witness.weight).sum()
        )
        assert np.min(worst - direct) > -1.0e-10
        # Independent binary trials from a known mix. Bound the exact mean
        # product of the two outcomes' betting factors, without Monte Carlo.
        mix = rng.dirichlet(np.ones(len(z)))
        b = witness.weight * witness.scale
        yes, no = 1 - b * (1 - witness.nominal), 1 + b * witness.nominal
        assert np.all(yes > 0) and np.all(no > 0)
        prob = p @ mix
        log_mean = np.log(yes * prob + no * (1 - prob)).sum()
        assert log_mean <= witness.scale * (witness.allowance - direct @ mix) + 1.0e-10
        y = rng.random(len(p)) < prob
        value = (
            witness.allowance
            + (witness.budget - np.log(np.where(y, yes, no)).sum()) / witness.scale
        )
        assert witness.bound(y) == pytest.approx(value)
        with pytest.raises(ValueError):
            witness.bound(y[1:])
