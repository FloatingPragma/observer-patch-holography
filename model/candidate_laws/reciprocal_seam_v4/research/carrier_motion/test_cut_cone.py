"""Blind reconstruction controls and independent area/shape ranks."""

from itertools import combinations
from math import sqrt

import numpy as np

from . import cut_cone as c
from . import flight, meetings, one_colour, sky_pulses
from . import pencil_inverse as p
from .test_motion import same, saved


def test_sampling_and_raw_cones():
    raw = saved("cut_channels")
    archive, registry = meetings.read()
    bins = one_colour.counts(registry["fork"], "terminal")
    prof, _ = sky_pulses.settings(bins)
    rng = np.random.default_rng(raw["sampling_seed"])
    for i, name in enumerate(c.FRAMES):
        d = np.array(raw["passed"][name]) / (raw["trials"] // 2) - 1
        rays = flight.spectrum()[rng.permutation(12)]
        expect = sky_pulses.gains(prof, sky_pulses.steps(archive, i), rays) - 1
        assert abs(expect - d).max() < c.EPS
        rng.binomial(raw["trials"], ((1 + expect) / 2).round(13))
        a = expect[[raw["labels"].index(v) for v in c.FRAMES[name]]].T
        q = c.light_cone(a[c.NINE[name]])
        diag = a @ q[1:, 1:] @ a.T
        assert abs(q[0, 1:]).max() < 1e-11
        assert (
            abs(diag - np.einsum("aij,bji->ab", rays, rays - rays.conj()).real).max()
            < 1e-11
        )
        _, inner = c.read(raw["labels"], name, raw["passed"][name], raw["trials"])
        # Resolution of the identity by the twelve unpermuted rays.
        predicted = 1 - expect @ expect.T / 4
        assert abs(inner - predicted).max() < 5e-7
        measured = d[[raw["labels"].index(v) for v in c.FRAMES[name]]].T
        assert (
            np.linalg.norm(
                np.linalg.inv(q) - np.linalg.inv(c.light_cone(measured[c.NINE[name]])),
                2,
            )
            < 4e-7
        )


def test_fit_and_three_unused_slots():
    report = c.make()
    same(report, saved("cut_cone"))
    assert report["position_gap"] < 1.1e-7
    assert report["velocity_gap_per_write"] < 9e-9
    assert report["inner_gap"] < 5e-7
    assert report["simultaneous_tail"] < 2.1e-12
    for team, row in report["teams"].items():
        assert row["design_lower"] > 0.0199 and row["stable_nines"] == 160
        assert row["metric_error"] < 0.00034 and row["pair_inner_error"] < 0.00137
        assert row["coordinate_error"] < 3.3e-6
        assert row["changed_spare_error"] > 0.1024 and row["spare_null_error"] < 7e-7
        assert row["spare_delay_error"] < 4e-8
        assert row["pulse_errors"]["8192"] < 0.000034 and row["pulse_errors"]["12"] > 11
        assert min(row["response_singular"]) > 0.00099
        # The holdout is effective even if the same gain is applied to
        # every noncentral location on one channel.
        raw = saved("cut_channels")
        f = np.array(raw["passed"][team], dtype=float)
        extra = next(i for i in range(12) if i not in c.NINE[team])
        f[:, extra] += 0.05 * (f[:, extra] - raw["trials"] / 2)
        changed, _ = c.read(raw["labels"], team, f, raw["trials"])
        assert changed["metric"] == row["metric"]
        assert changed["spare_null_error"] > 0.102


def test_eight_cannot_determine_the_cone():
    v = p.rays((1 + sqrt(5)) / 2)
    v /= np.linalg.norm(v, axis=1)[:, None]
    chosen = list(p.NINE[0])
    a = c.design(v[chosen])
    _, _, vt = np.linalg.svd(a[:-1])
    r = vt[-1]
    alt = np.diag([-1.0, 1.0, 1.0, 1.0])
    alt[0, 1:] = alt[1:, 0] = 0.1 * r[:3]
    alt[c.I + 1, c.J + 1] = alt[c.J + 1, c.I + 1] = alt[c.I + 1, c.J + 1] + 0.1 * r[3:]
    assert (np.linalg.eigvalsh(alt) < 0).sum() == 1
    delta = c.charges(alt, v[chosen])
    assert abs(delta[:-1]).max() < 1e-12 and abs(delta[-1]) > 0.01
    sv = np.linalg.svd(c.design(v)[c.SUBSETS], compute_uv=False)
    assert [tuple(t) for t in c.SUBSETS[sv[:, -1] > 1e-8]] == p.NINE


def test_observability_for_general_curvature():
    ref = saved("pencil_inverse")
    cert = p.prove()
    assert (
        cert["nine_determinant_counts"] == ref["certificate"]["nine_determinant_counts"]
    )
    assert (
        cert["five_determinant_counts"] == ref["certificate"]["five_determinant_counts"]
    )
    assert cert["nine_determinant_counts"][0] == cert["five_determinant_counts"][0] == 0
    # Over the reals, all five-subsets suffice. Any four leave two
    # curvature components unobserved even using twelve area readings.
    phi = (1 + sqrt(5)) / 2
    fixed, area, shape = p.design(phi, sqrt(2 + phi))
    for count, rank in ((4, 19), (5, 21)):
        stacked = np.array(
            [
                np.vstack([fixed, area, shape[list(z)].reshape(-1, 21)])
                for z in combinations(range(12), count)
            ]
        )
        assert np.all(np.linalg.matrix_rank(stacked, tol=1e-8) == rank)
    assert (
        np.linalg.matrix_rank(
            np.vstack([fixed[:1], area, shape.reshape(-1, 21)]), tol=1e-8
        )
        == 20
    )


def test_curvature_and_beam_without_the_decoder():
    phi = (1 + sqrt(5)) / 2
    length = sqrt(2 + phi)
    fixed, area, shape = p.design(phi, length)
    metric = np.diag([-1.0, 1.0, 1.0, 1.0])

    def product(m, n):
        return (
            np.einsum("ik,jl->ijkl", m, n)
            - np.einsum("il,jk->ijkl", m, n)
            + np.einsum("ik,jl->ijkl", n, m)
            - np.einsum("il,jk->ijkl", n, m)
        ) / 2

    def rows(r):
        return np.array([r[p.PAIRS[i] + p.PAIRS[j]] for i, j in p.ENTRIES])

    space = rows(product(metric, metric))
    assert np.allclose(fixed @ space, [0, -1])
    assert np.max(abs(area @ space)) < 1e-12
    assert np.max(abs(shape @ space)) < 1e-12
    direction = p.rays(phi) / length
    source = np.r_[-1, direction[0]]
    beam = product(metric, np.outer(source, source))
    assert (
        np.max(abs(np.einsum("ik,ijkl->jl", metric, beam) - np.outer(source, source)))
        < 1e-12
    )
    optics = p.optics()
    same(optics, saved("pencil_inverse")["beam"])
    contrast = area @ rows(beam) / length**4
    assert np.max(abs(contrast - (1 - direction @ direction[0]) ** 2)) < 1e-12
    x, y, z, w = optics["predicted"]
    assert x == 0 and abs(y + z - 0.6 * w) < 1e-14
    assert np.allclose(
        np.sort(contrast / 4), np.sort([0, 1] + [y / w] * 5 + [z / w] * 5)
    )
    # A purely electric Weyl tide leaves all twelve traces unchanged.
    e = np.diag([1.0, -1.0, 0.0])
    b = np.zeros((6, 6))
    b[:3, :3] = e
    b[3:, 3:] = -e[::-1, ::-1]
    data = b[tuple(p.IJ)]
    assert abs(area @ data).max() < 1e-12
    assert abs(shape @ data).max() > 1
