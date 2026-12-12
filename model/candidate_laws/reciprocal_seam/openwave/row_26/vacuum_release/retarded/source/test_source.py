"""Independent graph, native material exchange, kick and tensor checks."""

from cmath import exp
from collections import defaultdict
from itertools import combinations, permutations
import json
from math import isclose, sin, sqrt

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.source import (
    source as src,
)

F = json.loads(src.MESH.read_bytes())[1]["F1"]
SETTINGS = [(e, s) for e in range(6) for s in (-1, 1)]


def point(x):
    return complex((2 * x[0] + x[1]) / 6, x[1] * sqrt(3) / 6)


def test_graph_and_three_matchings():
    for e, side in SETTINGS:
        sites = src.chain(e, side)
        c, b, a, d = sites
        assert src.plus(a, b) == src.plus(c, d)
        assert src.diff(a, b) in src.CORNERS
        assert src.CORNERS[(e + 1 if side == 1 else e - 2) % 6] in (c, d)
        bonds = src.contacts(sites)
        assert len(bonds) == 9
        assert {frozenset(z) for z in bonds if set(z) <= set(sites)} == {
            frozenset(z) for z in zip(sites, sites[1:])
        }
        # All neighbours from the Euclidean metric on the two sublattices.
        for x in sites:
            neighbours = {
                (i, j)
                for i in range(-7, 8)
                for j in range(-7, 8)
                if i % 3 == j % 3 != 0
                and isclose(abs(point((i, j)) - point(x)), 1 / sqrt(3))
            }
            assert neighbours == {
                y for bond in bonds if x in bond for y in bond if y != x
            }
            assert {hi[1] - lo[1] for lo, hi in bonds if x in (lo, hi)} == {1, 2}
            assert (
                len(
                    {
                        (hi[0] - lo[0], hi[1] - lo[1])
                        for lo, hi in bonds
                        if x in (lo, hi)
                    }
                )
                == 3
            )


def test_all_native_odd_records_and_active_block():
    for means in ((1, -0.25, 1), (0.875, 0, 0.875)):
        records = src.measure(means, F)
        for e, side in SETTINGS:
            sites = src.chain(e, side)
            external = sorted({x for b in src.contacts(sites) for x in b} - set(sites))
            owners = list(sites) + external
            edges = sorted(
                tuple(sorted((owners.index(a), owners.index(b))))
                for a, b in src.contacts(sites)
            )
            parity = defaultdict(float)
            drive = defaultdict(float)
            for weight, signs in src.bank(means):
                psi = {
                    word + (4,) * len(external): signs[word.index(5)] / sqrt(24)
                    for word in permutations((1, 2, 3, 5))
                }
                for i, j in edges:
                    for word, amp in psi.items():
                        assert sum(CHARGE_THIRDS[k] for k in word) == 0
                        event = swap_term(word[i], word[j])
                        final = list(word)
                        final[i], final[j] = event.left, event.right
                        assert event.amplitude == 1
                        val = psi.get(tuple(final), 0.0)
                        if val:
                            assert abs(event.flux) in (0, 4)
                        cross = amp * val * (F if event.flux else 1)
                        parity[i, j] += weight * (amp**2 - cross) / 2
                        if (i, j) == (1, 2):
                            drive[abs(event.flux)] += weight * cross
            internal = [(0, 1), (1, 2), (2, 3)]
            outer = [b for b in edges if b not in internal]
            for k, pair in enumerate(internal + outer):
                assert (
                    abs(parity[pair] - records["odd_CB_BA_AD_and_six_outside"][k])
                    < 2e-15
                )
            assert abs(drive[0] - 0.5) < 2e-15
            assert abs(drive[4] - means[1] * F / 2) < 2e-15


def test_directional_curvature_and_orientation_average():
    for h in (0, -0.125, -0.25, -0.5, -1):
        for e in range(6):
            tensors = []
            for side in (-1, 1):
                c, b, a, d = map(point, src.chain(e, side))
                u = (a - b) / abs(a - b)
                x, y = (c - b) / u, (d - a) / u
                assert abs(x + y) < 1e-15
                coeff = [(x, 1), ((a - b) / u, h), (y, 1)]
                xx = sum(z.real**2 * w for z, w in coeff) * F / 4
                xy = sum(z.real * z.imag * w for z, w in coeff) * F / 4
                yy = sum(z.imag**2 * w for z, w in coeff) * F / 4
                if h < 0:
                    assert xx * yy - xy * xy < 0
                tensors.append((xx, xy, yy))
            xx, xy, yy = [sum(v) / 2 for v in zip(*tensors)]
            assert abs(xx - F * (h + 0.5) / 12) < 2e-15
            assert abs(xy) < 2e-15 and abs(yy - F / 8) < 2e-15
            if h > -0.5:
                assert xx * yy - xy * xy > 0
        row = src.measure((1, h, 1), F)
        assert abs(row["inverse_inertia"] - F * (2 + h) / 24) < 2e-15
        assert abs(row["exchange_work"] - (15 - F * (2 + h)) / 4) < 2e-15


def test_kicks_predict_held_initial_velocity():
    for means in ((1, -0.125, 1), (1, -0.25, 1), (0.875, 0, 0.875)):
        p, m = src.measure(means, F)["kick_bins"]
        assert all(abs(sum(z) - 1) < 1e-15 and min(z) > 0 for z in (p, m))
        k = 0.63
        estimate = sum(
            (p[i] - p[i + 1] - m[i] + m[i + 1])
            * 3
            / (4 * sin(src.THETA))
            * (j * src.ELL)
            * sin(k * j * src.ELL)
            for i, j in ((0, 1), (2, 2))
        )
        velocity = 0
        for e, side in SETTINGS:
            z = list(map(point, src.chain(e, side)))
            for weight, signs in src.bank(means):
                psi = [s * exp(1j * k * x.imag) / 2 for x, s in zip(z, signs)]
                for i, j in combinations(range(4), 2):
                    if isclose(abs(z[i] - z[j]), 1 / sqrt(3)):
                        # i[H,Y] on an occupied pair, including both orientations.
                        velocity += (
                            weight
                            * (psi[i].conjugate() * psi[j]).imag
                            * (z[j] - z[i]).imag
                            * F
                            / 12
                        )
        assert abs(velocity - estimate) < 2e-15


def test_remote_scaling_and_degenerate_source():
    result = src.run()
    bank = result["banks"]
    for row in bank[:-1]:
        h = row["adjacent_sign_means"][1]
        assert abs(row["pair_contrast_multiplier"] + h / 4) < 1e-15
        assert (
            abs(
                row["work_gap"]
                - 6 * (bank[0]["inverse_inertia"] - row["inverse_inertia"])
            )
            < 1e-15
        )
        for run, ref in zip(
            row["predicted_inward_per_rate"], bank[2]["predicted_inward_per_rate"]
        ):
            for x, y in zip(run, ref):
                assert y > 0 and abs(x + 4 * h * y) < 1e-22
    for k in ("exchange_work", "inertia", "inverse_inertia"):
        assert isclose(bank[2][k], bank[-1][k], abs_tol=1e-14, rel_tol=0)
    for p, m in zip(bank[2]["kick_bins"], bank[-1]["kick_bins"]):
        assert all(abs(x - y) < 1e-15 for x, y in zip(p, m))
    assert bank[-1]["drive_gap"] == 0
    assert all(z == 0 for run in bank[-1]["predicted_inward_per_rate"] for z in run)
