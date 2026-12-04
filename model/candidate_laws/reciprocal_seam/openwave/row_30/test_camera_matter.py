"""Independent direct spectroscopy and a spatial symmetry check on the camera."""

import json
from math import log

import numpy as np
from scipy.linalg import eigh

from model.candidate_laws.reciprocal_seam.openwave.row_30 import camera_matter as matter


def test_complete_camera_replay():
    assert matter.matches(matter.OUT, matter.result())


def test_two_site_columns_reproduce_all_terminal_banks():
    receipt = json.loads(matter.OUT.read_bytes())
    camera, charts = matter.camera_charts()
    sites = sorted(p for p, _ in camera["sites"])
    index = {p: i for i, p in enumerate(sites)}
    c = matter.screen_coordinates("l202", sites)
    side_a = c[:, 0] % 3 == 1
    for name, chart in charts.items():
        panel = receipt["charts"][name]
        # Compose the two active columns of every local energy meter in the full owner basis.
        h = np.zeros((len(sites), len(sites)))
        for p, q in chart.edges:
            i, j = index[p], index[q]
            h[i, i] += 8.5
            h[j, j] += 8.5
            h[i, j] -= 0.5
            h[j, i] -= 0.5
        energy, modes = eigh(h)
        assert np.min(np.abs(energy - 25.5)) > .002
        for trial in panel["readings"]:
            u, v = trial["mode"]
            phase = np.exp(2j*np.pi*((u*c[:, 1]+v*c[:, 2]) % (48*3))/(48*3))
            amplitudes = modes.T @ (side_a*phase/np.sqrt(side_a.sum()))
            received = modes @ (amplitudes*np.exp(-1j*energy*trial["exposure"]))
            loads = abs(received)**2
            local = [loads[index[panel[k]]] for k in ("interior_B", "irregular_B")]
            probabilities = np.array([*local, loads[~side_a].sum()-sum(local), loads[side_a].sum()])
            np.testing.assert_allclose(probabilities, trial["camera_probabilities"], atol=5.1e-11, rtol=0)
            counts = np.array(trial["receiver_counts"])
            assert counts.sum() == matter.SHOTS
            # Simultaneous 99% Bernstein limits for all four marginals of all 24 acquisitions.
            l = log(2*24*4/.01)
            margin = np.sqrt(2*matter.SHOTS*probabilities*(1-probabilities)*l) + 2*l/3
            assert np.all(abs(counts - matter.SHOTS*probabilities) <= margin + matter.SHOTS/matter.GRID)


def test_central_rebooking_receiver_is_dark_by_exact_threefold_rotation():
    camera, charts = matter.camera_charts()
    sites = sorted(p for p, _ in camera["sites"])
    coords = matter.screen_coordinates("l202", sites)
    delta = coords - coords[sites.index(camera["center"])]
    address = {tuple(d): p for d, p in zip(delta, sites, strict=True)}
    rotate = {p: address[tuple(np.roll(d, 1))] for p, d in zip(sites, delta, strict=True)}
    assert rotate[camera["center"]] == camera["center"]
    for name, chart in charts.items():
        rotated = {tuple(sorted((rotate[p], rotate[q]))) for p, q in chart.edges}
        assert (rotated == set(chart.edges)) == (name == "all_gateway_rebooking")
    # Rotation multiplies the initial A preparation by a nontrivial cube root.
    # A pointer amplitude at a fixed station is invariant and must vanish.
    a = coords[:, 0] % 3 == 1
    uv = (coords[a, 1:]-coords[a][0, 1:])//3
    phase = dict(zip(np.asarray(sites)[a], (2*uv[:, 0] + uv[:, 1]) % 3, strict=True))
    assert {(phase[rotate[p]] - phase[p]) % 3 for p in phase} == {2}


def test_carrier_determinants_and_compact_line_from_integer_bond_columns():
    # Independent row-pivot elimination over a different prime. Keep the
    # signed pivot product to certify an explicit nonzero determinant residue.
    camera, charts = matter.camera_charts()
    sites = sorted(p for p, _ in camera["sites"])
    index = {p: i for i, p in enumerate(sites)}
    for name, chart in charts.items():
        h2 = np.zeros((len(sites), len(sites)), dtype=np.int64)
        for p, q in chart.edges:
            i, j = index[p], index[q]
            h2[i, i] += 17
            h2[j, j] += 17
            h2[i, j] -= 1
            h2[j, i] -= 1
        if name == "archived_enrollment":
            odd = np.zeros(len(sites), dtype=np.int64)
            odd[index[1557803280]], odd[index[1557803281]] = 1, -1
            np.testing.assert_array_equal(h2 @ odd, 17*odd)
        prime = 1009
        matrix = (h2 - 51*np.eye(len(sites), dtype=np.int64)) % prime
        determinant = 1
        for i in range(len(sites)):
            pivot = i + np.flatnonzero(matrix[i:, i])[0]
            if pivot != i:
                matrix[[i, pivot]] = matrix[[pivot, i]]
                determinant = -determinant
            value = int(matrix[i, i])
            determinant = (determinant*value) % prime
            below = i+1 + np.flatnonzero(matrix[i+1:, i])
            factors = matrix[below, i]*pow(value, -1, prime) % prime
            matrix[below, i:] = (matrix[below, i:] - np.outer(factors, matrix[i, i:])) % prime
        assert determinant == {"archived_enrollment": 61, "all_gateway_rebooking": 506}[name]
