import gzip
import json
import math

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.replay_comparison import check_replay
from . import measure
from .read import analyze


def test_measured_aperture_counts_and_controls():
    data = json.loads(gzip.decompress((measure.HERE / "counts.json.gz").read_bytes()))
    result = analyze(data)
    check_replay(result, json.loads((measure.HERE / "results.json").read_text()))
    s = result["summary"]
    assert s["original_starts"] == 2 * 18 * 96 * 2**21
    assert s["native_matched_max_even_phase_bound_rad"] < 0.036
    assert s["quarter_turn_min_matched_negative_sine_lower"] > 0.17
    assert s["native_plus_two_station_even_sine_resolutions_of_36"] == 0
    assert s["native_minus_two_station_even_sine_resolutions_of_36"] == 0
    assert s["weak_matched_cos_difference_two_station_resolutions_of_36"] > 0


def test_hit_and_clear_histories_with_an_elliptic_readout():
    # Direct two-site matrix multiplication on the full three-contact orbit.
    # Keep the individual sectors and comparison signs, including rare paths.
    raw = (measure.sphere.HERE / "formation.json.gz").read_bytes()
    region = next(iter(json.loads(gzip.decompress(raw))["levels"].values()))
    cell = next(
        c
        for c in region["cells"]
        if sum(measure.sphere.clock.rest.sphere.first_word(c)) == 1
    )
    _, ring, stocks = measure.recovered(cell)
    products = measure.translated(stocks)
    v = stocks[0][3:]
    direction = np.eye(3)[np.argmin(abs(v))]
    direction -= np.dot(v, direction) * v
    direction /= np.linalg.norm(direction)
    analyzer = np.r_[np.zeros(3), (3 * v + (1 + 2j) * direction) / math.sqrt(14)]
    references = measure.translated([analyzer, *stocks[1:]])
    sites = np.arange(5)
    wind = 1
    plus = (1 + np.exp(2j * np.pi * wind * sites / 5)) @ products / math.sqrt(10)
    branches = [[plus, plus.conj()]]
    swap = np.eye(36).reshape(6, 6, 6, 6).swapaxes(0, 1).reshape(36, 36)
    for a, b, sign, contrast in (
        (0, 1, -1, math.sqrt(2)),
        (2, 3, 1, 0),
        (1, 2, -1, math.sqrt(2)),
    ):
        operators = law.seam_kraus(tuple(sorted((ring[a], ring[b]))), contrast)
        comparison = (np.eye(36) + sign * swap) / 2
        next_branches = []
        for first, second in ((0, 0), (0, 1), (1, 0)):
            gate = np.kron(operators[first], operators[second]) @ comparison
            for pair in branches:
                projected = []
                for wave in pair:
                    incoming = np.moveaxis(wave.reshape([6] * 5), (a, b), (0, 1))
                    outgoing = (gate @ incoming.reshape(36, -1)).reshape([6] * 5)
                    projected.append(np.moveaxis(outgoing, (0, 1), (a, b)).ravel())
                if np.linalg.norm(projected[0]) > 1e-11:
                    next_branches.append(projected)
        branches = next_branches
    assert len(branches) > 2
    for pair in branches:
        contrasts = []
        for q, state in zip((wind, -wind), pair, strict=True):
            spatial = references.conj() @ state
            modes = np.fft.fft(spatial) / math.sqrt(5)
            contrasts.append(2 * modes[0].conj() * modes[q % 5])
        np.testing.assert_allclose(
            contrasts[0], contrasts[1].conj(), atol=1e-13, rtol=2e-13
        )
