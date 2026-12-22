"""Independent checks for the measured restoring response."""

from pathlib import Path
import json

import numpy as np
from scipy.sparse import csr_matrix

from model.candidate_laws.unison.round_screen import receive
from model.candidate_laws.unison.round_screen.spectra.identification import restoring


def test_opening_projections_match_a_dense_detector_on_other_gains():
    # Fixed arrays for arithmetic checks, without any settlement interpretation.
    rng = np.random.default_rng(333)
    G = np.array([[1., -.9, 0.], [1., 0., -1.], [0., .9, -1.]])
    m = .17
    x = rng.normal(size=(130, 3))
    f = rng.normal(size=(131, 3))
    tape = dict(close=np.vstack([x @ G.T, np.zeros(3)]), rate=np.zeros((131, 3, 4)))
    tape["rate"][:-1, :, 2] = m*x
    tape["lo"] = tape["hi"] = np.roll(tape["close"], 1, axis=0)
    tape["rate"][1:, :, 0] = m*x
    for gains in ((.9, -.31, 1.7), (.8, 0., -1.)):
        difference = gains[0] * x @ G.T @ G + gains[1]*m*x - gains[2]*f[1:] @ G
        tape["rate"][1:, :, 1] = -difference.cumsum(axis=0)
        observed = restoring.moments(tape, f, csr_matrix(G), m)
        expected = np.zeros_like(observed)
        for pos, sign, change in zip(x, f[1:], difference, strict=True):
            z, u = G.T @ G @ pos, -G.T @ sign
            smoothed = np.linalg.lstsq(np.vstack((G, m*np.eye(3))),
                                         np.r_[G @ pos, m*pos], rcond=None)[0]
            rows = np.stack((z / np.linalg.norm(z), smoothed / max(
                np.linalg.norm(smoothed), np.linalg.norm(G @ smoothed)), u / np.linalg.norm(u)))
            expected += rows @ np.column_stack((z, m*pos, u, change))
        np.testing.assert_allclose(observed, expected, atol=1e-11)
        np.testing.assert_allclose(np.linalg.solve(observed[:, :3], observed[:, 3]),
                                   gains, atol=1e-11)


def test_outer_box_keeps_feasible_points_and_declines_weak_designs():
    assert restoring.confidence(np.zeros((3, 4)), 10, 9., .25) is None
    weak = np.column_stack((np.eye(3), np.ones(3)))
    assert restoring.confidence(weak, 10, 9., .25) is None
    matrix = 2000 * np.array([[1., .07, .5], [0., -.8, .03], [.1, 0., .3]])
    count, risk, m, peak = 97, .01, .2, 12.
    for scale in (.3, 4.):
        target = scale * np.array([-.7, .5, 1.2])
        h, b, _ = target
        s = restoring.PRECISION
        sd = np.sqrt((1 + h*h + b*b)/s + s*(1 + m*m)/2)
        radius = np.sqrt(4*count*np.log(6/risk))*sd*np.sqrt([peak, 1., peak])
        for signs in np.ndindex(2, 2, 2):
            scores = matrix @ target + radius*(2*np.array(signs)-1)
            box = restoring.confidence(np.column_stack((matrix, scores)), count, peak, m, risk)
            assert all(abs(entry["value"] - value) <= entry["radius"]
                       for entry, value in zip(box.values(), target, strict=True))


def test_replay_measured_moments():
    log, tape, receipts = receive.both(1803)
    surface = restoring.chart(log["faces"])
    result = json.loads(Path(__file__).with_name("restoring.json").read_bytes())
    row = next(r for r in result["runs"] if r["run"] == "L2-1803")
    assert row["active"] == receipts["first"]["active_sha256"]
    G = restoring.matrix(surface)
    np.testing.assert_allclose(G @ np.sqrt(surface.area), 0., atol=1e-14)
    measured = restoring.moments(tape, receive.loads(log, tape), G, row["gain"])
    np.testing.assert_allclose(measured, row["moments"], atol=1e-9)
