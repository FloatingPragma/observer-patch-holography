"""Build the line transfer link by link and check the detector without a search."""

from functools import reduce
import json
from operator import matmul
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ....runner import check
from . import send_line as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def actions(d, g, schedule):
    """Independent two-order generator, including physical waits at idle ends."""
    e = np.diag([-d, d])
    h = e-g*np.array([[0, 1], [1, 0]])
    a = expm(-1j*h)
    wait = expm(-1j*e)
    instructions = [gate for n in schedule for gate in [a]+[wait]*n]
    encoder = reduce(matmul, instructions[::-1])
    decoder = reduce(matmul, instructions)
    # Both matchings see the same diagonal even at the two unpaired ends.
    unit = np.eye(8)
    for parity in (0, 1):
        layer = np.diag([-d, d]*4)
        for i in range(parity, 7, 2):
            layer[i:i+2, i:i+2] += g*np.array([[1., -1.], [-1., 1.]])
        unit = expm(-1j*layer) @ unit
    return np.linalg.eigh(h)[1], a, encoder, decoder, unit


def test_preparation_does_not_read_the_guide_settings():
    check(m.read(), DATA)
    assert DATA["electron_rest_energy"] is None
    source = json.loads(Path(m.push.__file__).with_suffix(".json").read_bytes())
    for trial, row in zip(source["panels"], DATA["panels"], strict=True):
        obs = m.push.estimate(trial["blank"], trial["readings"])
        assert len(row["waits"]) == 6 and sum(row["waits"]) <= 166
        assert np.ptp(obs["tilt"])/2 < 1.4e-8
        assert np.ptp(obs["half_trace"])/2 < 1.65e-7
        t = np.mean(obs["tilt"])
        g = np.arccos(np.mean(obs["half_trace"]))/2/np.hypot(1, t)
        lines, _, encoder, _, _ = actions(g*t, g, row["waits"])
        matrix = lines.T @ encoder[:, [row["lower_start"], 1-row["lower_start"]]]
        assert abs(matrix[1, 0]) < 5e-6 and abs(matrix[0, 1]) < 5e-6


def test_stationary_then_unrestricted_flight():
    for row in DATA["panels"]:
        d = (2*row["field"]+3)/72
        lines, a, encoder, decoder, step = actions(d, np.pi/4, row["waits"])
        starts = [row["lower_start"], 1-row["lower_start"]]
        for j, report in enumerate(row["reports"]):
            line = lines[:, j % 2]
            actual = encoder[:, starts[j % 2]]
            if j < 2:
                assert abs(lines[:, 1-j] @ actual) < 5e-6
                assert max(abs(report["inner"]-line[0]**2)) < 1e-10
                rho = np.outer(line, line)
            else:
                # The record after the first visit destroys the off-diagonal.
                p = abs(a[:, starts[j % 2]])**2
                rest = encoder @ a.conj().T
                pop = abs(lines.T @ rest)**2 @ p
                rho = lines @ np.diag(pop) @ lines.T
                assert max(abs(report["inner"]-rho[0, 0])) < 2e-10
            for n, observed in zip(DATA["sweeps"], report["far"], strict=True):
                out = decoder @ np.linalg.matrix_power(step, n)[-2:, :2]
                expected = np.diag(out @ rho @ out.conj().T).real
                assert max(abs(expected-observed)) < 2e-10
            assert report["far"][0] == [0, 0] and min(report["far"][1]) > .006
        low, high, marked, other = [r["far"][-1] for r in row["reports"]]
        assert np.max(abs(np.subtract([low, high], row["predicted"]))) < 3e-10
        assert row["equal_price"][0][starts[0]] < .037
        assert low[starts[0]] > .382 and low[starts[1]] < .009
        assert high[starts[1]] > .249 and high[starts[0]] < .009
        # A recorded detuned turn has unequal sharp populations. Their
        # remaining contrast is resolved on the more detuned pair.
        contrast = np.max(abs(np.subtract(marked, other)))
        if abs(d) > .04:
            assert 1.3e-7 < contrast < 1.5e-7
        else:
            assert contrast < 2e-9


def test_equal_price_control_passes_the_short_recoil_experiment():
    pushed = json.loads(Path(m.push.__file__).with_suffix(".json").read_bytes())
    for row in pushed["panels"]:
        d = (2*row["field"]+3)/72
        _, a, _, _, step = actions(d, np.pi/4, [1])
        states = m.push.launch(a)
        changed = step.copy()
        changed[[0, -1]] *= np.exp(-.2j)
        for n in range(-4, 5):
            z = np.exp(2j*n*np.repeat(np.arange(4), 2)/3)
            for u in (step, changed):
                bank = m.push.crossings(z, u, states)
                expected = row["readings"][abs(n)-1][int(n < 0)] if n else row["blank"]
                assert np.max(abs(np.subtract(bank, expected))) < 2e-10


def test_two_copy_success_can_include_both_losses_and_wrong_lines():
    for row in DATA["panels"]:
        d = (2*row["field"]+3)/72
        _, _, _, _, step = actions(d, np.pi/4, row["waits"])
        far = np.linalg.matrix_power(step, 64)[-2:, :2]
        determinant = abs(np.linalg.det(far))**2/2
        (same, different), *controls = row["comparison"]
        assert same == 0 and abs(different-determinant) < 1e-10
        assert different > .0489
        for equal, orthogonal in controls:
            assert equal > .016 and abs(orthogonal-2*equal) < 1e-10
