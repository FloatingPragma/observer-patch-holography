"""Independent duration and unknown phase decisions from local words and meters."""

from functools import cache
from itertools import product
import json
from math import comb, isclose

import numpy as np

from . import interval_runs
from .test_mail import C, FACES, STATIONS, incident, local_input, pulses, templates

PHASES = (-1, 0, 1)
DURATIONS = (95, 97)


def sequence(home, phase, duration):
    # Include write 4, when an advanced burst may start. This remains
    # identifiable from its undo on 5 even with words before 5 withheld.
    return np.roll(np.r_[0, pulses(home, (0, duration - 96))], phase)


@cache
def predict(home, own):
    """Apply the independent ring recurrence of test_mail to the extended code."""
    edges = incident(home)
    rings = FACES[home]
    other = 12 - home
    remote = incident(other)[0]
    own_moves = sequence(home, *own)
    rivals = np.stack(
        [sequence(other, p, d) for p, d in product(PHASES, range(94, 99))]
    )
    previous = np.zeros((15, 12))
    phi = previous.copy()
    close = np.zeros((15, 3))
    lap = C @ C.T
    rows = []
    for move, received in zip(own_moves, rivals.T, strict=True):
        triplet = np.sin(phi / 3)
        doublet = np.sin(phi / 2)
        kick = (12 / 25) * (triplet + doublet)
        close -= kick @ C[:, edges]
        close[:, 0] += move
        rows.append(
            np.column_stack(
                (close, close, 3 * triplet[:, rings], -2 * doublet[:, rings])
            )
        )
        drive = move * C[:, edges[0]] + received[:, None] * C[:, remote]
        previous, phi = phi, 2 * phi - previous + (drive - kick @ lap) / 3
    return np.stack(rows[1:], axis=1).reshape(3, 5, 160, 12)


def decide(home, gains, samples):
    (own,) = (
        p
        for p in product(PHASES, DURATIONS)
        if np.array_equal(sequence(home, *p)[1:], gains)
    )
    estimates = predict(home, own)
    costs = np.square(samples - estimates).sum(axis=-1) / 6
    # The earliest possible second launch is write 99. Its first remote
    # effect requires three more writes. Includes the midpoint of write 102.
    np.testing.assert_array_equal(costs[:, 1, :97], costs[:, 3, :97])
    score = -costs.sum(axis=-1)
    by_duration = np.logaddexp.reduce(score, axis=0) - np.log(3)
    choice = DURATIONS[np.argmax(by_duration[[1, 3]])]
    start = PHASES[np.argmax(np.logaddexp.reduce(score[:, [1, 3]], axis=1))]
    return own, choice, start, by_duration


def readings():
    for _, (info, tape, _) in interval_runs.load():
        yield {h: decide(h, *local_input(h, info, tape)) for h in STATIONS}


def test_shared_templates():
    # The older messages 01 and 10 encode durations 97 and 95 respectively.
    for h in STATIONS:
        for own, bits in (((0, 97), (0, 1)), ((1, 95), (1, 0))):
            joint = predict(h, own)
            for shift in (-1, 0):
                previous = templates(h, bits, shift)
                np.testing.assert_allclose(
                    joint[1 + shift, 3], previous[1], rtol=0, atol=1e-10
                )
                np.testing.assert_allclose(
                    joint[2 + shift, 1], previous[2], rtol=0, atol=1e-10
                )


def test_local_intervals_and_controls():
    # Use the opposite station's words as a label only after both local
    # decisions finish. The registered q rotation is used only for grouping.
    data = list(readings())
    saved = json.loads((interval_runs.HERE / "interval.json").read_bytes())
    assert len(data) == saved["arms"] == 48
    correct = np.array([[r[h][1] == r[12 - h][0][1] for h in STATIONS] for r in data])
    assert correct.all(axis=1).sum() == saved["both"] == 38
    q = np.arange(len(data)) % 3 - 1
    for j, h in enumerate(STATIONS):
        label = saved["by_site"][str(h)]
        assert correct[:, j].sum() == label["correct"] == 43
        assert isclose(
            label["tail"],
            sum(comb(48, k) for k in range(43, 49)) / 2**48,
            rel_tol=1e-14,
        )
        assert [correct[q == v, j].sum() for v in (-1, 0, 1)] == label["by_q"]
        assert sum(r[h][2] == r[12 - h][0][0] for r in data) == label["phase"]
        assert sum(r[12 - h][0][1] == 95 for r in data) == label["short_count"]
        comparisons = []
        for r, reference in zip(data, saved["rows"], strict=True):
            _, choice, start, fits = r[h]
            p, d = r[12 - h][0]
            target = reference[str(h)]
            assert (p + 5, d) == (target["onset"], target["actual"])
            assert (choice, start + 5) == (target["choice"], target["start"])
            assert target["early"] == 0
            np.testing.assert_allclose(fits, target["fits"], rtol=0, atol=1e-8)
            np.testing.assert_allclose(
                fits[3] - fits[1], target["difference"], rtol=0, atol=1e-8
            )
            k = d - 94
            comparisons.append(fits[k] - fits[[k - 1, k + 1, 2]])
        for group, mask in (("blank", q == 0), ("energized", q != 0)):
            gains = np.asarray(comparisons)[mask]
            target = label["comparison"][group]
            assert len(gains) == target["count"]
            np.testing.assert_allclose(
                gains.sum(axis=0), target["gain"], rtol=0, atol=1e-8
            )
            assert (gains > 0).sum(axis=0).tolist() == target["wins"]
