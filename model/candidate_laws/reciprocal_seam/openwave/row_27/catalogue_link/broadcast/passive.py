"""Terminal winding signs only, without a returning mixer."""

from cmath import exp
from math import cos


def receive(angle, pulse, j, prob):
    """Vacuum-normalized complex sign mean for j identical terminal laps."""
    return sum(
        w * exp(1j * j * (angle + x))
        for w, x in ((1 - prob, 0), (prob / 2, pulse), (prob / 2, -pulse))
    )


def infer(d1, d2):
    """Minimum probability of a nontrivial phase, and predicted third loss at equality."""
    assert d1 > 0 and 4 * d1 > d2 >= 0
    return 2 * d1**2 / (4 * d1 - d2), (d2 - d1) ** 2 / d1


def compare(source, mark, p0, dp):
    theta, phi = float(source) / 6, float(mark) / 6
    assert 0 < theta < 0.04 and 0 < phi < 0.013
    rows = []
    for p in (p0, p0 + dp):
        losses = []
        for j in range(1, 4):
            ref = receive(phi, theta, j, 0)
            on = receive(phi, theta, j, p)
            rev = receive(-phi, theta, j, p)
            assert abs(on - rev.conjugate()) < 1e-15
            assert abs((on / ref).imag) < 1e-15
            loss = 1 - on.real / ref.real
            assert abs(loss - p * (1 - cos(j * theta))) < 1e-15
            losses.append(loss)
        probability, third = infer(*losses[:2])
        assert abs(third - losses[2]) < 1e-14
        assert abs(probability - p) < 1e-8
        rows.append(dict(losses=losses, inferred=probability, third_prediction=third))
    return dict(
        source_response=str(source),
        signed_pilot_phase=phi,
        inputs=rows,
        inferred_increase=rows[1]["inferred"] - rows[0]["inferred"],
    )
