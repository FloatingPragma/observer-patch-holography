"""An observer's terminal comparison commands the next booked colour exposure."""

import argparse
from fractions import Fraction as Q
import json
from math import cos, exp, pi, sin, sqrt
from pathlib import Path

import numpy as np

from .. import read as ground
from ..scale import read as scale

HERE = Path(__file__).resolve().parent
rec = ground.ref.parent
ball = rec.ball
GAIN = 243 * pi / 2
COPIES = 2**32
BOUND = 0.075


def frame():
    return ball.frame(rec.START, ball.analyser(pi / 2, 0), ball.X)


def odd(losses):
    return sum(
        np.linalg.norm(rec.ODD @ np.kron(u, v)) ** 2 for u in losses for v in losses
    )


def mark(h):
    """One common recorded setting per batch. The hand sees retained pairs only."""
    end, lost = rec.visit(rec.START, h, frame())
    p = float(np.linalg.norm(end) ** 2)
    x = rec.signs(ball.marginal(end) / p)
    hand = float(ball.calibrated(end / sqrt(p), rec.REF))
    back, other = rec.visit(end, h, ball.X)
    reverse = float(np.linalg.norm(back) ** 2 / p)
    loss = float(np.linalg.norm(lost) ** 2)
    event = odd([lost])
    turn = odd([lost, other])
    final, last = rec.visit(end, pi)
    np.testing.assert_allclose(
        ball.marginal(final), (ball.IDENTITY + ball.X) / 4, atol=1e-13, rtol=0
    )
    assert odd([lost, last]) < 1e-26
    np.testing.assert_allclose(
        ball.marginal(back), p * reverse * ball.IDENTITY / 2, atol=1e-13, rtol=0
    )
    ratio = sin(h / 2) ** 2
    np.testing.assert_allclose(x, [ratio / (2 - ratio), 0, 0], atol=2e-13, rtol=0)
    assert abs(loss - ratio / 2) < 1e-14
    assert abs(turn - loss**2) < 1e-14 and event < 1e-26
    assert abs(reverse / p - hand**2) < 1e-12
    assert abs(hand**2 + x[0] ** 2 - 1) < 1e-12
    return dict(
        h=float(h),
        x=ratio / (2 - ratio),
        forward=p,
        reverse=reverse,
        lost=ratio / 2,
        hand=round(hand, 12),
        squared_hand=round(hand**2, 12),
        hand_deficit=(ratio / (2 - ratio)) ** 2,
        odd=0,
        return_odd=(ratio / 2) ** 2,
    )


def mixed(pair):
    """The first Y hand, aligned by the observed joint coherence, on all kept pairs."""
    # Transform +X,−X at a and the two partner basis labels to |01>,|10>.
    plus, minus = np.array([[1.0, 1.0], [-1.0, 1.0]]) / sqrt(2)
    u = np.stack([np.kron(plus, [1, 0]), np.kron(minus, [0, 1])])
    aligned = u @ pair @ u.T
    aligned /= np.trace(aligned)
    assert abs(aligned[0, 1]) > 1e-10
    angle = np.angle(aligned[0, 1]) + pi / 2
    change = np.diag([1, np.exp(1j * angle)])
    rho = np.zeros((4, 4), complex)
    rho[1:3, 1:3] = change @ aligned @ change.conj().T
    left, right = [ball.hand(rho, d, ball.H, 1)[0][1] for d in (-ball.D, ball.D)]
    return float((right - left) / rec.REF)


def pooled(mu, var, n):
    """Fresh signed electric sample means before every pair. No batch labels retained."""
    sigma2 = 2 * var * GAIN**2 / n
    v = exp(-sigma2 / 2)
    r = v * np.exp(-1j * GAIN * mu)
    return response(r, 0.5)


def response(r, eta):
    s = 1 - 2 * eta * (1 - eta) * (1 - r.real)
    # Average over the exact first harmonic of the angle distribution.
    a = (rec.START @ frame()).copy()
    fixed, moving = a.copy(), a.copy()
    fixed[:, 1] = 0
    moving[:, 0] = 0
    w = np.stack([fixed.ravel(), moving.ravel()], axis=1)
    m = 1 - eta + eta * r
    pair = w @ np.array([[1, m.conjugate()], [m, s]]) @ w.conj().T
    h = mixed(pair)
    purity = float(np.trace(pair @ pair).real / np.trace(pair).real ** 2)
    assert abs(h - 2 * abs(m) / (1 + s)) < 1e-13
    deficit = 4 * eta**2 * (1 - abs(r) ** 2) / (1 + s) ** 2
    x = (1 - s) / (1 + s)
    assert abs(1 - x * x - h * h - deficit) < 1e-13
    assert abs(1 - purity - deficit / 2) < 1e-13
    return dict(
        retained=(1 + s) / 2,
        x=x,
        loss=(1 - s) / 2,
        first_hand_squared=h * h,
        shortfall=deficit,
        purity=purity,
    )


def rounded(d):
    return {k: float(format(v, ".12g")) for k, v in d.items()}


def command(rates):
    # No report is dropped. Failed calibrations send a park instruction.
    try:
        gain, phase = scale.decode(rates)
    except ValueError:
        return dict(status="park", direct=0.0, amplified=0.0)
    return dict(
        status="resolved",
        direct=abs(float(phase)),
        amplified=GAIN * abs(float(phase / gain)),
    )


def coupled(p):
    # Terminal phases are measured in the ascending address direction.
    # Both local hands see positive outward shifts, so use their +i setting.
    def phase(name):
        a, b = p[name]
        return complex(1 - 6 * a, 6 * b - 1)

    blank, live = phase("blank"), phase("live")
    rotor = -1j if p["edge"] == 51 else 1j
    a = (rotor * live).real
    assert a < 0
    eta = (1 - sqrt(-a / (1 - a))) / 2
    tuned = response(rotor * live, eta)
    assert abs(tuned["retained"] - 0.75) < 1e-13
    assert tuned["shortfall"] > 0 and 0 < eta < 0.5
    return dict(
        plain=rounded(response(live, 0.5)),
        plain_blank=rounded(response(blank, 0.5)),
        quarter=rounded(response(rotor * live, 0.5)),
        calibrated_split=round(eta, 12),
        tuned=rounded(tuned),
        tuned_blank=rounded(response(rotor * blank, eta)),
    )


def audit():
    src = json.loads((scale.HERE / "record.json").read_bytes())
    raw = json.loads((ground.HERE / "record.json").read_bytes())
    assert src["ground_sha256"] == ground.tr.ray.marker.digest(
        ground.HERE / "record.json"
    )
    survey = ball.path(None)
    assert survey["manifests"][src["run"]] == src["manifest"]
    rows = []
    for station, passive in zip(src["stations"], raw["passive"], strict=True):
        assert station["edge"] == passive["edge"]
        observed = command(station["rates"])
        assert observed["status"] == "resolved"
        gain, _ = scale.decode(station["rates"])
        blank_bound = GAIN * float(scale.ANGLE / (gain - scale.ANGLE))
        blank = station["rates"][:2] + station["rates"][:1]
        assert command(blank)["amplified"] == 0
        d = Q(-1, 27) if station["edge"] == 51 else Q(1, 243)
        h = observed["direct"]
        h_big = observed["amplified"]
        predicted = GAIN * abs(float(d))
        error = GAIN * station["field_error_bound"]
        assert abs(h_big - predicted) < error
        assert abs(cos(predicted)) < 1e-13
        blank = mark(0)
        direct = mark(h)
        big = mark(h_big)
        assert blank["lost"] < 1e-28
        assert abs(big["forward"] - 3 / 4) < error / 4
        var = passive["variance"]
        live = pooled(float(d), var, COPIES)
        assert abs(live["x"] - 1 / 3) < 1e-13
        tail = 2 * exp(-(BOUND**2) * COPIES / (4 * GAIN**2 * var))
        assert tail < 0.0001
        rows.append(
            dict(
                seam=station["edge"],
                clock=station["owner"],
                age=station["field_age"],
                direct=rounded(direct),
                coupled=coupled(passive),
                amplified=rounded(big),
                angle_error=round(error + 1e-12, 12),
                blank_loss_upper=round(blank_bound**2 / 8 + 1e-15, 15),
                ideal=rounded(mark(predicted)),
                half_gain=rounded(mark(predicted / 2)),
                mean_tail_upper=round(tail + 1e-11, 11),
                pooled_live=rounded(live),
                pooled_blank=rounded(pooled(0, var, COPIES)),
                one_sample_live=rounded(pooled(float(d), var, 1)),
                one_sample_blank=rounded(pooled(0, var, 1)),
            )
        )
    return dict(
        release=src["release"],
        manifest=src["manifest"],
        run=src["run"],
        scale_sha256=ground.tr.ray.marker.digest(scale.HERE / "record.json"),
        sites=survey["sites"],
        copies_per_arm=COPIES,
        angle_bound=BOUND,
        examples=[rounded(mark(h)) for h in (pi / 3, pi / 2, 2 / 729, 2 / 6561)],
        stations=rows,
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    text = json.dumps(audit(), indent=2) + "\n"
    output = HERE / "record.json"
    if args.write:
        output.write_text(text)
    assert output.read_text() == text
    print("Verified the two commanded exposures and mixed-hand controls.")
