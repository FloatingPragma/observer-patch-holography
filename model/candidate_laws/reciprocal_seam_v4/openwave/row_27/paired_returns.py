"""Two signed launches in one continuing field record after the GH release."""

from itertools import product
import json
from pathlib import Path

import sympy as sp

from . import aperture_delay as d

OUT = Path(__file__).with_suffix(".json")
BRANCHES = ((0, 0), (0, -4), (4, -4))  # changes HG, HV, in thirds
SETTINGS = ((1, 0), (sp.Rational(1, 2), 0), (1, 1))  # turn gain and wait


def train(chart, branch, signs, gain, wait):
    """H8 emits twice. P8 registers every sample before the mirror kick."""
    bank, scale, lap = chart
    h, p = bank[:, 0], bank[:, 2]
    hg, hv = branch
    inward = hv * h - hg * (h + bank[:, 1])
    q = sp.zeros(bank.rows, 1)
    flux = sp.zeros(bank.rows, 1)
    at_p, at_h = [0], [hv]
    for n in range(1, 6 + wait):
        if n <= 2:
            flux += signs[n - 1] * h
        flux -= (lap * q + inward) / 3
        q += scale * flux
        at_p.append(p.dot(q))
        at_h.append(hv + h.dot(q))
        flux += signs[2] * gain * at_p[n - wait] * p
    return sp.Matrix([at_p, at_h])


def read(chart, branch, gain, wait):
    signs = sp.Matrix(list(product((-1, 1), repeat=3)))
    runs = [train(chart, branch, tag, gain, wait) for tag in signs.tolist()]
    p = sp.Matrix.vstack(*(r[0, :] for r in runs))
    h = sp.Matrix.vstack(*(r[1, :] for r in runs))
    receive = signs[:, :2].T * p / 8
    echo = signs[:, :2].T * sp.diag(*signs[:, 2]) * h / 8

    def first(x):
        return [next([n, str(v)] for n, v in enumerate(x[i, :]) if v) for i in (0, 1)]

    return first(receive), first(echo), sum(p[:, 2]) / 8


def report():
    prior = json.loads(d.OUT.read_bytes())
    chart, _ = d.field()
    assert prior["manifest_sha256"] == d.f.MANIFEST
    assert prior["priority_forward_reverse"] == [[10, 10], [11, 11], [35, 35]]
    same, distinct = (d.stock(h, 6) for h in (1, 2))
    readings = []
    for gain, wait in SETTINGS:
        arms = [read(chart, b, gain, wait) for b in BRANCHES]
        receive, echo, _ = arms[0]
        assert receive[0][1] == receive[1][1] and echo[0][1] == echo[1][1]
        assert all((r, e) == (receive, echo) for r, e, _ in arms)
        background = []
        for w in (1 / 3, 2 / 3, 1):
            weights = (1 - w) * same + w * distinct
            background.append(
                sum(float(a[2]) * float(z) for a, z in zip(arms, weights, strict=True))
            )
        send = [0, 1]
        arrive = [t for t, _ in receive]
        turn = [t + wait for t in arrive]
        back = [t for t, _ in echo]
        intervals = [x[1] - x[0] for x in (send, turn, back)]
        intervals.append(sum(back) / 4 - sum(send) / 4)
        readings.append(
            dict(
                gain=str(gain),
                wait=wait,
                sent=send,
                incident=arrive,
                turn=turn,
                return_h=back,
                intervals=intervals,
                p_tag=receive[0][1],
                h_tag=echo[0][1],
                p_background_at_two=background,
            )
        )
    return dict(
        scope="Simulated signed first responses in supplied write units after the stopped release.",
        manifest_sha256=d.f.MANIFEST,
        ports=[list(d.a.PORTS[i]) for i in (0, 2)],
        w=[1 / 3, 2 / 3, 1],
        runs=readings,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
