"""Simulated independent H8 and P8 transmissions on the stopped Level 202 fork."""

from itertools import product
import json
from pathlib import Path

import sympy as sp

from ..row_27 import paired_returns as prior

OUT = Path(__file__).with_suffix(".json")
SIGNS = sp.Matrix(list(product((-1, 1), repeat=3)))


def trial(chart, branch, signs, p_send):
    """Flux kicks after reading the current mark. No feedback or mirror."""
    bank, scale, lap = chart
    h, p = bank[:, 0], bank[:, 2]
    hg, hv = branch
    inward = hv * h - hg * (h + bank[:, 1])
    q, flux = (sp.zeros(bank.rows, 1) for _ in range(2))
    tape = []
    for n in range(4):
        tape.append([hv + h.dot(q), p.dot(q)])
        if n == 3:
            break
        if n in (0, 1):
            flux += signs[n] * h
        if n == p_send:
            flux += signs[2] * p
        flux -= (inward + lap * q) / 3
        q += scale * flux
    return sp.Matrix(tape)


def read(chart, branch, p_send):
    """Independent sign averages retain all eight interventions."""
    runs = [trial(chart, branch, s, p_send) for s in SIGNS.tolist()]
    h, p = (sp.Matrix.hstack(*(run[:, j] for run in runs)) for j in (0, 1))
    signed = (p * SIGNS[:, :2]).row_join(h * SIGNS[:, 2]) / 8
    arrivals = [
        next((i, val) for i, val in enumerate(signed[:, j]) if val) for j in range(3)
    ]
    return arrivals, sum(p[2, :]) / 8


def decode(home, away):
    """H sends twice then receives. P sends independently then receives twice."""
    a, b, c = map(sp.Rational, home)
    d, e, f = map(sp.Rational, away)
    if b <= a or f <= e:
        raise ValueError("require ordered tag spacings")
    ratio = (f - e) / (b - a)
    return ratio, ((c - a) + (e - d) / ratio) / 2


def display(arrivals, p_report, p_rate=2):
    h = [7, 10, 7 + 3 * arrivals[2][0]]
    p = [-5 + p_rate * i for i in (p_report, arrivals[0][0], arrivals[1][0])]
    z, half = decode(h, p)
    return dict(H=list(map(str, h)), P=list(map(str, p)), ratio=str(z), half=str(half))


def report():
    chart, _ = prior.d.field()
    stored = json.loads(prior.OUT.read_bytes())
    assert stored["manifest_sha256"] == prior.d.f.MANIFEST
    prompt, wait = [], []
    backgrounds = {}
    for p_send, rows in enumerate((prompt, wait)):
        for branch in prior.BRANCHES:
            timings, background = read(chart, branch, p_send)
            rows.append(timings)
            recorded = backgrounds.setdefault(branch, background)
            assert recorded == background
    assert all(x == prompt[0] for x in prompt)
    assert all(x == wait[0] for x in wait)
    same, distinct = (prior.d.stock(i, 6) for i in (1, 2))
    mixes = []
    for w in (1 / 3, 1):
        probabilities = (1 - w) * same + w * distinct
        value = sum(
            weight * float(backgrounds[branch])
            for weight, branch in zip(probabilities, prior.BRANCHES, strict=True)
        )
        mixes.append(dict(w=w, P8_at_two=float(value)))
    return dict(
        scope="Three independent signs after charge readout. Simulated field writes only.",
        manifest_sha256=prior.d.f.MANIFEST,
        ports=stored["ports"],
        mixes=mixes,
        branches=[
            dict(hg=hg, hv=hv, P8_at_two=str(backgrounds[hg, hv]))
            for hg, hv in prior.BRANCHES
        ],
        arrivals=[[[n, str(y)] for n, y in row] for row in (prompt[0], wait[0])],
        prompt=display(prompt[0], 0),
        known_wait=display(wait[0], 1),
        hidden_wait=display(wait[0], 0),
        changed_P_clock=display(prompt[0], 0, sp.Rational(21, 10)),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
