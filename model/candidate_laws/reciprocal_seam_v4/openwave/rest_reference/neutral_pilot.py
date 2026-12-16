"""Calibrate a separate neutral wave, then match both moving branches to it."""

import json
from math import asin, ceil, log, sqrt
from pathlib import Path

import numpy as np

from . import centre_current as cc, moving_clock as m

OUT = Path(__file__).with_suffix(".json")
ERR = 1e-5
# Per field: two pilot directions, two stops, four launches; 12 rest rates;
# two laboratory orderings with 16 moving rates and four current rates each.
QUESTIONS = 2 * (16 + 12 + 2 * (16 + 4))


def pilot(f, reverse):
    """Lower starts at seat 0 in the same finite eight-seat apparatus."""
    a, b, target = (7, 6, 5) if reverse else (4, 5, 6)
    state = np.zeros((8, 8, 4), complex)
    state[0, a] = [1, 0, 1 / sqrt(2), 1 / sqrt(2)]
    state[0, b] = [0, 1, 1j / sqrt(2), -1j / sqrt(2)]
    rates = []
    for parity in (0, 1):
        m.b.turn(state, f, parity)
        rates.append(np.sum(abs(state[:, target]) ** 2, axis=0).tolist())
    x, y, _, _ = rates[-1]
    return dict(
        send=[a, b],
        receive=target,
        rates=rates,
        turns=[x / (x + y), x + y],
        mixed=(x + y) / 2,
    )


def rest_clock(f):
    r = m.pa.gap_readout(f)
    c = (np.array(r["rates"]) * r["norms"]) @ m.b.Z.conj() / 4
    r["two_sweeps"] = float(-np.angle(c[2] / c[0]) / 4)
    return r


def tolerance(v, port, rest, sharp):
    # Each Cartesian component in a calibrated four-phase contrast costs ERR.
    def angle(contrast):
        return asin(1.415 * ERR / contrast)

    q, w, r = port["half_pitch"], port["half_angle"], rest["two_sweeps"]
    dq, dr = angle(port["contrast"]), angle(rest["min_contrast"]) / 2
    dw, dv = dq / 2, 2 * ERR
    assert q > dq and v > dv and r > dr and w - dw > (v + dv) * (q + dq)
    clock = [(w + t * dw - (v - t * dv) * (q - t * dq)) / (r - t * dr) for t in (-1, 1)]
    beta = [(v + t * dv) / (sharp - t * ERR) ** 0.25 for t in (-1, 1)]
    eps = [z / sqrt(1 - b * b) - 1 for z, b in zip(clock, beta, strict=True)]
    return dict(clock=clock, beta=beta, epsilon=eps)


def compare(f, sharp, rest, swap):
    lab = m.calibration(swap)
    speed = sharp**0.25
    pitches = m.select(f, speed * lab["beta"], matched=True)
    moving = m.fringe(f, pitches)
    currents = []
    for j, q in enumerate(pitches):
        r = cc.sample(f, q)
        currents.append([r["before"][j], r["after"][j]])
    branches = [x - y for x, y in currents]
    v = sum(branches) / 2
    clock = (moving["half_angle"] - v * moving["half_pitch"]) / rest["two_sweeps"]
    return dict(
        lab=lab,
        pitches=pitches,
        currents=currents,
        velocities=branches,
        fringe=moving,
        clock=clock,
        beta=v / speed,
        epsilon=clock / sqrt(1 - (v / speed) ** 2) - 1,
        tolerance=tolerance(v, moving, rest, sharp),
    )


def report():
    panels = []
    for f in (-1, 0):
        sites = m.b.source(f)[0]
        direct, reverse = [pilot(f, r) for r in (False, True)]
        sharp = direct["rates"][1][0]
        rest = rest_clock(f)
        panels.append(
            dict(
                field=f,
                direct=direct,
                reverse=reverse,
                neutral_speed=sharp**0.25,
                rest=rest,
                trials=[compare(f, sharp, rest, swap) for swap in (False, True)],
            )
        )
    return dict(
        manifest=m.b.sg.PIN,
        packet=m.b.sg.SOURCE,
        sites=sites,
        panels=panels,
        rate_error=ERR,
        questions=QUESTIONS,
        copies_per_question=ceil(log(2 * QUESTIONS / 0.01) / (2 * ERR**2)),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
