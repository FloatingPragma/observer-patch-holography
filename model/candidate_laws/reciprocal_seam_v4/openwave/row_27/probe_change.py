"""Signed response to a second colour on the two compact-current guides."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from ..row_28 import guide_current as guide

OUT = Path(__file__).with_suffix(".json")
SIZE, START = guide.geometry(4)
EMPTY = SIZE
PROFILES = {"E": guide.E, "D": guide.D}


def launch(profile, start=START):
    # Row and column label the positions of 2 and 3. Last index means absent.
    x = np.zeros((SIZE + 1, SIZE + 1), complex)
    if profile is None:
        x[EMPTY, EMPTY] = 1
    else:
        x[start : start + 4, EMPTY] = profile
    return x


def advance(x, first, stop, *, contact=1, frozen=False):
    """Unobserved writes. contact != 1 is a changed two-mark control only."""
    if frozen:
        return x
    for t in range(first, stop):
        for i in range(t % 2, SIZE - 1, 2):
            swap = np.arange(SIZE + 1)
            swap[i : i + 2] = i + 1, i
            x = (x + 1j * x[swap][:, swap]) / (1 + 1j)
            x[i, i + 1] *= contact
            x[i + 1, i] *= contact
    return x


def rotate(x, site, angle):
    assert not x[:, :SIZE].any()
    out = x.copy()
    free = np.arange(SIZE + 1) != site
    out[free, EMPTY] *= np.cos(angle)
    out[free, site] = -1j * np.sin(angle) * x[free, EMPTY]
    return out


def signs(x, site):
    # 2 scores zero. Other sites and the unused mark are traced out.
    return 2 * np.vdot(x[:, EMPTY], x[:, site])


def record(x, sender, first, receiver, stop, **control):
    x = advance(x, 0, first, **control)
    normal = advance(x, first, stop, **control)
    trials = []
    for sign in (1, -1):
        out = advance(rotate(x, sender, sign * pi / 4), first, stop, **control)
        if abs(np.linalg.norm(out) - 1) > 1e-12:
            raise ArithmeticError("normalization")
        mean = signs(out, receiver)
        trials.append(
            dict(
                X=mean.real,
                Y=mean.imag,
                signal=float(np.linalg.norm(out[:, receiver]) ** 2),
                source=float(np.linalg.norm(out[receiver]) ** 2),
            )
        )
    a, b = trials
    return dict(
        source_at_send=abs(x[sender, EMPTY]) ** 2,
        source_at_end_without_probe=abs(normal[receiver, EMPTY]) ** 2,
        plus=a,
        minus=b,
        response=[(b["Y"] - a["Y"]) / 2, (a["X"] - b["X"]) / 2],
    )


def current(profile, marked):
    """Local parameter shifts reconstruct one factor of the ordered probe."""
    x = advance(launch(profile if marked else None), 0, 2)

    def contrast(angle):
        rows = []
        for i in range(START, START + 4):
            opposite = []
            for theta in (angle, -angle):
                out = advance(rotate(x, i, theta), 2, 6)
                opposite.append(
                    sum(f * signs(out, j) for j, f in enumerate(profile, START))
                )
            rows.append((opposite[0] - opposite[1]) / 2)
        return 1j * (profile @ rows)

    return contrast(pi / 4) + (1 - sqrt(2)) / 2 * contrast(pi / 2)


def report():
    reads = {}
    for name, profile in PROFILES.items():
        x = advance(launch(profile), 0, 1)[:, EMPTY]
        reads[name] = [abs(x[i] - x[i + 1]) ** 2 / 2 for i in (9, 11, 13)]
    modes = {}
    for marked in (False, True):
        a, b = (current(profile, marked) for profile in PROFILES.values())
        modes["pulse" if marked else "blank"] = dict(
            E=[a.real, a.imag], D=[b.real, b.imag], retarded=2 * (a * b).imag
        )
    on = launch(guide.D)
    return dict(
        scope="Prepared 24-home paths. Coherent colour response, no metric readout.",
        source_odd_9_11_13=reads,
        written_at_1_read_at_6=dict(
            blank=record(launch(None), 7, 1, 12, 6),
            pulse=record(on, 7, 1, 12, 6),
            translated=record(launch(guide.D, 18), 7, 1, 12, 6),
            frozen=record(on, 7, 1, 12, 6, frozen=True),
            contact_reversed=record(on, 7, 1, 12, 6, contact=-1),
        ),
        overlap=record(on, 10, 1, 10, 1),
        held=record(on, 6, 0, 12, 6),
        current_at_2_and_6=modes,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
