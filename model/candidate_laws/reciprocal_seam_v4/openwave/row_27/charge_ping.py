"""Two-way lower-charge histories on the 1235 three-seat registration."""

import json
from math import cos, hypot, pi, sin
from pathlib import Path

import numpy as np

from ..rest_reference import reply_span as source
from ..rest_reference.spatial_gap import PIN

OUT = Path(__file__).with_suffix(".json")
HOME, FAR = np.diag([1, 0, 0]), np.diag([0, 0, 1])


def move(u, rho):
    return u @ rho @ u.conj().T


def ask(rho, projector):
    return move(projector, rho), move(np.eye(3) - projector, rho)


def replies(rho, a, b, send):
    """All probabilities per original attempt, including the complement."""
    initial = sum(ask(rho, HOME)) if send else rho
    first = move(a, initial)
    second = move(b, first)
    # Separate copies for readout at home alone or with a premature far test.
    third = move(a, second)
    early = move(a, move(b, sum(ask(first, FAR))))
    live, absent = ask(second, FAR)
    events = [absent.trace().real]
    for _ in range(3):
        # First departure from far after 0, 1 or 2 additional successful stays.
        live, away = ask(move(b, move(a, live)), FAR)
        back, failed = ask(move(a, away), HOME)
        events.extend([back.trace().real, failed.trace().real])
        # On the surviving branch the intervening home test misses surely.
    events.append(live.trace().real)
    return dict(
        far1=first[2, 2].real,
        far2=second[2, 2].real,
        home3=third[0, 0].real,
        early3=early[0, 0].real,
        words=events,
    )


def meter(field, repeat):
    """One extra first-contact comparison on a fresh detector copy."""
    g, h = pi / 4, (2 * field + 3) / 72
    w = hypot(g, h)
    c, s = cos(w), sin(w) / w
    v, x = c - 1j * h * s, 1j * g * s
    gain = (x * v**3 * np.exp(-1j * (g + h))).real / (g * c)
    return -(repeat - 1 / 3) / (2 * h * s**2), gain


def panel(field):
    names, (a, b) = source.guide(field)
    p = move(a, HOME)[1, 1].real
    cases = []
    for rho in source.launches(b @ a):
        # Reverse one write later, with the opposite end now acting first.
        reverse = move(a, rho)[::-1, ::-1]
        for start, u, v in (
            (rho, a, b),
            (reverse, b[::-1, ::-1], a[::-1, ::-1]),
        ):
            repeat = move(u @ u, start)[0, 0].real
            price, gain = meter(field, repeat)
            off, on = [replies(start, u, v, send) for send in (False, True)]
            local = on["home3"] - off["home3"]
            cases.append(
                dict(
                    repeat=repeat,
                    price=price,
                    predicted_local=p * gain * price,
                    off=off,
                    on=on,
                    predicted_far=-local / p,
                    predicted_back=[-p * (1 - p) ** j * local for j in range(3)],
                )
            )
    return dict(field=field, names=names, hop=p, cases=cases)


def report():
    return dict(
        manifest=PIN,
        order=["plus", "plus_reverse", "minus", "minus_reverse"],
        far_depart=[4, 6, 8],
        home_return=[5, 7, 9],
        panels=[panel(field) for field in (-1, 0)],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
