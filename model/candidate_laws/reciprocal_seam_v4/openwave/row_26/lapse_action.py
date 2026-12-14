"""Infer the spatially constant term from the response of two central contacts."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import regional, score_clock as clock

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10


def pack(a):
    return np.rint(UNIT * np.asarray(a)).astype(np.int64).tolist()


def preparations():
    src = regional.f.st.src
    inputs, layers = src.inputs()
    u, x, y = clock.launches()

    def pure(v):
        return np.outer(v, v.conj()) / np.vdot(v, v).real

    return {
        "X": pure(x),
        "Y": pure(y),
        "U": pure(u),
        "rival": (pure(u) + 2 * pure(y)) / 3,
        "fringe": pure(u + x),
        "reference": inputs["reference"],
        "second_harmonic": inputs["second_harmonic"],
        "unsteady": inputs["odd_second_link"],
    }, layers


def read():
    src = regional.f.st.src
    states, (a, _) = preparations()
    manifest = src.shared_relays.preparation(4)
    assert manifest == json.loads(clock.OUT.read_bytes())["chart"]
    rep = src.repeat_effect(False)
    swap = src.o.swaps(3)(2, 3)
    turn = np.eye(243) - (1 + 1j) * (np.eye(243) - swap) / 2
    base = regional.channels(states["reference"])
    meter = regional.tickets()

    def repeat(rho, link):
        return np.trace(rep @ src.o.region(rho, link - 1, 2)).real

    rows = {}
    for name, rho in states.items():
        after = a @ rho @ a.conj().T
        # In the two controls read the second inner contact after a mark
        # before A or a full swap in place of the first inner turn.
        marked = (after + swap @ after @ swap) / 2
        booked = turn @ after @ turn.conj().T
        fresh = [
            repeat(x, j) for x, j in ((rho, 3), (after, 2), (marked, 2), (booked, 2))
        ]
        y3, y2, m, e = 3 - 4 * np.array(fresh)
        x = 4 * m - 2 * e - y2
        incidence = np.array([x, x + y2, y2 + y3, y3 + x, x])
        hist = regional.channels(rho)
        odd = hist[:, -3:].sum(axis=1)
        actual = np.r_[2 * odd[0], odd[1:-1:2] + 2 * odd[2:-1:2], 2 * odd[-1]]
        slope = meter @ (-(hist - base) * np.log(base)).sum(axis=1) / regional.BUDGET
        rows[name] = dict(
            central_repeats=pack(fresh),
            pressure=pack(x),
            outer_repeats=pack([repeat(rho, 1), repeat(after, 4)]),
            prediction=pack(incidence + x),
            ticket_odds=pack(odd),
            local=pack(actual),
            entropy_slopes=pack(slope),
        )
    return dict(
        chart=manifest,
        unit=UNIT,
        score_clock_sha256=sha256(clock.OUT.read_bytes()).hexdigest(),
        regional_sha256=sha256(regional.OUT.read_bytes()).hexdigest(),
        trials=rows,
        proper_lapse=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
