"""Compare the two pooled pointer procedures through both native matchings."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import shared_pointer as s
from ..row_26 import stress_balance as balance
from ..row_27 import collision_phase as cp

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10


def pack(a):
    return np.rint(UNIT * np.asarray(a)).astype(np.int64).tolist()


def pooled(sign, twist=False):
    reference = s.regions.prepare(6)
    result = np.zeros_like(reference)
    for pair in s.PAIRS:
        _, trial = s.pointer(reference, s.wall.WORDS, pair, sign)
        if twist:
            colour = s.wall.WORDS[pair[0]]
            trial *= np.where(colour[:, None] == colour, 1, -0.5)
        result += trial
    return result / len(s.PAIRS)


def matches(rho):
    return np.array(
        [
            np.vdot(s.BASIS_EFFECT, s.regions.marginal(rho, (j, j + 1))).real
            for j in range(5)
        ]
    )


def apply(rho, layer):
    turn = s.wall.turn
    return turn(turn(rho, layer).conj().T, layer).conj().T


def read(rho):
    origins = {}
    for label, layer in zip("AB", (s.wall.A, s.wall.B), strict=True):
        active = layer[0]
        initial = matches(rho)
        rates = 1 - 2 * initial
        q = [2 * rates[0]]
        for j in range(1, 5):
            link = j if j in layer else j - 1
            other = 2 * j - 1 - link
            state = apply(rho, (link,))
            m = np.vdot(
                s.BASIS_EFFECT, s.regions.marginal(state, (other, other + 1))
            ).real
            q.append(rates[link] + 2 * (1 - 2 * m))
        q = np.r_[q, 2 * rates[-1]]
        _, flow, force, _ = balance.step(q, rates, active)
        terminal = apply(rho, layer)
        assert np.max(abs(terminal - rho)) < 1e-13
        origins[label] = dict(
            matches=pack(initial),
            after=pack(matches(terminal)),
            score=pack(q),
            current=pack(flow),
            force=pack(force),
            stress=pack((force[:-1] + force[1:]) / 2),
        )
    return origins


def report():
    trial = {}
    for arm, sign in zip(("sum", "difference"), (1, -1), strict=True):
        rho = pooled(sign)
        trial[arm] = read(rho)
        trial[arm]["collision_at_290"] = cp.pressure(rho)
        trial[arm]["phase_control"] = pack(1 - 2 * matches(pooled(sign, True)))
    assert cp.UNIT == UNIT
    return dict(
        chart=json.loads(s.OUT.read_bytes())["chart"],
        pointer_sha256=sha256(s.OUT.read_bytes()).hexdigest(),
        unit=UNIT,
        arms=trial,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
