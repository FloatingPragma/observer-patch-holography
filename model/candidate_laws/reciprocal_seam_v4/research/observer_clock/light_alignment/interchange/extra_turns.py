"""Bound the change in a mobile price using only single-spoke refusals."""

import json
from math import expm1, log

import numpy as np

from ..joint_price import bath
from . import port_work


CREDIT = 6.
SHOTS = 1_000_000
SEED = 11971207
SETTINGS = 12
FAMILY = .01


def zero_limit(attempts=SHOTS, family=FAMILY, settings=SETTINGS):
    """Simultaneous one-sided limits at settings with zero failures."""
    if attempts <= 0 or settings < 1 or not 0 < family < 1:
        raise ValueError("Invalid trial counts or error budget")
    loss = log(family/settings)/attempts
    return dict(refusal=-expm1(loss), contact=-bath.G*expm1(loss/2))


def draws(theta, occupation, fixed, rng):
    """Generate the Poisson total, then mark every quantum with its mode."""
    if not 0 <= fixed < CREDIT < 2*np.pi or not np.all(theta > 0):
        raise ValueError("Invalid work threshold or oscillator range")
    intensity = occupation.sum()
    if not intensity > 0 or np.any(occupation < 0):
        raise ValueError("Unresolved occupation")
    quanta = rng.poisson(intensity, SHOTS)
    occupied = quanta[quanta > 0]
    starts = np.cumsum(occupied)-occupied
    modes = rng.choice(theta, size=int(occupied.sum()), p=occupation/intensity)
    cost = np.add.reduceat(modes, starts) if len(starts) else np.empty(0)
    # Identical samples for the two generators. All other trials have no quantum.
    plain = np.count_nonzero(cost+fixed > CREDIT)
    lifted = np.count_nonzero(cost+fixed+2*np.pi*occupied > CREDIT)
    if lifted != len(occupied):
        raise ValueError("An excited lifted oscillator got through")
    upper = np.exp(6*(fixed-CREDIT)+occupation @ np.expm1(6*theta))
    return dict(principal=int(plain), alternate=int(lifted),
                principal_upper=float(upper), alternate_rate=float(-np.expm1(-intensity)))


def scan(prepared=None):
    _, settings, ref = port_work.setup() if prepared is None else prepared
    rng = np.random.default_rng(SEED)
    trials = []
    for home, peers in settings:
        for peer in peers:
            k = len(trials)
            fixed = bath.CHI*np.sum(ref.gradient[:, k]**2)
            result = draws(ref.theta, ref.alpha[:, k]**2, fixed, rng)
            trials.append(dict(home=home, peer=peer, **result))
    if len(trials) != SETTINGS:
        raise ValueError("Wrong number of comparisons")
    output = dict(manifest_sha256=bath.source.waves.step.PIN, credit=CREDIT,
                  seed=SEED, shots=SHOTS, family=FAMILY, trials=trials)
    if all(row["principal"] == 0 for row in trials):
        bound = zero_limit()
        output["limits"] = dict(**bound, six_cycle=2*bound["contact"],
                                ideal=max(row["principal_upper"] for row in trials))
    return output


if __name__ == "__main__":
    print(json.dumps(scan(), indent=2, allow_nan=False))
