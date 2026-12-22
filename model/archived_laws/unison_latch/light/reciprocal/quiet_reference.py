"""A finite conditional reference from an ordinary active quiet cut."""

from collections import Counter, defaultdict
from fractions import Fraction
import json

import numpy as np

from ....unison_reply.front import _contacts
from ..refinement import read
from . import fresh


SITES = (0, 4, 8, 11, 12, 16)
SEED = 202612925
WRITE = 8


def reference(info, tape, signs):
    """Prove independence of entering loads, then count the fair local paths."""
    words = read.words(info).astype(int)
    start = WRITE - 1
    np.testing.assert_array_equal(words[start, SITES, 0] // 27, 1)
    np.testing.assert_array_equal(words[start, SITES, -1] // 3 % 3, 1)
    if np.isin(words[:WRITE, SITES], [22, 58]).any():
        raise ValueError("strict memory at the selected cut")

    lab = tape["lab"][start]
    # Ancestors propagate only along actual consecutive visits at a home.
    # The fixed contact order is determined before the fresh offers.
    ancestors = [set() for _ in info["faces"]]
    contacts, inputs = [], {}
    for a, b in _contacts(lab):
        local_a, local_b = a in SITES, b in SITES
        if local_a != local_b:
            outside, inside = (b, a) if local_a else (a, b)
            if ancestors[outside]:
                raise ValueError("an earlier regional effect could enter here")
            slot = list(lab[outside]).index(inside)
            if outside in inputs:
                raise ValueError("repeat boundary input")
            inputs[outside] = int(words[start, outside, slot] // 27)
        combined = ancestors[a] | ancestors[b]
        if local_a or local_b:
            combined.add((a, b))
            contacts.append((a, b))
        ancestors[a] = ancestors[b] = combined

    if Counter(inputs.values()) != {0: 1, 1: 5}:
        raise ValueError("expected exactly one vacancy input")
    (vacancy,) = [site for site, load in inputs.items() if load == 0]
    # Only the vacancy changes the otherwise single local contacts.
    # An exterior label records where it has not entered or has exited.
    # This is exact finite branching over the legal fair split, not another
    # full settlement or propagation of an unobserved exterior trajectory.
    distribution = {vacancy: Fraction(1)}
    for a, b in contacts:
        successors = defaultdict(Fraction)
        for site, probability in distribution.items():
            if site in (a, b):
                successors[a] += probability / 2
                successors[b] += probability / 2
            else:
                successors[site] += probability
        distribution = dict(successors)
    assert sum(distribution.values()) == 1
    closing = {str(site): distribution.get(site, Fraction()) for site in SITES}
    closing["all_single"] = sum(
        probability for site, probability in distribution.items() if site not in SITES
    )
    assert sum(closing.values()) == 1
    return dict(
        seed=SEED,
        local_write=WRITE,
        homes=list(SITES),
        contacts=contacts,
        independent_boundary_inputs=inputs,
        regional_closing={site: str(probability) for site, probability in closing.items()},
        exterior_departures={
            str(site): str(probability)
            for site, probability in distribution.items()
            if site not in SITES
        },
        observed_11={
            "visits": lab[11].tolist(),
            "words": words[start, 11].tolist(),
            "sign": int(signs[start, 11]),
        },
    )


def report():
    for key, (info, tape, signs) in fresh.load():
        if key[0] == SEED:
            return reference(info, tape, signs)
    raise ValueError("missing ordinary reference")


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
