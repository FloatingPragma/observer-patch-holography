"""Can an agreed first offer reveal ordered turns without phase labels?"""

from collections import Counter
from fractions import Fraction as F
from math import exp
import json
from pathlib import Path

import numpy as np

from . import blind
from .price import A, B, kernel, law, native, prepare, same, turn, vector


def first(sim, homes, a, b, choices):
    """Probability that the first question touching the set is the requested load offer."""
    edge = sum(bool(homes.intersection(pair)) for pair in sim.mesh.pair)
    face = sum(bool(homes.intersection(f)) for f in sim.face_homes)
    assert (a, b) in map(tuple, sim.mesh.pair) and {a, b} <= homes
    pl, pf, pr = [F(str(x)) for x in law.OFFER_WEIGHTS]
    assert pl + pf + pr == 1
    return (pl * choices / 60) / ((pl + pr) * edge / 30 + pf * face / 12)


def short(sim):
    stats = {}
    # Third contact at 1 is the first at 2. The prefix does not condition on 3.
    prefix = first(sim, {0, 1, 2}, 0, 1, 1) ** 2 * first(sim, {1, 2}, 1, 2, 1)
    # The fourth contact must now also be 3's first ever.
    word = (
        first(sim, {0, 1, 2, 3}, 0, 1, 1) ** 2
        * first(sim, {1, 2, 3}, 1, 2, 1)
        * first(sim, {2, 3}, 2, 3, 1)
    )
    for joint, name in ((True, "joint"), (False, "split")):
        p, _ = blind.certify(joint)
        stats[name] = dict(
            prefix=float(prefix) * p["prefix"],
            ready=p["ready"],
            move_given_prefix=float(word / prefix) * p["transfer"],
            word_and_move=float(word) * p["prefix"] * p["transfer"],
        )
    assert abs(stats["joint"]["prefix"] - stats["split"]["prefix"]) < 1e-17
    assert stats["joint"]["word_and_move"] < stats["split"]["word_and_move"]
    return dict(offer_prefix=str(prefix), offer_word=str(word), **stats)


def arm(sim, path, cache, chance):
    # Obtain bills and native maps by the independent implementation in price.
    # Use only the maps strictly before the last comparison.
    bills, h, p, ports, _ = native(sim, path, cache)
    v = vector(law.basis(0)[:, 0])
    b = v @ cache[()]
    for i in range(2, len(path)):
        b = b @ cache[path[:i]]
    ready = np.exp(-law.BETA * (h[-1] / 2 - law.SCORES))
    native_reading = np.diag(b.reshape(5, 5)).real @ ready
    assert (path[-2:], h[-1], p[-1]) == ((13, 18), 26, 38)
    # The last crossing is strict for both lottery choices. The native
    # bill of -2 half units at this step was checked in price.native.
    assert bills[-1] == -2
    result = {}
    for model, levels in (
        ("native", [0] * 5),
        ("central_blind", law.GROUP == 3),
        ("score_blind", law.GROUP),
    ):
        keep = np.equal.outer(levels, levels)
        a = v.reshape(5, 5) * kernel(38, 38) * keep
        for q, r, port in zip(h[:-1], p[:-1], ports[:-1], strict=True):
            u = turn(port, 1)
            a = (u @ (a * kernel(q, r)) @ u.conj().T) * keep
        y = float(np.diag(a).real @ ready)
        if model != "score_blind":
            assert abs(y - native_reading) < 2e-12
        approved = y * exp(-law.BETA * (p[-1] / 2 - law.GAMMA))
        result[model] = dict(
            ready=y, strict_given_offer=approved, first_strict=float(chance) * approved
        )
    return result, (bills, h, p, Counter(ports))


def collect():
    if not __debug__:
        raise RuntimeError("Run without -O")
    sim = prepare(law.graph(), 1)
    chance = first(sim, {13, 18}, 13, 18, 2)
    assert chance == F(13, 125)
    maps = {}
    a, sa = arm(sim, A, maps, chance)
    b, sb = arm(sim, B, maps, chance)
    assert sa == sb
    diff = {k: b[k]["first_strict"] - a[k]["first_strict"] for k in a}
    assert 0 < diff["score_blind"] < diff["native"] / 80
    return dict(offer=str(chance), A=a, B=b, difference=diff, ordinary=short(sim))


def verify():
    out = collect()
    assert same(out, json.loads(Path(__file__).with_suffix(".json").read_text()))
    return out


if __name__ == "__main__":
    print(verify())
