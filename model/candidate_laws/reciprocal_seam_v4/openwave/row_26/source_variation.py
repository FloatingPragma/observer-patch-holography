"""The second active price after two local phase tags, in the nine-holder survey."""

from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path

import numpy as np

from . import matched_sources as sources

OUT = Path(__file__).with_suffix(".json")
ONE = np.eye(27, dtype=int)
FIRST = ONE.reshape((3,) * 6).swapaxes(0, 1).reshape(27, 27)
SECOND = ONE.reshape((3,) * 6).swapaxes(1, 2).reshape(27, 27)
CYCLE = FIRST @ SECOND
BASIS = (ONE, FIRST, SECOND, FIRST @ SECOND @ FIRST, CYCLE, CYCLE.T)


def four_effect(first, last):
    """Four times the effect. Gaussian integers for fourth roots of unity."""
    phase = np.array(
        [
            first ** (a == 2) * last ** (b == 2)
            for a, _, b in product(range(3), repeat=3)
        ]
    )
    launch = (ONE + 1j * FIRST) * phase
    return launch.conj().T @ (ONE - SECOND) @ launch


def six_traces(effect):
    data = [np.trace(effect @ op) for op in BASIS]
    assert all(z == int(z.real) and abs(z) < 2**30 for z in data)
    return [int(z.real) for z in data]


def matched(first, last, change):
    """Probability of odd on the second pair at given displacement of the switch rate."""
    sym6 = sum(BASIS)
    alt6 = sym6 - 2 * sum(BASIS[1:4])
    # At fixed pairs, p_sym and p_alt fall by 2 dw/3, p_mix rises by 4 dw/3.
    # 120 times the density derivative is 10 I - 3(6 Sym) - 15(6 Alt).
    slope = 10 * ONE - 3 * sym6 - 15 * alt6
    op = four_effect(first, last)
    value = np.trace(slope @ op)
    assert value == int(value.real)
    return F(1, 3) + F(int(value.real), 480) * change


def response(alpha, beta):
    """Slope per unit switch change for a common singleton axis."""
    return 3 / 20 * (np.sin(alpha) - np.sin(beta) + np.sin(beta - alpha))


def report():
    record = json.loads(sources.OUT.read_bytes())
    plus, minus = four_effect(1j, -1j), four_effect(-1j, 1j)
    pairs = []
    for label, row in record["trials"].items():
        for region, value in zip(
            record["triple_order"], row["high_minus_low"]["switch"], strict=True
        ):
            shift = F(value) / 2
            readings = [
                [matched(a, b, d) for d in (-shift, shift)]
                for a, b in ((1j, -1j), (-1j, 1j), (1j, 1), (1j, 1j))
            ]
            pairs.append(
                dict(
                    setting=label,
                    region=region,
                    low_high=readings,
                    delta_odd=readings[0][1] - readings[0][0],
                )
            )
    return dict(
        release=record["release"],
        manifest_sha256=record["manifest_sha256"],
        paths=["HGI", "FBA"],
        stops=[3, 5],
        tag_pairs=["+i,-i", "-i,+i", "+i,1", "+i,+i"],
        trace_order=["I", "12", "23", "13", "12x23", "23x12"],
        four_plus=six_traces(plus),
        four_minus=six_traces(minus),
        trials=pairs,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), default=str, indent=2) + "\n")
