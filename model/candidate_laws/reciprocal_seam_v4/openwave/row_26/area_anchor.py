"""An exchange calibration on singles and pairs, with reserved triple tests."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
import json
from math import log
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
SITES = range(6)
PAIRS = tuple(combinations(SITES, 2))
HALVES = tuple((0, *jk) for jk in combinations(range(1, 6), 2))


def steady(p):
    """Common-basis equality probabilities in the two-visit steady family."""
    return {ij: p if sum(ij) == 5 else (1 - p) / 4 for ij in PAIRS}


def compare(before, after):
    """Changes in bits, so the exact coefficients of ln(2) stay rational."""
    delta = {ij: after[ij] - before[ij] for ij in PAIRS}

    def cut(region):
        return -sum(d for (i, j), d in delta.items() if (i in region) != (j in region))

    for i in SITES:
        assert cut((i,)) == 0
    for ij in PAIRS:
        assert cut(ij) == 2 * delta[ij]
    triples = {}
    for sites in HALVES:
        repeat = sum(delta[ij] for ij in combinations(sites, 2))
        assert cut(sites) == 2 * repeat
        triples["".join(map(str, sites))] = dict(
            repeat_change=str(repeat),
            cut_bits=str(cut(sites)),
            edge_bits=str(4 * repeat),
            excess_nats=float(4 * repeat - cut(sites)) * log(2),
        )
    return triples


def report():
    raw = {
        name: OUT.with_name(name + ".json").read_bytes()
        for name in ("three_balance", "held_pressure")
    }
    ref, held = map(json.loads, raw.values())
    assert ref["chart"]["holders"] == held["holders"]
    assert held["pair_order"] == ["".join(map(str, ij)) for ij in PAIRS]
    arms = [dict(zip(PAIRS, map(F, x["equal"]), strict=True)) for x in held["arms"]]
    first, second = (
        steady(F(ref[k]["determinant"][0])) for k in ("balanced", "nearby")
    )
    assert first == arms[1]
    return dict(
        scope="Level 4 prepared colour singlets. No physical interface areas measured.",
        chart=ref["chart"],
        sha256={k + ".json": sha256(v).hexdigest() for k, v in raw.items()},
        steady=compare(first, second),
        held=compare(arms[0], arms[2]),
        lower_residual_per_unit_transfer_nats=4 * log(2) / 21,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
