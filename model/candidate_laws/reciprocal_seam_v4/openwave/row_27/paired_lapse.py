"""Compare intervals across preparations without equating two local clock units."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import long_tags as m
from ..row_26 import rim_tide

OUT = Path(__file__).with_suffix(".json")
D = 2**29


def trial(t, d):
    assert d >= 4 and d % 2 == 0
    a = m.tag_intervals
    c = a.c
    gates = c.a.layer_matrices()
    branches = list(c.d.branches(c.d.setup(gates)[0]))
    weights = (1 - t) * c.prepare()[1] + t * c.RANKS / 26
    pair = c.a.pair(sum(w * b for w, b in zip(weights, branches, strict=True)), 0)
    first = a.v.detect(pair, 0, gates)
    power = np.linalg.matrix_power(gates[1] @ gates[0], (d - 4) // 2) @ gates[1]
    assert np.max(abs(power.conj().T @ power - np.eye(len(power)))) < 2e-6
    hit, miss, omit = [
        a.v.detect(c.a.pair(power @ seed @ power.conj().T, 0), 0, gates)
        for seed in a.first(pair, gates, True)
    ]
    for r in (first, hit + miss, omit):
        contrasts = r[:, 1] - r[:, 0]
        assert max(abs(contrasts[:-1])) < 1e-6
        assert contrasts[-1] >= 1 / 12 - 1e-6
    return dict(
        fraction=t,
        first_match=first.tolist(),
        second_after_hit=hit.tolist(),
        second_after_miss=miss.tolist(),
        second_match=(hit + miss).tolist(),
        omitting_first_test=omit.tolist(),
        receptions=[3, d + 3],
    )


def run():
    files = [m.OUT, rim_tide.OUT, m.flat_strength.finite_surplus.OUT]
    old, profile, prep = [json.loads(p.read_bytes()) for p in files]
    assert old["source"] == profile["source"] == prep["source"]
    sample = profile["synthetic"]
    u = F(str(sample["GM_over_R"]))
    assert F(9734, 10**6) < u < F(9735, 10**6) and sample["power"] == 2**18
    # Fixed nominal synthetic profile. exp(k) >= 1 + k.
    k = u / (1 - 2 * u) / 2**18
    assert 1 + k > F(D + 9, D - 9)
    assert D * k / (2 + k) - 1 > 9
    # A thinner geometry fits the no-drift upper bound at this horizon.
    assert 1 / (1 - k / 16) < F(D + 1, D - 1)
    return dict(
        source=old["source"],
        inputs={p.name: sha256(p.read_bytes()).hexdigest() for p in files},
        sends=[0, D],
        trials=[trial(t, D) for t in [0, 0.01]],
        if_eight_counts_lag_drift_per_trial=dict(
            max_relative_lapse_excess=float(F(18, D - 9))
        ),
        nominal_profile_min_symmetric_drift=float(D * k / (2 + k) - 1),
        measured_lapse=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
