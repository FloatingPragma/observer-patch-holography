"""Test both tag insertion times on the common five, with the isolated gain."""

import json
from pathlib import Path

import numpy as np

from . import live_echo as echo, prompt_balance, shared_relays
from ... import source

OUT = Path(__file__).with_suffix(".json")


def measure(states, i, j, stage):
    first = (i - (i > j)) % 2
    seq = [k % 2 for k in range(stage, first + 2)]
    m = echo.tag(i, j, echo.EYE, seq) / (24 * 4 ** len(seq))
    # Tag minus blank, divided by 2/3. No sender inventory condition.
    results = []
    for trial in states:
        rest = sum(trial[np.ix_(a, a)] for a in echo.ROWS[i])
        results.append(np.trace(m @ rest).real)
    return np.array(results)


def read():
    inputs = (shared_relays.OUT, echo.refs.OUT, prompt_balance.OUT)
    charts = json.loads(shared_relays.OUT.read_bytes())["charts"]
    k = json.loads(prompt_balance.OUT.read_bytes())["per_contact_scale"]
    states, (a, _) = echo.refs.model()
    after = [a @ rho @ a.conj().T for rho in states]
    p = [
        echo.refs.patch.a.mean(echo.refs.region(r, 0, 2), echo.refs.patch.a.ODD)
        for r in states[:2]
    ]
    target = (1 + 3 * np.array(p)) / 8
    rows = []
    for i, j in echo.PAIRS:
        first = (i - (i > j)) % 2
        at_zero = measure(states, i, j, 0)
        ready = measure(after if first else states, i, j, first)
        np.testing.assert_allclose(ready[:2], target, atol=1e-13, rtol=0)
        rows.append(
            dict(
                sender=i,
                receiver=j,
                first_contact_start=first,
                receive=first + 2,
                launch_zero=np.rint(1e12 * at_zero).astype(int).tolist(),
                launch_before_contact=np.rint(1e12 * ready).astype(int).tolist(),
            )
        )
    return dict(
        inputs={f.name: source.digest(f) for f in inputs},
        paths=[q["holders"] for q in charts],
        prepared=["reference", "uniform", "initial_triples_control"],
        unit=10**12,
        comparisons=rows,
        isolated_gain_1e12=round(k * 1e12),
        reciprocal_sums_1e12=np.rint(1e12 * 2 * k / target).astype(int).tolist(),
        geometric_area=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
