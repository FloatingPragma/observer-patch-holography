"""Follow a marked transfer through the next attempted move in one Accord sweep."""

from itertools import product
import json
from pathlib import Path

import numpy as np

from model.executable_model import carrier
from .. import axes, runner

RECEIPT = Path(__file__).with_suffix(".json")


def panel(links, prime, sign, target):
    # Each of the five participating homes carries one of the five (1, low) labels.
    # A complementary load at the unused 13 keeps the opening balanced.
    first, other = (1, 15) if target == 6 else (6, 2)
    loads = {0: 2, first: 0, target: 2, other: 0, 4: 1 + sign, 13: 1 - sign}
    assert sum(loads.values()) == len(loads)
    state = {h: runner.sector(1, False)[2] for h in loads if h != 13}
    assert len(state) == 5
    addresses = [(0, first), (target, other), (0, 4), (0, target)]
    assert len(set(addresses)) == 4 and set(addresses) <= links
    gates = runner.gates()
    tick = {h: 0 for h in state}
    for a, b in addresses[:-1]:
        for h in (a, b):
            updated, prob = axes.mark(gates, state[h], prime if h == 4 else 0, 1)
            assert 0 < prob < 1
            state[h] = updated
            tick[h] += 1
        half, odd = divmod(loads[a] + loads[b], 2)
        # Match the moving odd choice at 0, summing no later outcomes here.
        bit = int(odd and sign == 1)
        old = loads[a]
        loads[a], loads[b] = half + bit, half + odd - bit
        assert old != loads[a]
        state[a], state[b] = state[b], state[a]
    assert loads[0] == 1 + sign and loads[target] == 1
    assert (tick[4], tick[0], tick[target]) == (1, 2, 1)

    def ready(h, axis):
        return axes.mark(gates, state[h], axis, 1)[1]

    at0 = ready(0, 0)
    peer = ready(target, 0)
    move = at0 * peer / 2
    # Resolve the next outcome without conditioning on a successful crossing.
    assert np.isclose(move * 2 + (1 - at0) + at0 * (1 - peer), 1)
    return np.array([at0, peer, move, np.mean([ready(0, u) for u in range(12)])])


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    links = {(i // 12, j // 12) for i, j in carrier.federation(0).external}
    readings = {}
    for u in range(12):
        results = [panel(links, u, s, h) for s, h in product((-1, 1), (1, 6))]
        assert np.max(np.ptp(results, axis=0)) < 1e-12
        readings[u] = results[0]
    observed = np.array(list(readings.values()))
    assert np.ptp(observed[:, 3]) < 1e-12
    assert np.ptp(observed[:, 2]) > 0.01
    assert np.allclose(observed[[0, 3]], observed[0], rtol=0, atol=1e-12)
    assert np.allclose(
        np.delete(observed, [0, 3], axis=0), observed[1], rtol=0, atol=1e-12
    )
    reset = runner.sector(1, False)[2]
    rates = [axes.mark(runner.gates(), reset, u, 1)[1] for u in range(12)]
    assert np.ptp(rates) < 1e-12
    return {
        "comparisons": 48,
        "fields": [
            "ready_at_0",
            "ready_at_peer",
            "move",
            "ready_at_0_averaged_over_last_axis",
        ],
        "same_or_opposite": np.round(observed[0], 10).tolist(),
        "other": np.round(observed[1], 10).tolist(),
        "reset_ready": round(float(rates[0]), 10),
    }


def verify():
    result = collect()
    if result != json.loads(RECEIPT.read_text()):
        raise ValueError("Accord onward comparison changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
