"""Compare signed guide energies with composition of two candidate boosts."""

from hashlib import sha256
import json
from math import cos, pi
from pathlib import Path

from scipy.stats import beta

RECEIPT = Path(__file__).resolve().parents[2] / "charged-stock-guide.json"
DIGEST = "8b3826975a3541874cebcb292f336f78cdc875343f66aaafa59b6512530e2b53"


def pair_bounds(data):
    """Joint intervals on excess over the sharp-load contribution, all modes."""
    n, shots = data["ring_ports"], data["shots_per_binary_comparison"]
    tail = 0.01 / (4 * n)  # two tails, n modes and two guide lengths
    rows = {}
    for panel in data["momentum_panels"]:
        counts = panel["exchange_projector_brights_per_edge"]
        clicks, trials = sum(counts), n * shots
        assert len(counts) == n and all(0 <= x <= shots for x in counts)
        lo = n * beta.ppf(tail, clicks, trials - clicks + 1) if clicks else 0
        hi = n * beta.isf(tail, clicks + 1, trials - clicks) if clicks < trials else n
        reported = panel["pooled_edge_energy_99_joint"]
        assert max(abs(reported[i] - 16 - v) for i, v in enumerate((lo, hi))) < 1e-9
        rows[panel["j"]] = lo, clicks / shots, hi
    assert len(rows) == n and data["contrast_count_per_complete_measurement"] == 2
    # Retain uncertainty even in the central sector. Reusing its endpoints
    # independently in several differences gives conservative bounds.
    return {
        j: tuple(rows[j][k] + rows[-j][k] - 2 * rows[0][2 - k] for k in range(3))
        for j in range(n // 2)
    }


def composition(pairs, a, b):
    """Q for signed settings a and b. Entries are lower, central, upper."""
    x, y = pairs[a], pairs[b]
    plus, minus = pairs[a + b], pairs[abs(a - b)] if a != b else (0, 0, 0)
    return tuple(plus[k] + minus[k] - 2 * (x[2 - k] + y[2 - k]) for k in range(3))


def run():
    source = RECEIPT.read_bytes()
    if sha256(source).hexdigest() != DIGEST:
        raise ValueError("Charged guide input changed")
    results = []
    for trial in json.loads(source)["two_booked_guides"]:
        data = trial["observations"]
        n = data["ring_ports"]
        assert n in (18, 30)
        pairs = pair_bounds(data)
        a = n // 6
        x, held = pairs[a], pairs[2 * a]
        assert x[0] > 0
        ratio = tuple(held[k] / x[2 - k] for k in range(3))
        checks = []
        for b in (a, a - 1):
            assert pairs[b][0] > 0
            q = composition(pairs, a, b)
            # cos(a*2π/n)=1/2. The guide predicts D(a)=1 and Q=−D(b).
            predicted = -1 if b == a else -2 * (1 - cos(2 * pi * b / n))
            assert q[0] < predicted < q[2] < 0
            checks.append(dict(steps=[a, b], guide_Q=predicted, measured_Q=q))
        results.append(dict(receiver=trial["birth"]["partner_offset"], ports=n,
                            repeated_ratio=ratio, comparisons=checks))
    return results


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
