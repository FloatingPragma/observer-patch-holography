"""Measured order paths for the independent-clock bearing obstruction."""

import argparse
import itertools
import json
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

from ....receivers import stream
from .. import control, read

HERE = Path(__file__).resolve().parent
OUT = HERE / "result.json"
C, B, M, P = 0, 4, 5, 6
K, L = 3728, 3726


def paths(distance, stops):
    """Each path leg is a separately checked threshold. All counts are local."""
    used = {}

    def edge(i, j, t, u, causal):
        assert i != j and 0 <= t <= stops[i] and 0 <= u <= stops[j]
        assert u - t == distance[i, j] - int(not causal)
        used[i] = max(used.get(i, 0), t)
        used[j] = max(used.get(j, 0), u)

    def path(t, indices):
        for a, b in itertools.pairwise(indices):
            edge(a, b, t, t + distance[a, b], True)
            t += distance[a, b]
        return t

    for first, second in ((C, P), (P, C)):
        edge(first, second, 0, K, False)
        edge(second, first, K, 2 * K, False)
    for a in [1, 2, 3]:
        # C and A are incomparable at index zero. Only the C-to-A inequality is used.
        edge(a, C, 0, 0, False)
        edge(a, C, 2 * K - 1, 2 * K, True)
        assert path(3, [a, M, a]) == 2 * K - 1
        assert path(0, [P, B, M, a]) == K
        assert path(K, [a, M, B, P]) == 2 * K
        assert path(0, [C, a] * K + [C]) == 2 * K
    assert path(0, [P, B] * K + [P]) == 2 * K
    assert path(0, [P, B] + [M, B] * (K - 1) + [P]) == 2 * K
    return [int(used[i]) for i in range(7)]


def rational():
    assert 2 * K - 1 == 3 + 2 * L
    # Gamma = -1/sqrt(5), mean unit ray length k.
    assert F(4472, 10000) ** 2 < F(1, 5) < F(45, 100) ** 2
    p = F(188, 1000)
    assert (1 - 2 * F(4472, 10000)) / 3 < p**2
    cap = F(1001, 1000)
    assert F(K, K - 1) < cap
    # d <= D+p, d > r+s. Expand the two squared bounds on D.
    m = F(11, 10)
    assert m * cap > 2 * p
    upper = (m * cap**2 - p**2) / (m * cap - 2 * p)
    lower = F(982, 1000) * 3 * K / (2 * K - 1)
    assert upper < F(1472, 1000) < lower
    return {
        "distance_unit": "range(C,B+)/3728",
        "first_three_fraction": "491/500",
        "strict_lower_if_clock_test": str(lower),
        "angular_upper": str(upper),
        "necessary_first_three_ratio_below": str(upper * (2 * K - 1) / (3 * K)),
    }


def alternate():
    """Give each receiver its own slope, offset and curvature on the parent control."""
    changed = control.control()
    assert changed["control_only"] == [[0, 6, 3729, 3728]]
    assert changed["min_window_clearance_above"] == "3/1000"
    t = 13952
    # eta_i(n)= n + (i-3)/10000 + i*n/1e8 - j*(i+1)*n^2/1e13, j=0 or 1.
    bound = F(3, 10**4) + F(6 * t, 10**8) + F(7 * t * t, 10**13)
    assert 2 * bound < F(3, 1000)
    assert 1 - F(7 * (2 * t + 1), 10**13) > 0
    return {
        "changed": changed["control_only"],
        "max_gap_change": str(2 * bound),
        "windows": changed["windows"],
        "affine": True,
        "concave": True,
    }


def audit():
    raw = (read.HERE / "receipt.json").read_bytes()
    record = json.loads(raw)
    assert record["check"] == read.verify(record["archive"])
    _, distance, hist = stream.inputs()
    stops = [hist[k]["productive_ticks"] for k in stream.PANEL]
    assert max(stops) == 13952
    return {
        "manifest_sha256": record["archive"]["manifest_sha256"],
        "bearing_receipt_sha256": sha256(raw).hexdigest(),
        "receivers": list(stream.PANEL),
        "stops": stops,
        "greatest_indices_used": paths(distance, stops),
        "separation": rational(),
        "changed_control": alternate(),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    text = json.dumps(audit(), indent=2) + "\n"
    if args.check:
        assert OUT.read_text() == text
        print("Order paths, rational margins and station-clock controls agree.")
    else:
        print(text, end="")
