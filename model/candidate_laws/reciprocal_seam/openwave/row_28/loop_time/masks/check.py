"""Exact checks using recorded electric means and explicit detector controls."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
W = 10 * 4**202


def read_data():
    trial = (ROOT / "quantum_words/readings.json").read_bytes()
    loop = (ROOT / "operational_endpoint/record.json").read_bytes()
    assert (
        sha256(trial).hexdigest()
        == "9958ed6e409079d2bba7f084a807d314a816a1971e16e601698bd550a78ec9b8"
    )
    assert (
        sha256(loop).hexdigest()
        == "fe464e1db4a2f1855cd3f8367b7221fd4c8386e48ec7ac1568c6de76b208ed15"
    )
    events = json.loads(trial)
    device = json.loads(loop)["level202"]
    assert events["manifests"] == device["manifests"]
    assert 1597151118 in device["owners"][1] and 1597151106 in device["owners"][0]
    parts = device["owners"][0], device["owners"][2]
    assert 1597151118 in parts[1] and 1597151106 in parts[0]
    assert all(len(r) == 6 for r in parts) and not set.intersection(*map(set, parts))
    return events, device


def differences(events, device):
    # A right wind, read back on the right and held out on the left.
    matched = {z["left"]: list(map(F, z["returns"])) for z in device["records"]}
    data = events["records"]
    a, b, c = (data["order"].index(i) for i in ([0, 0], [0, 1], [0, -1]))
    records = data["signed_circulations_in_billionths"]
    assert len(records) == 9
    diff = []
    for n, panel in enumerate(records):
        cross = 3 * (matched[1][n] - matched[-1][n]) / 4
        own = 3 * matched[0][n]
        assert panel[a] == [0, 0]
        assert panel[b] == [round(10**9 * x) for x in (cross, own)]
        assert panel[c] == [-x for x in panel[b]]
        diff.append([cross, own])
    return diff


def excess(u, gap):
    # Symbolic variance cancellation in Masks.lean checked with a common offset here.
    def variance(v):
        return (1 - u) * v + u * (v + gap**2) - (u * gap) ** 2

    result = u * (1 - u) * gap**2
    assert all(variance(v) - v == result for v in [0, 7, F(3, 2)])
    return result


def mask(u):
    # Right weighting u with unit dark reference on the disjoint left loop.
    def response(a, b):
        return a * a + b * b - (a + b) ** 2 / W

    minus, plus = response(u, -1), response(u, 1)
    mean = W * (minus - plus) / 4
    assert mean == u
    J = response(u, 0)
    noise = excess(u, 18) / 18**2
    assert J + noise == mean * (1 - mean / W)
    assert (J == mean * (1 - mean / W)) == (u in (0, 1))
    return str(noise)


def run():
    events, device = read_data()
    diff = differences(events, device)
    left, right = diff[1][0], diff[0][1]
    assert (right, left) == (18, -F(8, 15)) and diff[0][0] == 0
    duty = [F(0), F(1, 2), F(1, 7), F(1)]
    assert 6 * W % 7 != 0
    # With a unit half-mask on one loop and a full mask on another,
    # summing their two participation areas exceeds that of the union.
    separate = F(1) + 1
    joint = (F(1, 2) + 1) ** 2 / (F(1, 4) + 1)
    assert separate - joint == F(1, 5)
    return dict(
        release=events["release"],
        manifests=events["manifests"],
        right_launch=str(right),
        left_first=str(left),
        controlled_predictions=[
            dict(
                duty=str(p),
                right_excess=str(excess(p, right)),
                left_excess=str(excess(p, left)),
                missing_term=mask(p),
            )
            for p in duty
        ],
        participation_gap=str(separate - joint),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions for replay")
    print(json.dumps(run(), indent=2))
