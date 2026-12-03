"""Check how often fixed native reservations expose fractional charge when their loaded motifs are rotated."""

import argparse
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
from math import comb
from pathlib import Path


HERE = Path(__file__).resolve().parent
FORECAST_SHA = "2fd3ac7d6e6b2e59bb1eb7dd7ad42e94bfb73a077bd3e941aed06d74231f4a4c"


def charge_at_gate(owner, rotation, edges):
    """Rotate the occupied ports and their balancing links relative to the fixed mouth."""
    lower = rotation[owner["lower_weak_port"]]
    colours = [rotation[port] for port in owner["colour_ports"]]
    balances = [0] * 12
    for colour in colours:
        assert tuple(sorted((colour, lower))) in edges
        balances[colour] += 1
        balances[lower] -= 1
    assert Counter(balances) == {-3: 1, 1: 3, 0: 8} and sum(balances) == 0
    return balances[owner["gate_port"]]


def fresh_reference(trials, probability):
    """Exact central 95% interval for the count under independent fresh orientations or charges."""
    mass = [
        comb(trials, k) * probability**k * (1 - probability) ** (trials - k)
        for k in range(trials + 1)
    ]
    assert sum(mass) == 1

    def quantile(p):
        accumulated = F(0)
        for i, value in enumerate(mass):
            accumulated += value
            if accumulated >= p:
                return i
        raise ArithmeticError("Incomplete count distribution")

    return dict(
        fractional_probability=str(probability),
        expected_count=str(trials * probability),
        central_95_count_interval=[quantile(F(1, 40)), quantile(F(39, 40))],
    )


def audit():
    prefield = (HERE / "blind-endpoint-predictions.json").read_bytes()
    assert sha256(prefield).hexdigest() == FORECAST_SHA
    forecast = json.loads(prefield)
    companion = json.loads((HERE / "archived-gate-comparison.json").read_bytes())
    registry = HERE.parents[1] / "coupled/gauge/atomic-rechart.json"
    raw_rotations = registry.read_bytes()
    rotations = [
        r["map"]
        for r in json.loads(raw_rotations)["port_maps_and_native_word_witnesses"]
    ]
    edges = {tuple(e) for e in forecast["local_icosahedron_edges"]}
    assert len({tuple(m) for m in rotations}) == 60
    for m in rotations:
        assert sorted(m) == list(range(12))
        assert {tuple(sorted((m[a], m[b]))) for a, b in edges} == edges
    identity = rotations.index(list(range(12)))
    admissions = forecast["admissions"]
    assert [(w["source"]["row"], w["receiver"]["row"]) for w in admissions] == [
        (w["source"], w["receiver"]) for w in companion["cases"]
    ]
    shared = [0] * len(rotations)
    signed = Counter()
    for w in admissions:
        a = [charge_at_gate(w["source"], m, edges) for m in rotations]
        b = [charge_at_gate(w["receiver"], m, edges) for m in rotations]
        assert Counter(a) == Counter(b) == {-3: 5, 0: 40, 1: 15}
        assert a[identity] - b[identity] == w["predicted_receiver_change_thirds"]
        for i in range(len(rotations)):
            shared[i] += (a[i] - b[i]) % 3 != 0
        # The enrolled reversible exchange transfers a minus b to the receiving owner.
        for qa in a:
            signed.update(qa - qb for qb in b)
    n = len(admissions)
    p = F(sum(v for k, v in signed.items() if k % 3), sum(signed.values()))
    assert p == F(3, 8)
    # The earlier sharp cohort instead takes two independent site basis readings from five levels.
    q = [1, 1, 1, 0, -3]
    p_original = F(sum((a - b) % 3 != 0 for a in q for b in q), 25)
    return dict(
        run=forecast["run"],
        native_manifest_sha256=forecast["native_manifest_sha256"],
        forecast_sha256=FORECAST_SHA,
        rotation_register_sha256=sha256(raw_rotations).hexdigest(),
        disjoint_bookings=n,
        observed_balanced_fractional=shared[identity],
        orientation_pairs_per_booking=len(rotations) ** 2,
        signed_receiver_counts_thirds=dict(sorted(signed.items())),
        rotated_balanced_reference=fresh_reference(n, p),
        common_rotation_histogram=dict(sorted(Counter(shared).items())),
        original_archive_fractional=companion["fractional"],
        original_fresh_charge_reference=fresh_reference(n, p_original),
        scope="Retrospective specificity control: physical launch orientations vary relative to fixed mouths and keep every port balanced. The count intervals describe simulated reference protocols with independent rotations or independent site charge draws. The actual two receipts have fixed seeds and different preparations.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    r = audit()
    record = HERE / "booking-rotation-control.json"
    content = json.dumps(r, indent=2) + "\n"
    if args.verify:
        assert record.read_text() == content
    else:
        record.write_text(content)
    print(
        r["rotated_balanced_reference"],
        r["original_fresh_charge_reference"],
        r["common_rotation_histogram"],
    )
