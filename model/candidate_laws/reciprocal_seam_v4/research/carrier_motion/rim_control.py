"""Intervene on the flight, holding all spatial questions fixed."""

import json
from math import log

import numpy as np

from . import bodies, registration, rim_boxes, rim_sphere

HERE = registration.HERE


def stop_rates(delayed):
    all_letters = []
    for symbol in (1, 2, 3):
        sector, order, _ = bodies.apparatus((0, 4), symbol)
        # Charge at 152 distinguishes three possibilities without
        # disclosing which positive colour. No branch is discarded.
        slot = sector.owners.index(152)
        code = np.array([{0: 0, symbol: 1, 5: -3}[w[slot]] for w in sector.words])
        visited = 4 * int(delayed)
        start = sector.evolve(visited)
        p = np.zeros(5)
        for q in (0, 1, -3):
            selected = start * (code == q)
            n = np.linalg.norm(selected)
            if n == 0:
                continue
            branch = n * sector.evolve(20 - visited, initial=selected / n)[order]
            for (j, _), amp in zip(bodies.PAIRS, branch, strict=True):
                p[j] += abs(amp) ** 2
        all_letters.append(p)
    np.testing.assert_allclose(all_letters, [all_letters[0]] * 3, atol=1e-12, rtol=0)
    return all_letters[0]


def make():
    old = json.loads((HERE / "lap_record.json").read_bytes())
    survey = json.loads((HERE / "rim_boxes.json").read_bytes())
    assert old["source"] == survey["source"]
    grid = survey["scans"]
    base = np.array(
        json.loads((HERE / "rim_positions.json").read_bytes())["panels"][0]["guide"]
    )
    arms = np.linalg.norm(base - base[0], axis=1)
    distributions = np.array([stop_rates(t) for t in (False, True)])
    np.testing.assert_allclose(distributions.sum(axis=1), 1, atol=1e-12, rtol=0)
    assert distributions.min() > 0
    # Separate pilot for the conditional charge distribution at 153.
    assert (
        abs(
            distributions[1, 4] - distributions[0, 4] - old["colour_probability_change"]
        )
        < 1e-10
    )
    # The common law is uniform over the *recorded* placement, not a
    # choice of amplitudes. Reweight after recording every permutation.
    weights = 0.2 / distributions
    y = (
        np.array(grid[1]["outside_counts_by_orientation"]).mean(axis=0)
        / grid[1]["translations_each"]
    )
    sphere = np.array([rim_sphere.fraction(0, 2, x) for x in arms])
    records = {}
    for key, channels in (("middle_box", y), ("round_flat", sphere)):
        naive = log(3) * distributions @ channels
        matched = log(3) * (distributions * weights) @ channels
        assert abs(naive[1] - naive[0]) > 0.001
        assert abs(matched[1] - matched[0]) < 1e-12
        records[key] = {
            "by_holder": channels.tolist(),
            "unmatched_nats": naive.tolist(),
            "matched_nats": matched.tolist(),
        }
    # A change of shape remains visible on the same standardized trials.
    report = rim_boxes.match(grid, base - base[0], np.full(5, 0.2))
    return {
        "scope": "2a and 2b. Compare recording charge once at 152 immediately and one sweep later. All outcomes retained. Read actual colour at sweep five. The round calculation uses uniform region questions in flat material units. Both geometries are fixed across interventions.",
        "source": old["source"],
        "input_sha256": {
            f: registration.digest(HERE / f)
            for f in ("lap_record.json", "rim_boxes.json", "rim_positions.json")
        },
        "probabilities": distributions.tolist(),
        "reweighting": weights.tolist(),
        "largest_multiplier": float(weights.max()),
        "controls": records,
        "common_slope_box": report["slope_nats_per_area"],
        "common_21_area_loss_nats": report["log_count_loss_large_to_small"],
        "common_slope_round_flat": log(3)
        * float(np.mean([rim_sphere.slope(x) for x in arms]))
        / rim_sphere.V0,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
