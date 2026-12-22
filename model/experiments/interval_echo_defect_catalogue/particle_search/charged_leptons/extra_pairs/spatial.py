"""Place the unique opposite defect relative to a marked charge and its spin receiver."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from .measure import (
    HERE,
    SHOTS,
    SOURCE,
    binomial,
    car,
    draw,
    outward,
    ratio_bounds,
    sampled_bounds,
    spectrum,
    windows,
)


def distance(x, y):
    return min((x - y) % 8, (y - x) % 8)


def parked_source(stock, bank, g):
    pump = car.field(4, 4, 0, int(bank["sign"] < 0), bank["sign"] > 0) @ g["vector"]
    filtered = np.zeros_like(pump)
    error = 0.0
    for row in bank["complete_dark_and_bright_lines"]:
        if row["exact_spin_selection_excludes_source"]:
            continue
        for k in row["momenta"]:
            block = spectrum(*stock, k)
            assert block.count(bank["upper_window_cut"]) == 1
            level = block.low[0]
            v = level["vector"]
            filtered += v * np.vdot(v, pump)
            error += 3 * level["error"] + g["error"] + 1e-12
    return filtered, error


def record(stock, sign, wave, wave_error, pg, pg_error, mode, rng):
    host = sum(stock) == 8
    words = np.asarray(car.stock(*stock)[0])
    up = (words[:, None] >> np.arange(8)) & 1
    down = (words[:, None] >> (8 + np.arange(8))) & 1
    charge = up + down - 1
    spin = up[:, 3] - down[:, 3]
    gate = (charge[:, 4] == sign) & (spin != 0)
    selected = gate & (np.sum(charge == -sign, axis=1) == 1)
    assert np.all(np.sum(charge[selected] == sign, axis=1) == (1 if host else 2))
    w = abs(wave) ** 2
    terminal, admission, chosen = (
        float(w.sum()),
        float(w[gate].sum()),
        float(w[selected].sum()),
    )
    eps = (2 * np.sqrt(terminal) + wave_error) * wave_error + 1e-10
    scale = pg if host else pg / 2

    def raw(value):
        error = scale * eps + pg_error * (value + eps) + 1e-12
        return outward(scale * value - error, scale * value + error, 9)

    # Each key retains the physical position of the other like sign and the
    # unique opposite sign. The two columns keep the aligned Z/Z spin record.
    cells = {}
    sites = range(8)
    for i in np.flatnonzero(selected):
        x = int(np.flatnonzero(charge[i] == -sign).item())
        y = (
            None
            if host
            else int(np.flatnonzero((charge[i] == sign) & (np.arange(8) != 4)).item())
        )
        aligned = 0 if host else spin[i]
        cells.setdefault((x, y), np.zeros(2))
        cells[x, y] += w[i] * np.array([1 + aligned, 1 - aligned]) / 2
    cells = dict(sorted(cells.items()))
    unfiltered = mode == "all_pump_energies"
    early = [
        1 - pg,
        0.0 if host else 3 * pg / 4,
        0.0 if host or unfiltered else pg / 4 - scale * terminal,
        scale * (terminal - admission),
        scale * (admission - chosen),
    ]
    counts = draw([*early, *(scale * np.asarray(list(cells.values())).ravel())], rng)
    matched_counts = counts[len(early) :].reshape(-1, 2)
    positions = ["observed", "uniform_free_sites"]
    if not host:
        positions.append("fixed_distance_to_other_like_sign")
    laws = {rule: np.zeros(4) for rule in positions}
    hist = {rule: np.zeros((4, 2), dtype=int) for rule in positions}
    source_counts = []
    for ((x, y), spin_weights), spins in zip(
        cells.items(), matched_counts, strict=True
    ):
        eligible = [s for s in sites if s not in (3, 4, y)]
        alternatives = {"observed": [x], "uniform_free_sites": eligible}
        if not host:
            alternatives[positions[-1]] = [
                s for s in eligible if distance(s, y) == distance(x, y)
            ]
        source_counts.append(dict(opposite=x, other_like=y, spin_counts=spins.tolist()))
        for rule, choices in alternatives.items():
            assert x in choices and len(choices) > 0
            distances = [distance(s, 4) for s in choices]
            kernel = np.bincount(distances, minlength=5)[1:] / len(choices)
            laws[rule] += np.sum(spin_weights) * kernel
            for index, n in enumerate(spins):
                hist[rule][:, index] += rng.multinomial(n, kernel)
    arms = {}
    for rule in positions:
        np.testing.assert_array_equal(
            hist[rule].sum(axis=0), matched_counts.sum(axis=0)
        )
        weights = laws[rule]
        assert abs(np.sum(weights) - chosen) < 1e-12
        boxes = [ratio_bounds(float(weight), chosen, eps) for weight in weights]
        counts_by_distance = hist[rule].sum(axis=1)
        sample = binomial(int(counts_by_distance[0]), int(counts_by_distance.sum()))
        arms[rule] = dict(
            distance_probabilities=boxes,
            adjacent_per_start=raw(weights[0]),
            distance_spin_counts=hist[rule].tolist(),
            sampled_adjacent_given_selected=sampled_bounds(*sample, boxes[0]),
        )
    assert arms["observed"]["distance_probabilities"][0][0] > max(
        arms[rule]["distance_probabilities"][0][1] for rule in positions[1:]
    )
    return dict(
        eligible_per_start=raw(chosen),
        eligible_given_local_gate=ratio_bounds(chosen, admission, eps),
        early_counts=counts[: len(early)].tolist(),
        retained_location_and_spin_counts=source_counts,
        placements=arms,
    )


def run():
    source = json.loads(SOURCE.read_bytes())
    g = spectrum(4, 4, 4).low[0]
    _, where = car.stock(4, 4)
    neel = sum(1 << (x + 8 * (x % 2)) for x in range(8))
    pg = float(abs(g["vector"][where[neel]]) ** 2)
    pg_error = 3 * g["error"] + 1e-12
    rng = np.random.default_rng(83415149)
    records = {}
    for bank in source["signed_branches"]:
        sign = bank["sign"]
        stock = (5, 4) if sign == 1 else (4, 3)
        low, every = windows(stock, bank, g["vector"], g["error"])
        parked = parked_source(stock, bank, g)
        records[str(sign)] = {
            label: record(chart, sign, wave, error, pg, pg_error, label, rng)
            for label, chart, (wave, error) in (
                ("energy_pass_wait_149", stock, low),
                ("all_pump_energies", stock, every),
                ("energy_pass_parked", stock, parked),
                ("unpumped_neutral_host", (4, 4), (g["vector"], g["error"])),
            )
        }
    return dict(
        source_sha256={
            p.name: sha256(p.read_bytes()).hexdigest()
            for p in (SOURCE, Path(__file__).with_name("measure.py"))
        },
        original_starts_per_preparation=SHOTS,
        receiver_sites={"signed_charge": 4, "single_spin": 3},
        early_bin_order=[
            "ground_refused",
            "pump_refused",
            "window_refused",
            "local_gate_refused",
            "gate_admitted_without_exactly_one_extra_pair",
        ],
        distance_order=[1, 2, 3, 4],
        spin_column_order=["reference_agrees", "reference_disagrees"],
        sign_banks=records,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    output = run()
    destination = HERE / "spatial.json"
    if options.write:
        destination.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")
    else:
        assert json.loads(destination.read_bytes()) == output
        print(
            "Replayed the spatial census and matched spectator controls for both signs."
        )
