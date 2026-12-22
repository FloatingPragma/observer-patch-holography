"""Read a calibrated spatial phase through the arriving mark's polarization."""

import argparse
import gzip
from hashlib import sha256
import json
from functools import cache
from math import log, sqrt
from pathlib import Path

import numpy as np

from ...row_11.held_daughter_order.extract import HERE as DONOR_PACKAGE, encoded
from ...row_24.current_coincidence.measure import bank
from ..recoil_interference.measure import law, recovered

HERE = Path(__file__).resolve().parent
BANK = 2**21
FAMILY = 2**16
SEEDS = (224381, 224383)
EXCERPT = "b58f6f4ab6da9b5b9137423aeab470ede9b917f6185a678987749362c6080264"
ARMS = ("retained", "location_first", "same_ray", "registered")
SIGNS = (1, -1)
PHASES = (1j, -1j)
SECTOR = (slice(0, 3), slice(3, 6))
WORDS = ((0, 0), (0, 1), (1, 0), (1, 1))
RADIUS = sqrt(2 * log(2 * FAMILY / .01) / BANK)
TOLERANCE = 2e-12


@cache
def book(edge):
    zero, marked = law.seam_kraus(edge, sqrt(2))
    return zero[:3, :3].real, marked[3:, 3:].real


def frame(mark, turn):
    second = turn @ mark
    perpendicular = second - (mark @ second) * mark
    weight = float(np.vdot(perpendicular, perpendicular).real)
    normal = perpendicular / sqrt(weight)
    outside = np.cross(mark, normal)
    return second, np.stack(((mark + 1j * normal) / sqrt(2),
                             (mark - 1j * normal) / sqrt(2), outside), axis=1), weight


def terminal(wave, turns, analyzer):
    """Four terminal sector words and three resolved analyzer clicks or no mark."""
    clear, marked = turns
    counts = np.zeros((4, 4))
    for i, (a, b) in enumerate(WORDS):
        local = wave[SECTOR[a], SECTOR[b]]
        if a == b:
            counts[i, 3] = np.vdot(local, local).real
        elif a:
            live = marked @ local @ clear.T
            counts[i, :3] = (abs(analyzer.conj().T @ live)**2).sum(axis=1)
        else:
            live = clear @ local @ marked.T
            counts[i, :3] = (abs(live @ analyzer.conj())**2).sum(axis=0)
    return counts


def outcome_law(u, v, host, phase, turns, analyzer, arm):
    """Prior record (unread,left,right), cross sign (+,-,absent), word, click."""
    left = np.zeros((6, 6), dtype=complex)
    right = np.zeros_like(left)
    left[3:, :3] = np.outer(u, host) / sqrt(2)
    right[:3, 3:] = phase * np.outer(host, u if arm == "same_ray" else v) / sqrt(2)
    branches = ((1, left), (2, right)) if arm == "location_first" else ((0, left + right),)
    table = np.zeros((3, 3, 4, 4))
    for record, wave in branches:
        if arm == "registered":
            table[record, 2] = terminal(wave, turns, analyzer)
        else:
            for i, s in enumerate(SIGNS):
                table[record, i] = terminal((wave + s * wave.T) / 2, turns, analyzer)
    return table


def read_y(table):
    """Apply the public sign to the click; sum over every preparation and site record."""
    plus = table[..., 0].sum(axis=(0, 2))
    minus = table[..., 1].sum(axis=(0, 2))
    return float((plus - minus) @ np.array([1, -1, 1]))


def position(table):
    return table.sum(axis=(0, 1, 3))


def compare_arms(u, v, host, turns, analyzer, weight):
    laws = {}
    for arm in ARMS:
        laws[arm] = [outcome_law(u, v, host, phase, turns, analyzer, arm) for phase in PHASES]
        a, b = laws[arm]
        for table, sign in zip((a, b), SIGNS, strict=True):
            np.testing.assert_allclose(table.sum(), 1, atol=TOLERANCE, rtol=0)
            np.testing.assert_allclose(position(table), [0, .5, .5, 0], atol=TOLERANCE, rtol=0)
            forecast = sign * sqrt(weight) if arm == "retained" else 0.
            np.testing.assert_allclose(read_y(table), forecast, atol=TOLERANCE, rtol=0)
        # Sum the polarization bins. Prior record, signed comparator and terminal word all agree.
        np.testing.assert_allclose(a.sum(axis=-1), b.sum(axis=-1), atol=TOLERANCE, rtol=0)
    return laws


def calibration(rng, weight, analyzer, turns):
    turned_analyzer = turns[1] @ analyzer
    # Independent detector standards travel through the same turn and analyzer.
    plus_reference, minus_reference = turned_analyzer[:, 0], turned_analyzer[:, 1]
    return {
        "ray_perpendicular": bank(rng, [1-weight, weight], BANK).tolist(),
        "phase_plate_X": [bank(rng, [.5, .5], BANK).tolist() for _ in PHASES],
        "phase_plate_Y": [bank(rng, [1., 0.], BANK).tolist(), bank(rng, [0., 1.], BANK).tolist()],
        "circular_click_standards": [
            bank(rng, abs(turned_analyzer.conj().T @ ray)**2, BANK).tolist()
            for ray in (plus_reference, minus_reference)
        ],
    }


def analyze(stations):
    summary = dict(donors=len(stations), resolved_opposite_in_both=0,
                   minimum_paired_contrast_lower_99=1., largest_position_difference=0.,
                   largest_control_y_difference=0., largest_forecast_residual=0.)
    for donor in stations:
        resolved = True
        for cal, arms in zip(donor["calibration"], donor["counts"], strict=True):
            estimate = cal["ray_perpendicular"][1] / BANK
            weight_radius = RADIUS / 2
            lower = sqrt(max(0., estimate - weight_radius))
            upper = sqrt(min(1., estimate + weight_radius))
            phase_reader = [(a-b) / BANK for a, b in cal["phase_plate_Y"]]
            assert cal["circular_click_standards"] == [[BANK, 0, 0], [0, BANK, 0]]
            assert phase_reader == [1., -1.]
            assert all(abs(a-b) / BANK <= RADIUS for a, b in cal["phase_plate_X"])
            for arm, counts in arms.items():
                a, b = np.asarray(counts) / BANK
                ya, yb = read_y(a), read_y(b)
                difference = max(abs(position(a) - position(b)))
                assert difference <= RADIUS + TOLERANCE
                summary["largest_position_difference"] = max(summary["largest_position_difference"], difference)
                if arm == "retained":
                    for value in (ya, -yb):
                        assert lower * (1 - RADIUS) - RADIUS <= value <= upper + RADIUS
                    residual = max(abs(ya - sqrt(estimate)), abs(-yb - sqrt(estimate)))
                    summary["largest_forecast_residual"] = max(summary["largest_forecast_residual"], residual)
                    certified = min(ya, -yb) - RADIUS
                    resolved &= certified > 0
                    summary["minimum_paired_contrast_lower_99"] = min(
                        summary["minimum_paired_contrast_lower_99"], certified)
                else:
                    assert max(abs(ya), abs(yb)) <= RADIUS
                    summary["largest_control_y_difference"] = max(
                        summary["largest_control_y_difference"], abs(ya-yb))
        summary["resolved_opposite_in_both"] += resolved
    return {key: round(value, 12) if not isinstance(value, int) else value
            for key, value in summary.items()}


def run():
    excerpts = gzip.decompress((DONOR_PACKAGE / "sources.json.gz").read_bytes())
    assert sha256(excerpts).hexdigest() == EXCERPT
    # Each station has independent calibration and experiment random streams.
    rngs = [[np.random.default_rng(key) for key in np.random.SeedSequence(seed).spawn(2)]
            for seed in SEEDS]
    donors = []
    for level, windows in json.loads(excerpts)["levels"].items():
        for window in windows:
            for donor in window["donors"]:
                port, ring, stocks = recovered(donor)
                edge = tuple(sorted(ring[:2]))
                turns = book(edge)
                mark, host = stocks[0][3:], stocks[1][:3]
                moving, axes, weight = frame(mark, turns[1])
                analyzer = turns[1] @ axes
                laws = compare_arms(mark, moving, host, turns, analyzer, weight)
                donors.append({
                    "origin": [level, donor["cell"], port], "seam": list(edge),
                    "calibration": [calibration(rng, weight, axes, turns) for rng, _ in rngs],
                    "counts": [{arm: [bank(rng, table, BANK).tolist() for table in tables]
                                for arm, tables in laws.items()} for _, rng in rngs],
                })
    assert len(donors) == 240
    assert 2 * len(donors) * (14 + len(ARMS)*len(PHASES)*5) <= FAMILY
    return {
        "archive_excerpt_sha256": EXCERPT,
        "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "original_starts_per_bank": BANK, "seeds": SEEDS,
        "signed_mean_radius_99": RADIUS, "summary": analyze(donors), "donors": donors,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    raw = encoded(result)
    dest = HERE / "records.json.gz"
    if args.write:
        with dest.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    elif gzip.decompress(dest.read_bytes()) != raw:
        raise SystemExit("Charged phase arrival records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
