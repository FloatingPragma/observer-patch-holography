"""Compare independently clocked geometry and complete commissioned work."""

import argparse
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from ....observer_atlas.smart_batch.records import counts, digest, radius
from ..proper_ball.interval import Band, root
from ..word_matched_work import __main__ as matched

HERE = Path(__file__).parent
RECEIPT = HERE / "records.json.gz"
SEEDS = (2626081, 2626089)
STARTS = 2**29
STRENGTHS = (1 / 64, 1 / 32)
GAPS = (3 / 64, 2 / 64, 1 / 64, 1 / 16)
PULSES = np.array(list(product((0, 1), repeat=3)), dtype=int)
DIAGONALS = tuple(k for k in map(tuple, PULSES) if sum(k) >= 2)


def phase_read(rng, angle):
    assert 0 <= angle < np.pi / 2
    quadrature = [np.cos(angle), np.sin(angle)]
    raw = [counts(rng, [(1 + x) / 2, (1 - x) / 2], STARTS) for x in quadrature]
    measured = float(np.arctan2(*[(v[0] - v[1]) for v in reversed(raw)]))
    # Both unit-vector components err by at most 2*radius.
    error = 4 * radius(STARTS)
    band = Band(measured - error, measured + error)
    assert band.covers(angle)
    return [v.tolist() for v in raw], band


def controller_law(bench, word, strength):
    """Keep named seam decisions and every nonempty original veto mask."""
    tests = bench.HERALD * (1 - bench.MATCH_SIGN[word])
    flags = list(range(1, 64))
    law = [
        float(np.prod([p if mask & (1 << i) else 1 - p for i, p in enumerate(tests)]))
        for mask in flags
    ]
    entrance = float(bench.ORDINARY_GATE[word])
    for e, is_matched in enumerate(bench.MATCH):
        offers = entrance / (2 * int(np.count_nonzero(bench.MATCH == is_matched)))
        plus = float((7 + bench.PAIR[word, e]) / 12)
        for sign, sign_rate in ((-1, 1 - plus), (1, plus)):
            keep = 0.5
            if is_matched:
                keep += strength * (6 * sign - 1 - bench.RHO)
            for retained, rate in ((0, 1 - keep), (1, keep)):
                flags.append([int(is_matched), e, sign, retained])
                law.append(offers * sign_rate * rate)
    assert np.isclose(sum(law), 1, atol=1e-14, rtol=0)
    reference = matched.source_law(bench, strength)
    for k, retained in enumerate((0, 1)):
        reconstructed = [
            sum(
                p
                for flag, p in zip(flags[63:], law[63:], strict=True)
                if flag[0] == group and flag[2] == sign and flag[3] == retained
            )
            for group in (1, 0)
            for sign in (-1, 1)
        ]
        np.testing.assert_allclose(
            reconstructed, reference[k][word] * len(bench.P0), atol=1e-14, rtol=0
        )
    return flags, np.array(law)


def book_fixture(rng, lengths, clock_rates, ruler_calibration):
    raw, volumes = [], []
    for rate, standard in zip(clock_rates, ruler_calibration, strict=True):
        edges = [[phase_read(rng, d * rate) for _ in range(2)] for d in lengths]
        ranges = [sum(x[1] for x in pair) / (2 * standard) for pair in edges]
        diagonals = {}
        for key in DIAGONALS:
            expected = root(
                sum(x**2 for use, x in zip(key, ranges, strict=True) if use)
            )
            distance = float(np.linalg.norm(lengths * key))
            shots, phase = phase_read(rng, distance * rate)
            hold = phase / standard
            assert max(expected.low, hold.low) <= min(expected.high, hold.high)
            diagonals[str(key)] = {"counts": shots, "range_interval": hold.pair()}
        volume = ranges[0] * ranges[1] * ranges[2]
        assert volume.covers(float(np.prod(lengths)))
        volumes.append(volume)
        raw.append(
            {
                "reciprocal_edge_counts": [
                    [pair[0] for pair in axis] for axis in edges
                ],
                "edge_ranges": [x.pair() for x in ranges],
                "diagonal_holdouts": diagonals,
                "volume": volume.pair(),
            }
        )
    return raw, volumes


def meter_words(flags, pulses, signs, reset):
    """Record work exchanges and independently track restored refresh and heat."""
    # The initial rung sits on the side that supplies work in this
    # orientation. A fired pulse exchanges the two recorded occupations.
    before = np.array([[1, 0] if sign >= 0 else [0, 1] for sign in signs])
    after = np.where(pulses[:, :, None], before[:, ::-1], before)
    debit = before[:, 0] - after[:, :, 0]
    gain = after[:, :, 1] - before[:, 1]
    exchanges = np.broadcast_to(
        np.column_stack((debit, gain)), (len(flags), len(pulses), 6)
    )
    controller = []
    for flag in flags:
        refresh = 1 + (flag.bit_count() if isinstance(flag, int) else 1 + (1 - flag[3]))
        dump = int(
            not isinstance(flag, int)
            and flag[0] == 1
            and flag[2] == 1
            and reset == ("dump_kept" if flag[3] else "dump_refused")
        )
        # Return all refresh rungs and meter the optional separate dump.
        controller.append((refresh + dump, refresh, dump))
    transfers = np.broadcast_to(
        np.array(controller)[:, None], (len(flags), len(pulses), 3)
    )
    return np.concatenate((exchanges, transfers), axis=2)


def bounded_mean(draw, values, uncertainty):
    width = float(values.max() - values.min())
    mean = float((draw * values).sum() / STARTS)
    allowance = radius(STARTS, width)
    return (mean, Band(mean - allowance, mean + allowance) * uncertainty)


def work_panel(rng, flags, law, lengths, gap_bounds, reset, actuator=True):
    steps = (lengths - 1) if actuator else np.zeros(3)
    chances = abs(steps)
    pulse_law = np.prod(np.where(PULSES, chances, 1 - chances), axis=1)
    raw = counts(rng, law[:, None] * pulse_law[None, :], STARTS)
    words = meter_words(flags, PULSES, np.sign(steps), reset)
    np.testing.assert_array_equal(words[:, :, :3], words[:, :, 3:6])
    np.testing.assert_array_equal(words[:, :, 6] - words[:, :, 7], words[:, :, 8])
    independent = [
        bounded_mean(raw, words[:, :, k], h)
        for k, h in zip((0, 1, 2, 8), gap_bounds, strict=True)
    ]
    estimate = sum(bounds for _, bounds in independent)
    expected = float(np.dot(steps, GAPS[:3]) + (law @ words[:, 0, 8]) * GAPS[3])
    assert estimate.covers(expected)
    return {
        "joint_counts": raw.tolist(),
        "meter_words": words.tolist(),
        "mean_directional_rungs_and_dump": [n for n, _ in independent],
        "expected_work": expected,
        "work": estimate.pair(),
    }, estimate


def fixture(g, strain):
    if g == "dilation":
        return np.full(3, 1 + strain)
    if g == "compensated":
        return np.array([1 + strain, 1 / (1 + strain), 1])
    assert g == "fixed"
    return np.ones(3)


def station(seed, flags, laws):
    rng = np.random.default_rng(seed)
    clock_rates = (0.53, 0.71)
    standards, ranges = zip(
        *(phase_read(rng, rate) for rate in clock_rates), strict=True
    )
    work_clock = 15
    work_reads, work_gaps = zip(
        *(phase_read(rng, work_clock * h) for h in GAPS), strict=True
    )
    work_gaps = [p / work_clock for p in work_gaps]
    panels, bounds = {}, {}
    settings = (0, *[s * a for a in STRENGTHS for s in (-1, 1)])
    for g in ("dilation", "compensated", "fixed"):
        for a in settings if g == "dilation" else settings[1:]:
            axes = fixture(g, a)
            geometry, volumes = book_fixture(rng, axes, clock_rates, ranges)
            base, energy = work_panel(rng, flags, laws[0], axes, work_gaps, "recover")
            # Repeat the exact geometry with the original selector varied,
            # holding all labelled geometric and source inputs fixed.
            more = {}
            extra = {}
            for reset, active in (
                ("dump_kept", True),
                ("dump_refused", True),
                ("actuator_off", False),
            ):
                policy = reset if active else "recover"
                more[reset], extra[reset] = work_panel(
                    rng, flags, laws[a], axes, work_gaps, policy, actuator=active
                )
            panels[f"{g}/{a:+g}"] = {"geometry": geometry, "recovered": base, **more}
            bounds[g, a] = (volumes, energy, extra)
    evaluations = {}
    for a in STRENGTHS:
        for g in ("dilation", "compensated", "fixed"):
            low, high = (bounds[g, t] for t in (-a, a))
            vdiff = [p - n for p, n in zip(high[0], low[0], strict=True)]
            wdiff = high[1] - low[1]
            controls = {k: (high[2][k] - low[2][k]).pair() for k in high[2]}
            item = {
                "volume_difference": [d.pair() for d in vdiff],
                "refund_work_difference": wdiff.pair(),
                "held_controls": controls,
            }
            if g == "dilation":
                assert all(v.low > 0 for v in vdiff)
                actual = [-wdiff / d for d in vdiff]
                ordinary = bounds[g, 0][0]
                forecast = [-sum(work_gaps[:3]) / (v * (3 + a**2)) for v in ordinary]
                assert all(
                    max(x.low, y.low) <= min(x.high, y.high)
                    for x, y in zip(actual, forecast, strict=True)
                )
                item["pressure_secant"] = [x.pair() for x in actual]
                item["calibration_forecast"] = [x.pair() for x in forecast]
            else:
                assert all(v.covers(0) for v in vdiff)
                assert wdiff.low > 0 if g == "compensated" else wdiff.covers(0)
            if g == "fixed":
                assert controls["dump_refused"][1] < 0 < controls["dump_kept"][0]
            evaluations[f"{g}/{a:g}"] = item
    return {
        "seed": seed,
        "ruler_calibration_counts": standards,
        "work_clock_counts": work_reads,
        "work_clock_gaps": [b.pair() for b in work_gaps],
        "panels": panels,
        "contrasts": evaluations,
    }


def acquire():
    bench = matched.controller.source_bench()
    center = matched.center_control(bench)
    w = center["recorded_sector_word"]
    settings = {0, *(s * a for a in STRENGTHS for s in (-1, 1))}
    flags, _ = controller_law(bench, w, 0)
    laws = {}
    for a in sorted(settings):
        labels, laws[a] = controller_law(bench, w, a)
        assert labels == flags
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "archive_center": center,
        "starts_per_bank": STARTS,
        "flag_order": flags,
        "pulse_order": PULSES.tolist(),
        "work_word_order": [
            "x_debit",
            "y_debit",
            "z_debit",
            "x_gain",
            "y_gain",
            "z_gain",
            "refresh_written",
            "refresh_refunded",
            "dumped_rungs",
        ],
        "stations": [station(seed, flags, laws) for seed in SEEDS],
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = (
        json.dumps(acquire(), separators=(",", ":"), allow_nan=False).encode() + b"\n"
    )
    if args.write:
        RECEIPT.write_bytes(gzip.compress(data, mtime=0))
    else:
        assert gzip.decompress(RECEIPT.read_bytes()) == data
    print(
        "Verified two-clock geometric strain, complete supplied work and held secants."
    )


if __name__ == "__main__":
    main()
