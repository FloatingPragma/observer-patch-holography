"""Acquire and decode independent ordinary frequency and position records on one prism."""

import argparse
from hashlib import sha256
import json
from math import acos, pi, sin

import numpy as np

from . import acquire as source, read, refinement


SCALE = 2
DIMERS = 45 * SCALE**2
RANKS = (6, 8, 10, 12)
RAW = source.HERE / "prism_counts.npz"
RECEIPT = source.HERE / "prism_lines.json"
PROTOCOL = source.HERE / "PRISM_READOUT.md"


def arms():
    return tuple(
        source.Panel(
            DIMERS, arm, 1 - 0.5 / SCALE, coefficient * source.verify.UNLIKE_COST, RANKS
        )
        for arm, coefficient in ((source.MASS, 1), (source.CONTROL, 0.75))
    )


def acquire():
    _, ports, degrees = refinement.prism(DIMERS)
    bank = {
        "ruler": source.ruler_rows(
            ports, degrees, np.random.default_rng(source.SEED + 9876)
        )
    }
    for panel in arms():
        bank.update(
            {
                f"{panel.key}_{key}": value
                for key, value in source.panel_records(degrees, panel).items()
            }
        )
    return bank


def spatial(counts, stride, parity):
    signed = source.product_mean(counts)
    rows = np.arange(DIMERS)
    stagger = np.where(rows % 2, -1, 1)
    frame = signed.reshape(DIMERS, 2, -1) * stagger[:, None, None]
    frame = frame * stagger[source.sender_columns(DIMERS) // 2]
    sites = rows[stride:-stride]
    sites = sites[sites % 2 == parity]
    present = frame[sites]
    neighbours = (frame[sites - stride] + frame[sites + stride]) / 2
    norm = float(np.sum(present**2))
    assert norm > 1e-4
    error = read.confidence(source.REPEATS) + source.FILTER_ERROR + source.OFF_TARGET
    ratio = float(np.sum(present * neighbours)) / norm
    spread = 2 * error * np.sum(abs(present)) / norm + read.ROUNDING
    assert ratio + spread > -1 and ratio - spread < 1
    return read.Span(
        acos(min(1, ratio + spread)) / stride, acos(max(-1, ratio - spread)) / stride
    )


def read_line(bank, panel, index, tag, period):
    theta = read.phase_read(bank[f"{panel.key}_time"][index], tag)
    phases = []
    for name, parity in (("space", 0), ("space_check", 1)):
        raw = bank[f"{panel.key}_{name}"][index]
        coarse = spatial(raw, 1, parity)
        assert coarse.hi < pi / 8
        resolved = spatial(raw, 8, parity)
        assert resolved.lo > 0 and coarse.intersects(resolved)
        phases.append(resolved)
    assert phases[0].intersects(phases[1])
    q = read.Span(max(v.lo for v in phases), min(v.hi for v in phases))
    return {"k": q, "omega": theta / period}, [p.scale(SCALE).bounds() for p in phases]


def prediction(angles, period, observed):
    a, b = angles
    gap = a - b
    weight = a.sine() * b.sine()
    factor = read.Span(gap.lo / sin(gap.lo), gap.hi / sin(gap.hi))
    return read.within_window(
        observed, gap, weight * factor / period.square(), period, weight
    )


def reduce(bank):
    panels = arms()
    refs = [read.clock_and_couplings(bank, p)[:3] for p in panels]
    expected_rows = 0
    for key, array in bank.items():
        assert array.shape[-1] in (2, 4) and array.min() >= 0
        scout = key.endswith("_scout")
        shots = (
            source.RULER_SHOTS
            if key == "ruler"
            else source.SCOUT_SHOTS
            if scout
            else source.REPEATS
        )
        np.testing.assert_array_equal(array.sum(axis=-1), shots)
        if not scout:
            expected_rows += array.size // array.shape[-1]
    assert expected_rows < read.FAMILY_LIMIT
    ruler = bank["ruler"][:, :, 1] / source.RULER_SHOTS
    assert len(ruler) == 2 * DIMERS - 1 and np.min(
        ruler[:, 0] - ruler[:, 1]
    ) > read.confidence(source.RULER_SHOTS)
    critical = json.loads(refinement.RECEIPT.read_bytes())
    speed = read.Span(*critical["reference_speed_independent_count_interval"])
    macro_gap = critical["reference_mass_exact"]
    prism = next(p for p in critical["panels"] if p["ruler_scale"] == SCALE)
    cases = {}
    for panel, (time, a, b) in zip(panels, refs, strict=True):
        tags = source.scout(bank[f"{panel.key}_scout"], DIMERS)
        motion = source.product_mean(bank[f"{panel.key}_handoff"])
        contrast = float(np.max(abs(motion[0])) - read.confidence(source.REPEATS))
        assert contrast > 0.01 and np.max(abs(motion[1])) < read.confidence(
            source.REPEATS
        )
        rows = []
        for i, rank in enumerate(RANKS):
            obs, spatial_banks = read_line(bank, panel, i, tags[rank - 1], time)
            own = prediction((a, b), time, obs)
            native = prediction(refs[0][1:], refs[0][0], obs)
            assert own["exact_native_test"]
            k, omega = obs["k"].scale(SCALE), obs["omega"].scale(SCALE)
            common = (
                read.Span(macro_gap, macro_gap).square() + speed.square() * k.square()
            ).root()
            residual = omega.square() - common.square()
            allowance = (
                prism["macro_mass_squared_drift_bound"]
                + prism["speed_squared_drift_bound"] * k.hi**2
                + SCALE**2 * native["finite_fourth_order_bound"]
            )
            rows.append(
                {
                    "scout_rank": rank,
                    "macro_k": k.bounds(),
                    "macro_omega": omega.bounds(),
                    "inside_long_wave_window": k.hi <= 0.5,
                    "separate_spatial_banks": spatial_banks,
                    "own_macro_forecast": [
                        SCALE * x for x in own["exact_native_frequency"]
                    ],
                    "native_macro_forecast": [
                        SCALE * x for x in native["exact_native_frequency"]
                    ],
                    "meets_native": native["exact_native_test"],
                    "uncorrected_common": omega.intersects(common),
                    "common_residual": residual.bounds(),
                    "finite_prism_allowance": allowance,
                    "meets_finite_common_bound": residual.intersects(
                        read.Span(-allowance, allowance)
                    ),
                }
            )
        cases[panel.arm] = {
            "clock": time.bounds(),
            "angles": [a.bounds(), b.bounds()],
            "motion_lower": contrast,
            "lines": rows,
        }
    return {
        "ruler_scale": SCALE,
        "dimers": DIMERS,
        "protocol_sha256": sha256(PROTOCOL.read_bytes()).hexdigest(),
        "held_sign_and_ruler_comparisons": expected_rows,
        "cases": cases,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--write", action="store_true")
    modes.add_argument("--audit-source", action="store_true")
    args = parser.parse_args()
    if args.write:
        assert not RAW.exists() and not RECEIPT.exists()
        bank = acquire()
        receipt = reduce(bank)
        with RAW.open("xb") as out:
            np.savez_compressed(out, **bank)
        with RECEIPT.open("x") as out:
            json.dump(receipt, out, indent=2, allow_nan=False)
            out.write("\n")
    elif args.audit_source:
        new = acquire()
        with np.load(RAW, allow_pickle=False) as bank:
            assert set(bank.files) == set(new)
            for key, values in new.items():
                np.testing.assert_array_equal(bank[key], values)
    else:
        with np.load(RAW, allow_pickle=False) as bank:
            source.verify.compare(json.loads(RECEIPT.read_bytes()), reduce(bank))
    for arm, case in json.loads(RECEIPT.read_bytes())["cases"].items():
        print(
            arm,
            case["motion_lower"],
            [
                (
                    r["scout_rank"],
                    r["meets_native"],
                    r["uncorrected_common"],
                    r["meets_finite_common_bound"],
                )
                for r in case["lines"]
            ],
        )


if __name__ == "__main__":
    main()
