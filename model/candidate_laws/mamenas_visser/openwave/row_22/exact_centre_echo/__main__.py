"""Verify both signed cubic exclusions for the independent archived prefixes."""

import argparse
from decimal import Decimal
from functools import cache
import gzip
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..work_compatible_centre import __main__ as echo
from . import bounds

HERE = Path(__file__).resolve().parent
OUT = HERE / "records.json.gz"
STARTS = 2**62
SEEDS = (227201, 227207)
LINK, HOLD, RANGE = echo.LINK, echo.HOLD, echo.RANGED
OMEGA = echo.OMEGA


def geometry():
    golden = (bounds.ONE + bounds.point(5).root()) / bounds.TWO
    conjugate = bounds.ONE - golden
    clear, _ = LINK.route.archive.law.port_vectors()
    frames = tuple(
        tuple(
            tuple(
                bounds.ZERO
                if x == 0
                else bounds.point(1 if x > 0 else -1)
                * (bounds.ONE if abs(x) == 1 else value)
                for x in vector
            )
            for vector in clear
        )
        for value in (golden, conjugate)
    )
    return frames


def calibration(frames, settings, dial):
    a, b = LINK.METER_SEAM
    axis = bounds.generator(frames[1][a], frames[1][b], settings[a, b])
    norm = bounds.length(axis)
    assert (norm / bounds.point(5)).upper < 1
    normal = tuple(x / norm for x in axis)
    x = np.array([float(a.lower) for a in normal])
    np.testing.assert_allclose(
        np.outer(x, x), np.outer(dial[:, 1], dial[:, 1].conj()), atol=2e-12
    )
    return normal


def prefix_bounds(frames, row, endpoint, dial, start, axis):
    _, events = HOLD.endpoint_turns(row, endpoint, dial, start)
    keys = LINK.route.archive.law.LABELLING

    @cache
    def gate(a, b, n):
        wide = LINK.face.sim.rotation(a, b, n)
        reconstructed = tuple(
            bounds.rotation(frame[a], frame[b], n) for frame in frames
        )
        for i, stored in enumerate(reconstructed):
            values = np.array([[float(x.lower) for x in r] for r in stored])
            np.testing.assert_allclose(
                values, wide[3 * i : 3 * i + 3, 3 * i : 3 * i + 3], atol=2e-12
            )
        return reconstructed[1]

    current, exact_error = bounds.IDENTITY, Decimal(0)
    result = [tuple(x.to_grid() for x in bounds.diagonal(current, axis))]
    for i, (at, bank, mask) in enumerate(events):
        a, b = keys[bank] if bank < 30 else row["gateways"][bank - 30][1]
        count = mask.bit_count()
        if count:
            current, exact_error = bounds.advance(
                gate(a, b, count), current, exact_error
            )
        if i + 1 == len(events) or events[i + 1][0] != at:
            result.append(
                tuple(
                    x.to_grid()
                    for x in bounds.diagonal(
                        bounds.with_error(current, exact_error), axis
                    )
                )
            )
    assert len(result) == 513
    return result, str(exact_error), gate.cache_info().currsize


def exclude(moved, home):
    """Record the nearest signed residual interval to zero in each placement."""
    best = None
    for u, left in enumerate(moved):
        for v, right in enumerate(home):
            for sign, interval in zip(
                (1, -1), bounds.residuals(left[:2], right[:2]), strict=True
            ):
                lo, hi = interval
                assert lo > 0 or hi < 0, (u, v, sign, lo, hi)
                closest = max(lo, -hi)
                row = (closest, u, v, sign, interval)
                if best is None or row < best:
                    best = row
    return best


def pair_selection(moved, home):
    def diag(word):
        return np.array([panel[0][0, 0] * panel[0][1, 1] for panel in word.values()])

    product = np.outer(diag(moved), diag(home))
    p = abs(product) ** 2
    assert p[0, 0] > 0.99
    phase = np.ones_like(product)
    np.divide(product, product.conjugate(), where=p >= 0.04, out=phase)
    plus, minus = abs(phase - OMEGA), abs(phase - OMEGA.conjugate())
    a, b = np.unravel_index(
        np.where(p >= 0.04, np.minimum(plus, minus), np.inf).argmin(), p.shape
    )
    return (
        int(a),
        int(b),
        1 if plus[a, b] < minus[a, b] else -1,
        float(np.angle(phase[a, b])),
        float(p[a, b]),
    )


def sample(rng, law, enroll):
    enrolled = [counts(rng, enroll, STARTS) for _ in range(2)]
    slots = [int(n[5:].sum()) for n in enrolled]
    matched = min(slots)
    accepted = int(rng.binomial(matched, 0.5))
    observations = np.array([counts(rng, row, accepted) for row in law])
    np.testing.assert_allclose(
        observations / accepted, law, rtol=0, atol=radius(accepted)
    )
    return {
        "initial_bookings": [part.tolist() for part in enrolled],
        "unused_slots": [n - matched for n in slots],
        "total_rung_failures": matched - accepted,
        "accepted": accepted,
        "counts": observations.tolist(),
    }


def held_panel(moved, home, enrollment, axis_code):
    m, h, root, angle, readiness = pair_selection(moved, home)
    mark = moved[m][0], home[h][0]
    clear = moved[m][1], home[h][1]
    start = moved[m // 2][0], home[h // 2][0]
    end = tuple(u @ a.conj().T for u, a in zip(mark, start, strict=True))
    forward, adjoint = echo.finished(mark), echo.finished(echo.adjoints(mark))
    ad = np.arange(2)
    ready_indices = np.array(
        [np.flatnonzero(np.all(echo.RUNGS == x, axis=1))[0] for x in echo.INPUTS]
    )
    np.testing.assert_allclose(
        forward[ad, ready_indices],
        np.exp(1j * angle) * adjoint[ad, ready_indices],
        atol=echo.TOL,
    )
    protected = forward.copy()
    ordered = echo.finished(tuple(a @ b for a, b in zip(start, end, strict=True)))
    copied_first = echo.middle(start, end)
    copied_second = echo.middle(echo.adjoints(end), echo.adjoints(start))
    kept = copied_first[ad, :, ready_indices]
    np.testing.assert_allclose(
        kept, copied_second[ad, :, ready_indices].conjugate(), atol=echo.TOL
    )
    copied_phase = np.sum(kept**2) / np.sum(abs(kept) ** 2)
    ordinary_clear, reverse_clear = (
        echo.finished(clear),
        echo.finished(echo.adjoints(clear)),
    )
    modes = {
        "forward": echo.lamps(forward, adjoint, echo.ANALYZERS),
        "protected": echo.lamps(protected, adjoint, echo.ANALYZERS),
        "same_drive": echo.lamps(forward, protected, echo.ANALYZERS),
        "clear": echo.lamps(ordinary_clear, reverse_clear, echo.ANALYZERS),
        "half_order": echo.lamps(forward, ordered, echo.ANALYZERS),
        "installed_target": echo.lamps(OMEGA**root * adjoint, adjoint, echo.ANALYZERS),
    }
    return {
        "moved_stop": m,
        "home_stop": h,
        "root_sign": root,
        "common_phase": angle,
        "all_zero_debit_weight": readiness,
        "copied_prediction": [float(copied_phase.real), float(copied_phase.imag)],
        "ready_indices": ready_indices.tolist(),
        "rotation_bytes": [moved[m][2], home[h][2]],
        "stations": [
            sampled_panel(
                np.random.default_rng([seed, axis_code]),
                modes,
                copied_first,
                copied_second,
                enrollment,
            )
            for seed in SEEDS
        ],
    }


def sampled_panel(rng, modes, copied_first, copied_second, enrollment):
    return {
        "final": {k: sample(rng, v, enrollment) for k, v in modes.items()},
        "midpoint_copied": sample(
            rng, echo.lamps(copied_first, copied_second, (1, -1j)), enrollment
        ),
    }


def run():
    setting, settings, frames, _, _ = LINK.route.booking_records()
    dial, _, gateway, meter, preparation = LINK.clock_and_bookings(setting, settings)
    _, _, admission = LINK.enrolled_link(preparation)
    pair = LINK.booking(
        np.outer(LINK.I3[0], LINK.I3[1]), (0, 1), -1, preparation[-1]
    ) / np.sqrt(admission)
    echo.WORK.transport.verify_herald(pair[..., None], gateway, meter)
    _, home, near, far, start, booking = RANGE.enrolled_graph(setting)
    RANGE.certify_move((near[1], far[1]))
    archive = LINK.route.archive.RECEIPT
    owners = {
        int(row["owner"]): row
        for row in json.loads(gzip.decompress(archive.read_bytes()))["excerpts"]
    }
    coordinates = geometry()
    axis = calibration(coordinates, settings, dial)
    certified = {}
    numeric = {}
    for key, (owner, port) in (("2", near), ("3", far), ("home", home)):
        row = owners[owner]
        saved, error, distinct = prefix_bounds(
            coordinates, row, port, dial, start, axis
        )
        numeric[key] = echo.all_words(row, port, dial, start)
        for i, (re, im, middle) in enumerate(saved):
            z = complex(sum(re) / (2 * bounds.GRID), sum(im) / (2 * bounds.GRID))
            np.testing.assert_allclose(
                [z, sum(middle) / (2 * bounds.GRID)],
                [numeric[key][i][0][0, 0], numeric[key][i][0][1, 1]],
                atol=2e-11,
            )
        certified[key] = {
            "owner_port": [owner, port],
            "enclosures": saved,
            "max_operator_error": error,
            "distinct_gate_checks": distinct,
        }
    records = {}
    for i, key in enumerate(("2", "3")):
        closest = exclude(certified[key]["enclosures"], certified["home"]["enclosures"])
        enrollment = HOLD.prefix(
            setting, settings, frames, dial, 1 if i == 0 else 1 - 0.5**RANGE.CAP
        )
        records[key] = {
            "tightest_residual_grid_interval": closest,
            **held_panel(numeric[key], numeric["home"], enrollment, i),
        }
    return {
        "protocol_sha256": digest(HERE / "DESIGN.md"),
        "previous_work_echo_sha256": digest(echo.OUT),
        "archive_sha256": digest(archive),
        "grid": bounds.GRID,
        "sqrt3_grid": bounds.ROOT3_GRID,
        "count_starts_per_fill": STARTS,
        "start": start,
        "booking": booking,
        "logical_rungs": echo.INPUTS.tolist(),
        "terminal_rungs": echo.RUNGS.tolist(),
        "endpoints": certified,
        "placements": records,
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    payload = (
        json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        OUT.write_bytes(gzip.compress(payload, compresslevel=9, mtime=0))
    elif gzip.decompress(OUT.read_bytes()) != payload:
        raise SystemExit("Exact centre prefix records differ from the saved receipt")
    print("Verified both signed residuals on every archived prefix pair.")


if __name__ == "__main__":
    main()
