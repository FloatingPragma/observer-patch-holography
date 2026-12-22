"""Forward comparison on quiet. Only this test uses the declared zero-energy start."""

from math import isqrt, sqrt
import json
from pathlib import Path

import numpy as np

from ..unison.round_screen import arc_memory, bands
from . import phase, probe, receive, sky, test_roll as bounds


def exact_integrals(n):
    """Enclose the ideal 3-4-5 solution by interval integration, with no simulation."""
    unit = bounds.B
    root = isqrt(5 * unit**2 // 3)
    q = (root, root + 1)
    p = bounds._div((-2 * (root + 1), -2 * root), 3)
    _, h = bounds._spacing(3)
    for _ in range(n):
        integral = (0, 0)
        for _ in range(bounds.SPLIT):
            q, p, inc = bounds._advance(q, p, h)
            integral = bounds._add(integral, inc)
        yield np.array(integral, dtype=float) / unit


def trajectory(surface, du, waves):
    """Check all reports inductively with the fixed spatial stencil of the meter."""
    b, _, _ = probe._stencil(surface)
    if np.max(b.getnnz(axis=1)) > 7 or abs(b).sum(axis=1).max() > 4:
        raise ValueError("unsupported spatial stencil")
    n = len(waves)
    u = np.arange(n + 1) * du - np.arctan2(4, 3)
    theory = np.diff(np.arcsinh(np.tan(u)))
    boxes = np.array(list(exact_integrals(n)))
    # Includes final conversion of the enclosing integer endpoints to binary64.
    dist = np.max(abs(boxes - theory[:, None]), axis=1) + 2e-15
    launch = np.zeros_like(waves[:, :, 2])
    launch[0, probe.SOURCE] = probe.UNIT
    np.testing.assert_array_equal(launch, waves[:, :, 2])
    prev = np.zeros((len(surface.area), 2))
    now = prev + launch[0, :, None]
    worst = 0.0
    absmax = 0.0
    for row, v, err in zip(waves, theory, dist, strict=True):
        scale = max(abs(now).max(), abs(prev).max())
        if abs(v) + err >= 1:
            raise ValueError("unexpected mass")
        nxt = b @ now - prev
        nxt[:, 0] -= v**2 * now[:, 0]
        # < 32 rounded operations, coefficient norm < 4 and sum of magnitudes
        # <= 6*scale. The stated allowance exceeds 6 gamma_32 * scale.
        worst = max(
            worst, float(np.max(abs(nxt - row[:, :2])) + (2 * err + 5e-14) * scale)
        )
        absmax = max(absmax, float(scale))
        prev, now = now, row[:, :2].astype(float)
    if worst >= 0.5:
        raise ValueError("quantized analytic trajectory not certified")
    return dict(
        reports=waves.size,
        max_bin_error_upper=worst,
        max_abs_input=absmax,
        integral_error_allowance=float(max(dist)),
        predicted_elapsed=float(theory.sum()),
    )


def replay(log, tape, surface):
    """Fine record bins followed by projection into the coarser observer alphabet."""
    mean = (tape["lo"] + tape["hi"]) / 2
    split = (tape["lo"] - tape["hi"]) * np.sqrt(bands.S) / 2

    def fine(y):
        if np.max(abs(y)) >= arc_memory.RANGE:
            raise ValueError("tail in the received quiet path")
        return np.frompyfunc(lambda c: 2 * int(np.floor(c * 2**48)) + 1, 1, 1)(y)

    if np.any((fine(split) > 0) != (split > 0)):
        raise ValueError("split changed")
    system = bands.modes(surface)
    k, v, B = system
    v = v[:, : bands.N]
    unit = B @ v / np.sqrt(k[: bands.N])
    rate = tape["rate"]
    changed = []
    for raw, projection in [
        (np.column_stack((mean, rate[:, :, 0])), unit),
        (rate[:, :, 1], v),
        (np.column_stack((tape["close"], rate[:, :, 2])), unit),
    ]:
        # Exact integer arithmetic after defining the projection table using
        # the stored binary64 coefficients, rounded to a 96-bit grid.
        table = np.frompyfunc(lambda c: round(c * 2**96), 1, 1)(projection)
        actual = (fine(raw) @ table) // (1 << (49 + 96 - 12))
        changed.append(int(np.sum(np.floor((raw @ projection) * 4096) != actual)))
    return changed


def run():
    log, tape, hands, receipts, lab = receive.load("quiet")
    surface, du, active, counts, wave = receive.laboratory(log, lab)
    t, n = hands.shape
    if t != 37 or n != 1280 or not active.all():
        raise ValueError("different experiment")
    test = trajectory(surface, du, wave)
    # Upper bound on independent two-state probe and hand trace distances.
    trials = counts.size * phase.COPIES
    reads = int(np.count_nonzero(hands)) + n  # include every final private seal
    spin = sqrt(trials * (5e-9 / 2) ** 2 + reads * (3e-8 / 2) ** 2)
    panel = sky.screen(log, tape, surface)
    cutoff = arc_memory.budget()
    cutoff["payload_bits"] += (70 - cutoff["report_bits"]) * cutoff["pointers"]
    cutoff["report_bits"] = 70
    # Fine-to-coarse API. Per linear functional, ||weights||_1 <= sqrt(2562).
    # Allow an additional 1e-14 absolute evaluation error in the observer API
    # for a finite table implementing each projection.
    shift = sqrt(len(surface.edges) + len(surface.area)) * 2.0**-49 + 1e-14
    for row in panel:
        bin_cost = row["reports"] * 2 * shift * (4096 + 1)
        tv = row["wave"]["tv_upper"] + spin
        row.update(
            joint_continuous=tv,
            projection_cost=bin_cost,
            joint_finite=tv + bin_cost + cutoff["finite_reset_or_tail_upper"],
        )
    return dict(
        receipts=receipts,
        active=t,
        trials=trials,
        hand_reads_with_seals=reads,
        spin_tv=spin,
        probe=test,
        cutoff=cutoff,
        fine_width=2**-48,
        scalar_bits=70,
        coarse_width=2**-12,
        changed_by_fine_replay=replay(log, tape, surface),
        by_degree=panel,
    )


if __name__ == "__main__":
    result = run()
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )
    print(result["probe"], result["spin_tv"], result["changed_by_fine_replay"])
    print([r["joint_finite"] for r in result["by_degree"]])
