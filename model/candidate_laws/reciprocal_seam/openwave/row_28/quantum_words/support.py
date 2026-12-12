"""Common-outcome test for the terminal comparison plus sharp radiation."""

import json
from math import log
from pathlib import Path

import numpy as np

from ..terminal_capacity import measure as terminal

HERE = Path(__file__).resolve().parent


def support():
    base = json.loads((terminal.HERE / "readings.json").read_text())
    core = base["counted_exposures"]
    assert terminal.digest(terminal.SLICE / "manifest.json") == terminal.RUN
    raw = terminal.SLICE / "material/summary.json"
    assert terminal.digest(raw) == core["summary_sha256"]
    summary = json.loads(raw.read_text())
    n, b, g = (
        summary["reported_owners"],
        summary["strict_all_owners"],
        sum(summary["core_signed_chart_counts"]),
    )
    assert (n, b, g) == (93721681, 4107926, 16915901)
    length, held, formed = terminal.tables()
    assert terminal.receipts(length, held, formed) == base["level1"]
    # Blade 22. For formed stocks choose own=held=0, self=0
    # and equal=true on both arms. These choices work on either route.
    assert np.all(held[:, :, 22] == 0.5) and np.all(formed[:, :, 0] == 0.5)
    no_tick = terminal.joint(terminal.clocks())[length[:, None], terminal.INDEX, 0]
    assert no_tick.shape == (120, 157)
    assert np.min(no_tick) > (2 / 3) ** 4
    # Leakage control: the recorded counts permit four input classes.
    exposures = {}
    for chart in range(120):
        out = 12 * int(length[chart]) + terminal.TICKS + 12
        pairs = list(zip(out, out + 12 * int(length[chart]), strict=True))
        assert len(set(pairs)) == 4
        exposures[chart] = sorted(set(int(i) for i in out))
    # For any fixed analyzer take one pair of material output bits
    # shared by all 157 trials. Bound its probability below, using
    # a conservative grid and treating formed self bits separately.
    audit = {}
    for name, arms in [("held", held), ("formed", formed)]:
        denominator = 10**8
        # Each stored double is an exact binary rational. Round lower
        # probabilities down by at least one extra grid unit.
        common = []
        for prob in (arms, 1 - arms):
            common.append(np.maximum(0, (prob * denominator).astype(np.int64) - 1))
        joint = np.stack(
            [common[i][..., 0] * common[j][..., 1] for i in range(2) for j in range(2)],
            axis=-1,
        )
        shared = joint.min(axis=1).max(axis=-1)
        chart, setting = map(int, np.unravel_index(shared.argmin(), shared.shape))
        floor = int(shared.min())
        target = 18 if name == "held" else 5
        assert 100 * floor > target * denominator**2
        audit[name] = dict(
            comparisons=int(shared.size),
            limiting_chart=chart,
            setting=setting,
            numerator=floor,
            denominator=denominator**2,
        )
    return dict(
        manifest_sha256=terminal.RUN,
        table_sha256=terminal.TABLE,
        summary_sha256=core["summary_sha256"],
        tested_chart_trial_pairs=int(no_tick.size),
        minimum_no_hand_click=float(no_tick.min()),
        single_grant_common_probability_lower="1/729",
        counted_classes={str(k): exposures[k] for k in (30, 31)},
        all_analyzers_common_arm_probabilities=audit,
        core_owners=n,
        births_including_halo=b,
        grants=g,
        without_counts=b * log(2) / n,
        with_counts=(b + 2 * g) * log(2) / n,
        sphere_ceiling_without_counts=log(2) / 2,
    )


if __name__ == "__main__":
    print(json.dumps(support(), indent=2))
