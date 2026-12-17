"""A local record, a later colour and an independent electric signal.

The prior estimates see only the two existing sets of endpoint rates.
The comparison uses new trials with one sharp local label reading at
release or one sweep later. The reading has no specified gravity cost.
"""

import json
from decimal import Decimal, localcontext
from math import log

import numpy as np

from . import end_history as h
from . import end_records, end_span, registration

HERE = h.HERE
EPS = 1e-10
DIGITS = 10**10


def local_prediction(team, U, site, mark, scale):
    """Predict the monitoring frequencies and a later disturbance independently."""
    A = h.analysis(site, U)
    local = np.array(team["marks"][mark]) / scale
    masks = end_span.masks(0)
    # Use only the colour question at 153 on the fifth sweep.
    target = np.diag(end_span.masks(4)[1])
    future = np.linalg.matrix_power(U, 4)
    free = future.conj().T @ target @ future
    read = sum(m[:, None] * free * m[None, :] for m in masks)
    observables = h.coordinates(np.stack([*(np.diag(m) for m in masks), free, read]))
    coeff = observables @ np.linalg.pinv(A)
    # Conditional on the calibrated matrices. A density entry has magnitude
    # at most one. The off-diagonal trace pairing uses a factor of two.
    gain = abs(coeff).sum(axis=1)
    residual = 2 * abs(coeff @ A - observables).sum(axis=1)
    if max(residual) >= 1e-8 or max(gain) >= 10000:
        raise ValueError("Endpoint does not resolve the chosen comparisons")
    return {
        "mark": mark,
        "at_152_and_future_colour_at_153": (coeff @ local).tolist(),
        "largest_gain": float(max(gain)),
        "largest_numerical_residual": float(max(residual)),
        "allowance": 1.1e-6,
    }


def followup():
    sector, _, U = end_records.apparatus()
    masks = end_records.selections(sector, 152)
    outcomes = end_records.selections(sector, 153)
    start = sector.launch()
    paths = []
    # One label measurement per preparation. At release it is certain.
    for t in (0, 1):
        branches = masks * (U @ start if t else start)
        probs = (abs(branches) ** 2).sum(axis=1)
        if not t:
            np.testing.assert_array_equal(probs, [0, 1, 0])
            branches = branches @ U.T
        table = []
        for stop in range(1, 6):
            table.append((abs(branches) ** 2 @ outcomes.T).sum(axis=0))
            branches = branches @ U.T
        paths.append(
            {
                "monitor_at_sweep": t,
                "label_units_152": np.rint(probs * DIGITS).astype(int).tolist(),
                "all_trials_153": np.rint(np.array(table) * DIGITS)
                .astype(int)
                .tolist(),
            }
        )
    return paths


def entropy_interval(words, scale):
    # The deposited release record is deterministic by preparation. The
    # following interval applies to the three frequencies at the second stop.
    with localcontext() as context:
        context.prec = 40
        lo = hi = Decimal(0)
        eps = Decimal("1e-10")
        for word in words:
            p = Decimal(word) / scale
            a, b = p - eps, p + eps
            if not (0 < a < b < 1 and (1 + a.ln()) * (1 + b.ln()) > 0):
                raise ValueError("Unresolved entropy branch")
            ends = [-x * x.ln() for x in (a, b)]
            lo += min(ends)
            hi += max(ends)
        return [float(lo) - 1e-12, float(hi) + 1e-12]


def make():
    home = json.loads(h.INPUT.read_bytes())
    clock = json.loads((HERE / "tap_join.json").read_bytes())
    pilot = json.loads((HERE / "lap_source.json").read_bytes())
    assert home["source"] == clock["source"] == pilot["source"]
    assert (
        registration.digest(h.INPUT)
        == json.loads((HERE / "tap_join_records.json").read_bytes())[
            "material_records_sha256"
        ]
    )
    U = h.after(h.layers(), 4)
    before = {}
    for i, side in enumerate(clock["teams"]):
        name = str(side["material_home"])
        (mark,) = [k for k, t in side["field_writes"].items() if t == 4]
        assert side["material_sweeps"][mark] == 1
        before[name] = local_prediction(
            home["homes"][name], U, 4 * i, mark, home["scale"]
        )
    trials = followup()
    quiet, delayed = trials
    assert quiet["all_trials_153"][:4] == delayed["all_trials_153"][:4]
    numbers = [
        *delayed["label_units_152"],
        *(t["all_trials_153"][-1][1] for t in trials),
    ]
    for report in before.values():
        np.testing.assert_allclose(
            report["at_152_and_future_colour_at_153"],
            np.array(numbers) / DIGITS,
            atol=report["allowance"],
            rtol=0,
        )
    ent = entropy_interval(delayed["label_units_152"], DIGITS)
    return {
        "scope": "2a. Two supplied monitor times in the same Level 2 release. Occupancy read by 152 once. Independent marginal trials at 153 on sweeps 1 through 5, retaining all outcomes. The entropy is Shannon entropy of the written label. Physical volume, the controller cost, regional stress and a saturated gravity bound are unassigned.",
        "source": home["source"],
        "input_sha256": {
            p.name: registration.digest(p)
            for p in [h.INPUT, HERE / "tap_join.json", HERE / "lap_source.json"]
        },
        "prior_rate_error": EPS,
        "predicted": before,
        "units_per_probability": DIGITS,
        "outcomes": home["outcomes"],
        "followup": trials,
        "colour_probability_change": (numbers[4] - numbers[3]) / DIGITS,
        "written_gain_nats": ent,
        "surplus_over_one_bit_nats_lower_rounded_down": round(
            ent[0] - log(2) - 1e-9, 9
        ),
        "exterior_pilot_change": pilot["exact_difference"],
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
