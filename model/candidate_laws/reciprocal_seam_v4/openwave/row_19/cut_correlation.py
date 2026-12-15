"""Field and neutral-slot covariance with fixed marginal comparisons."""

from math import sqrt, log
from pathlib import Path
import json
import numpy as np

from ..row_26 import member_duration as md, member_regions, response_ranges as rr
from ..row_28 import pair_chart

OUT = Path(__file__).with_suffix(".json")
TIMES = (2, 4, 6, 18, 20)
U = (1 + 1j) / sqrt(2)
ARMS = {"up": U, "down": -U, "null": U.conjugate(), "shuffled": 0j}
ORIGIN = 2 / 3


def skew(z):
    """Neutral launches have the vacancy at slot 0, 2 or 3, respectively."""
    return np.array([[0, 0, -z], [0, 0, z], [-z.conjugate(), z.conjugate(), 0]]) / sqrt(
        2
    )


def arms(z, change=None):
    """Subnormalized density matrices in hidden field order 0, -1."""
    if abs(z) > 1 + 1e-14:
        raise ValueError("outside disk")
    common = np.eye(3) / 3
    if change is not None:
        common = common + rr.Q @ change @ rr.Q.T - np.trace(change) * rr.pure(rr.S)
    pair = np.array([common + s * skew(z) / 3 for s in (1, -1)]) / 2
    if np.min(np.linalg.eigvalsh(pair)) < -1e-12:
        raise ValueError("nonpositive launch")
    return pair


def measure(obs, pair):
    return np.einsum("f...ij,fji->...", obs, pair).real


def trace_price(prices):
    """Coefficient of Re(z)+Im(z) from the sharp slot excesses."""
    a, b = prices[:, 0, 0].real, prices[:, 1, 1].real
    return float((a[0] - b[0] - a[1] + b[1]) / (3 * sqrt(2)))


def inverse(bank, short=True):
    # The untagged rates on two quadratures minus the shuffled frequencies.
    idx = [1, 2] if short else [3, 4]
    return np.linalg.inv(bank[idx])


def curvature(prices):
    """Two conditional extensions at half the up correlation."""
    central = rr.Q.T @ np.mean(prices, axis=0) @ rr.Q
    shift = trace_price(prices) / sqrt(2)
    m = ORIGIN
    return dict(
        m=m,
        gain=float(np.trace(central).real * m / 2 + shift),
        fixed_covariance=float(np.linalg.det(central).real),
        proportional_to_m=float(np.linalg.det(central + shift / m * np.eye(2)).real),
        slope_difference=shift / m,
    )


def collect():
    key, homes = md.v.find(md.GROUP)
    data = [pair_chart.taps(key, field, horizon=max(TIMES)) for field in md.v.FIELDS]
    price = [md.response(key, field) for field in md.v.FIELDS]
    totals = {
        kind: np.stack([p[kind] for p in price]) for kind in ("P", "D", "delayed")
    }
    contacts = np.array([member_regions.projection(key, f)[1] for f in md.v.FIELDS])

    def clicks(z):
        return pair_chart.rates(data, "02", TIMES, arms(z))

    ref = clicks(0j)
    bank = np.column_stack((clicks(1) - ref, clicks(1j) - ref))
    coeff = trace_price(totals["P"])
    rows = {}
    for label, z in ARMS.items():
        pair = arms(z)
        diff = pair - arms(0j)
        rates = clicks(z)
        xy = inverse(bank) @ (rates - ref)[1:3]
        rows[label] = dict(
            clicks=rates,
            recovered=xy,
            predicted_shift=coeff * sum(xy),
            recurring=measure(totals["P"], pair),
            shifts={k: measure(v, diff) for k, v in totals.items()},
            contact_shifts=measure(contacts, diff),
        )

    # A single held positive m shift at fixed mean spatial coefficients.
    dm = 0.04

    def extension(z):
        pair = arms(z, dm * np.eye(2) / 2)
        return dict(
            click_18=pair_chart.rates(data, "02", (18,), pair)[0],
            price=measure(totals["P"], pair),
        )

    raw = dict(
        held_weight_change=dict(
            delta_m=dm,
            fixed=extension(U / 2),
            scaled=extension(U / 2 * (1 + dm / ORIGIN)),
        ),
        group=md.GROUP,
        homes=homes,
        manifest_sha256=md.v.o.ci.g.PIN,
        fields=md.v.FIELDS,
        writes=TIMES,
        pilots_minus_shuffled=bank,
        weight_banks={
            label: coeff * np.ones(2) @ inverse(bank, short)
            for label, short in (("4_6", True), ("18_20", False))
        },
        price_coefficient=coeff,
        trials=rows,
        field_slot_information_unit_circle_nats=2 * log(2) / 3,
        conditional_curvature_times_length_squared=curvature(totals["P"]),
        physical_curvature=None,
    )
    return raw


if __name__ == "__main__":
    print(
        json.dumps(collect(), indent=2, allow_nan=False, default=lambda a: a.tolist())
    )
