"""A two-way lapse and mass-length bound using only positive consultations."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from . import threshold_clock as clock

OUT = Path(__file__).with_suffix(".json")
MANIFEST = clock.PANEL.parent / "receipts/level202-r13952/manifest.json"
DIGEST = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
A, K = 1565594273, 1565594275
R = F(24994, 10**5)
H = F(3905, 10**7)


def interval(n, d):
    """A ends at n, K at n+1. Comparison units are K's proper ticks."""
    return (n - 2 + 2 * d) / n, (n + 1 - 2 * d) / (n - 1)


def control(n, h):
    # Uniform bounds for all legs from the flat interior to K at twice R.
    z2 = (1 - h / 2) / (1 - h)
    upper = 1 + F(1, n)
    stretch = F(1000196, 10**6)
    assert 1 <= z2 < upper**2 and stretch**2 * (1 - h) > 1
    distance = R * upper * (1 + stretch)
    # Other clocks start half a tick before K. All other holders on one radius.
    assert distance < F(1, 2)
    assert 1 - F(1, 2) >= distance  # K(0) to any holder at count 1
    assert n + 1 - (n * upper - F(1, 2)) >= distance  # any at n to K(n+1)
    return dict(
        compactness=float(h),
        radius_K_light_ticks=float(R),
        alpha_squared=str(z2),
        outer_distance_upper=float(distance),
        mass_length_K_light_ticks=float(R * h / 2),
    )


def run():
    raw = MANIFEST.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    src = json.loads(raw)
    d, ends = clock.panel()
    panel = json.loads(clock.PANEL.read_bytes())
    owners = panel["offsets"]
    a, k = owners.index(A), owners.index(K)
    assert src["last_exact_version"] == ends[0]
    assert src["release"] == panel["central"]["release"]
    assert src["seed"] == panel["central"]["seed"]
    n = ends[a]
    assert ends[k] == n + 1 and d[a][k] == d[k][a] == 1
    # Last possible K ancestor of each terminal event, including K itself.
    last = [t - lag for t, lag in zip(ends, d[k], strict=True)]
    assert max(last) == n + 1
    order = panel["record_order"]
    assert sum(t + 1 for t in ends) == order["events"]
    lo, hi = interval(n, F(0))
    limit = F(1, 2 * (n - 1))
    assert R * H / 2 > limit * F(999, 1000)
    return dict(
        release=src["release"],
        seed=src["seed"],
        manifest_sha256=DIGEST,
        panel_sha256=clock.PIN,
        owners=owners,
        last_inclusive=ends,
        max_K_in_past_or_self=last,
        events=order["events"],
        dependencies=order["ordered"],
        A=A,
        K=K,
        alpha_open_at_positive_distance=[str(lo), str(hi)],
        conditional_mass_length_upper_K_light_ticks=str(limit),
        flat=control(n, F(0)),
        shell=control(n, H),
        measured_clock_ratio=None,
        measured_area_radius=None,
        measured_mass=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
