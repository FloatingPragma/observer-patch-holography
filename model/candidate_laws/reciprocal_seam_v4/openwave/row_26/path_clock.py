"""Signed release integrals from a finite reciprocal timing window."""

from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from ..row_27 import threshold_clock as c

OUT = Path(__file__).with_suffix(".json")
PIN = "29db81cc7f88161ac75c093d83cbd34fa1061dad0d735bb56271843060a2ae31"


def windows(j, d, q, radius=Q(0), slack=Q(0)):
    """Enclosing intervals. Mean uses a shortest optical path."""
    q, radius, slack = map(Q, (q, radius, slack))
    assert 0 <= radius < q and slack >= 0 and j > 0
    drift = (1 + 2 * slack) / j
    assert drift < 1
    near, far = d - 1 - slack, d + slack
    assert near > 0
    lo, hi = (q - radius) / (1 + drift), (q + radius) / (1 - drift)
    low, high = 1 - 1 / lo, 1 - 1 / hi
    return dict(
        q=(q - radius, q + radius),
        alpha=(1 - drift, 1 + drift),
        distance=(near, far),
        lapse=(lo, hi),
        spatial_density=(lo**3, hi**3),
        optical_integral=(low, high),
        proper_integral=(low, hi - 1),
        optical_mean=(min(low / near, low / far), max(high / near, high / far)),
    )


def run():
    raw = c.OUT.read_bytes()
    assert sha256(raw).hexdigest() == PIN
    r = c.read()
    assert json.loads(raw) == r
    d = r["thresholds"][0][4]
    first, last = r["B_to_C_first_last"]
    assert d == r["thresholds"][4][0] and first == 0
    assert last >= d and last <= r["intervals"][4] and last + d <= r["intervals"][0]
    examples = []
    for centre, error, slack in (
        (1, 0, 0),
        (1, Q(1, 100000), Q(1, 100)),
        (Q(5001, 5000), Q(1, 100000), Q(1, 100)),
    ):
        limits = windows(last, d, centre, error, slack)
        examples.append(
            dict(
                slack=str(slack),
                bounds={k: [str(a), str(b)] for k, (a, b) in limits.items()},
            )
        )
    return dict(
        threshold_sha256=PIN,
        panel_sha256=c.PIN,
        intervals=last,
        threshold=d,
        illustrations=examples,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
