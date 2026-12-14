"""A scale-factor ratio from two timing brackets, independent of a growth law."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

from . import expansion as e

OUT = Path(__file__).with_suffix(".json")
PANEL = OUT.parents[1] / "slice202" / "ranges.json"


def records():
    raw = PANEL.read_bytes()
    assert sha256(raw).hexdigest() == e.PANEL_SHA
    panel = json.loads(raw)
    assert tuple(panel["offsets"]) == e.IDS
    return panel


def brackets(panel):
    D = panel["direct_records"][0][4]
    end = panel["productive_ticks"][0]
    miss, hit = D - 1, end - D
    assert D == panel["direct_records"][4][0]
    assert 0 < miss < hit <= panel["productive_ticks"][4]
    assert 0 < hit - D < 2 * miss < end
    return ((0, miss, 2 * miss), (hit - D, hit, end))


def ceiling(stops, j, k):
    (_, _, right), (left, _, end) = stops
    assert end - left - right == 2
    q = min(j, left, end - 2 - k)
    if q <= 0 or k <= j:
        raise ValueError("two distinct interior times required")
    return F(2, q)


def ramp(stops, increment):
    # f = 1 + increment up to count 9999, then linear to 1 at 10000.
    def time(x):
        assert x <= 9999 or x >= 10000
        return x + increment * min(F(19999, 2), x)

    (p, _, q), (r, _, s) = stops
    early, late = time(q) - time(p), time(s) - time(r)
    return dict(
        increment=str(increment),
        twice_distance_lower_open=str(early),
        twice_distance_upper=str(late),
        admissible=early < late,
    )


def read():
    panel = records()
    stops = brackets(panel)
    home = panel["extra_home"]
    a, b = home["arrivals"][0], home["arrivals"][4]
    C, N, A = [e.CONTROL[i] for i in (0, 2, 4)]
    assert C[1:] == N[1:] == A[1:] and C[0] < N[0] < A[0]
    assert b < a and home["origin"] == 1510014976
    return dict(
        manifest_sha256=e.MANIFEST,
        panel_sha256=e.PANEL_SHA,
        receivers=panel["offsets"],
        C_A_C=[list(block) for block in stops],
        windows=[
            dict(C_intervals=[j, k], fractional_growth_below=str(ceiling(stops, j, k)))
            for j, k in ((4000, 10000), (6496, 7454))
        ],
        controls=[ramp(stops, F(n, 100000)) for n in (50, 51)],
        if_aligned=dict(
            origin=home["origin"],
            C=a,
            A=b,
            N2_at_most=a,
            N2_observed=home["arrivals"][2],
        ),
        measured_scale_ratio=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
