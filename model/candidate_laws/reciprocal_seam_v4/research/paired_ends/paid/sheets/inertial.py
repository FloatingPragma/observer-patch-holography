"""Check the affine dimension bound and every single deletion on the Level 202 panel."""

from fractions import Fraction as F
from itertools import combinations
import json

from .....openwave.row_26 import moving_volume, volume_glue
from .....openwave.slice202 import ranges_space as order

C, U, V, B = 0, 2, 3, 4
RECEIVERS = (C, U, V, B)
HOME = "X"
K = 4000
PIN = "a5e86b452c1ed78188ec8dc4837a34b5af91ecea6ae314af08c95a1dd912fe18"


def constants(panel):
    """Bracket the two bearings and check both motion margins in the proof."""
    require = order.require
    ticks, dist = panel["productive_ticks"], panel["direct_records"]
    x = panel["extra_home"]
    a, b = (x["arrivals"][i] for i in (C, B))
    d = dist[C][B]
    w, gap = a-d+1, b-(a-d+1)
    require(x["origin"] == 1510014976 and (a, b, d) == (9279, 7395, 3728), "panel")
    require(all(dist[i][j] == dist[j][i] for i, j in combinations(RECEIVERS, 2)),
            "reciprocal thresholds")
    require(dist[U][V] == 2, "one-step incomparability")
    for i in (U, V):
        require(dist[C][i] == 1 and dist[B][i] == d-1 and x["arrivals"][i] == a+1,
                "supplier constraints")
        require(1 <= a-K and a+K <= min(ticks[i], ticks[C]-1), "near endpoints")
    require(0 <= w-K and max(w+K, b) <= ticks[B], "far endpoints")
    require(d <= w < b and b+d <= ticks[C], "two bearing brackets")
    require(F(a-1, 2) > d > 1000, "source radius")
    cosine = F(2*(a-b)-3, 2*d)-F(10, d-1)-F(1, 1000)
    require(cosine > F(501, 1000) and 501**2+870**2 > 1000**2, "angle")
    # If the two positions of B differ by more than ten, the quadratic
    # remainder in the endpoint average pays for the entire bearing change.
    require(2 < F(K, gap) < 3 and 19**2-4**2 > 300, "relative velocity")
    require(F(3*10, 2*d) > F(1, d-1), "large shift")
    # W = 1-R², A = max clock offset, R >= S. Compare each coefficient.
    require(F(6, K) < F(6, 100) and F(2, K) < F(14, 100), "clock margin")
    require(F(2, K) < F(1, 1000), "R at least one half")
    require(F(3, 4)*(F(6, 100)-F(6, K)) > F(2, K), "R below one half")
    require(F(2, K) < F(1, 3), "large angle")
    return dict(near_counts=[a-K, a, a+K], far_counts=[w-K, w, w+K],
                bearing_counts=[w, b], cosine_above=str(cosine))


def planar(drop):
    """Integer witnesses in thousandths for the four histories and one extra home."""
    if drop == HOME:
        return {i: order.PLANE[i] for i in RECEIVERS}
    if drop == C:
        return {B: (0, 0), U: (-550, 3726500), V: (550, 3726500),
                HOME: (4314170, -836400)}
    if drop == B:
        return {C: (0, 0), U: (-700, -680), V: (700, -680), HOME: (0, 6278900)}
    if drop not in (U, V):
        raise ValueError("Unknown history")
    return {C: (0, 0), B: (3727270, 0), V if drop == U else U: (530, -680),
            HOME: (4561776, 4314548)}


def verify(panel, points):
    """Stationary fit with equal clocks, zero home epochs and X at 3000."""
    for i, j in combinations(points, 2):
        square = sum((x-y)**2 for x, y in zip(points[i], points[j], strict=True))
        if HOME in (i, j):
            receiver = i if j == HOME else j
            threshold = panel["extra_home"]["arrivals"][receiver]-order.EMISSION
            order.require(square > (1000*order.EMISSION)**2, "home incomparability")
        else:
            threshold = panel["direct_records"][i][j]
        order.require(((threshold-1)*1000)**2 < square <= (threshold*1000)**2,
                      "first causal count")


def read():
    d, panel, _ = volume_glue.records()
    order.require(d["panel_sha256"] == PIN, "unexpected seven histories")
    bound = constants(panel)
    order.check(panel)
    verify(panel, {**dict(enumerate(order.SPACE)), HOME: order.HOME})
    witnesses = []
    for drop in (*RECEIVERS, HOME):
        points = planar(drop)
        order.require(set(points) == set((*RECEIVERS, HOME))-{drop}, "missing history")
        verify(panel, points)
        witnesses.append(dict(omitted=drop, positions_milli=points))
    return dict(manifest_sha256=d["manifest_sha256"], panel_sha256=PIN, offsets=panel["offsets"],
                extra=panel["extra_home"], affine_bound=bound, minimum_spatial_dimension=3,
                four_histories_plus_home_deletions=witnesses,
                volume_change_sign=moving_volume.read()["observed_sign"])


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
