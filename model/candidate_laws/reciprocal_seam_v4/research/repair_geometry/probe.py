"""A probe's address reads an exchange sign without resolving either member."""

from math import cos, hypot, sin
import numpy as np

from ...dynamics import Sector
from ...source import check_chart
from ..common_source.motion import route
from ..common_source.price import calibrate
from ..free_records.box import cli
from ..tie_code.study import source, Q
from .geometry import charts

WAITS = (0, 1, 2, 3, 4, 8, 16, 37)
SETTINGS = {
    "home": ((0, 16, 12), (0, 4), (0, 0)),
    "reversed": ((0, 16, 12), (0, 4), (-3, 3)),
}


def settings(mounted):
    a = route(12, mounted)
    assert a["priorities"][:2] == [44, 45]
    ids = tuple(a["holders"][:3][::-1])
    _, _, camera = charts(mounted)
    for row in camera["layouts"]:
        assert row["edges"][0] == [6, 8] and row["edges"][2] == [6, 7]
        assert row["priorities"][0] == 2 and row["priorities"][2] == 14
        assert all(sum(i in e for e in row["edges"]) == 1 for i in (7, 8))
    tips = {tuple(row["keys"][i] for i in (7, 6, 8)) for row in camera["layouts"]}
    assert len(tips) == 1
    return {
        **SETTINGS,
        "path_neutral": (ids, (0, 4), (0, 3)),
        "path_colour": (ids, (1, 3), (-1, 2)),
        "leaves": (tips.pop(), (1, 3), (-1, 1)),
    }


def costs(pair, fields, scale):
    q = Q[5] - Q[pair[0]]
    a, b = fields
    return [scale * ((a - q) ** 2 - a * a), scale * ((b + q) ** 2 - b * b)]


def prediction(g, delta, odd, waits=WAITS):
    # Basis M,R,L. The two equal-charge spectators are in fixed path order.
    v = np.array([1, 0, 0], complex)
    results = []
    for t in range(max(waits) + 1):
        if t in waits:
            results.append(float(abs(v[0]) ** 2))
        j = t % 2
        d = delta[j] / 2
        w = hypot(g, d)
        a, b = v[0], v[j + 1]
        x = np.exp(-1j * (g + d))
        r = sin(w) / w
        v[0] = x * ((cos(w) + 1j * d * r) * a + 1j * g * r * b)
        v[j + 1] = x * (1j * g * r * a + (cos(w) - 1j * d * r) * b)
        v[2 - j] *= np.exp(-1j * (delta[1 - j] + 2 * g * int(odd)))
    return np.array(results)


def measure(ids, pair, fields, arm):
    left, middle, right = ids
    a, b = pair
    if arm == "identical":
        b = a
    s = Sector(
        ((middle, right), (left, middle)), {left: a, middle: 5, right: b}, fields
    )
    v = s.launch()
    if arm not in ("identical", "sharp"):
        w = list(s.initial)
        i, j = s.owners.index(left), s.owners.index(right)
        w[i], w[j] = w[j], w[i]
        v[s.words.index(tuple(w))] = {"odd": -1, "even": 1, "phase": 1j}[arm]
        v /= np.sqrt(2)
    hit = np.array([w[s.owners.index(middle)] == 5 for w in s.words])
    return np.array([sum(abs(s.evolve(n, v)[hit]) ** 2) for n in WAITS])


def read(mounted=False):
    chart, _ = source(mounted)
    meter = calibrate()
    g = meter["g"]
    rows = {}
    for key, (ids, pair, fields) in settings(mounted).items():
        d = costs(pair, fields, meter["unit"])
        even, odd = (prediction(g, d, p) for p in (False, True))
        diff = odd - even
        assert abs(diff[3]) > 0.04
        arms = {}
        for arm, expected in (
            ("identical", even),
            ("even", even),
            ("odd", odd),
            ("sharp", (even + odd) / 2),
            ("phase", (even + odd) / 2),
        ):
            seen = measure(ids, pair, fields, arm)
            np.testing.assert_allclose(seen, expected, atol=2e-12, rtol=0)
            arms[arm] = seen.tolist()
        np.testing.assert_allclose(
            prediction(g, [-z for z in d], False), odd, atol=2e-12, rtol=0
        )
        rows[key] = dict(
            holders=list(ids),
            pair=list(pair),
            fields=list(fields),
            price_differences=d,
            centre=arms,
            contrast=diff.tolist(),
        )
    np.testing.assert_allclose(
        prediction(g, [0, 0], True), prediction(g, [0, 0], False), atol=2e-12, rtol=0
    )
    return dict(
        level1=check_chart(mounted)["manifest_sha256"],
        level202=chart["manifest_sha256"],
        waits=list(WAITS),
        rates=meter,
        settings=rows,
    )


if __name__ == "__main__":
    cli(read, __file__)
