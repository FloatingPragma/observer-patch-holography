"""Resolve the folded staggered phase using two backgrounds and one exchange rate."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from math import acos, asin, cos, pi, sin, sqrt

from . import guide, staggered


def limit(p):
    return pi * (1 + 2 * sqrt(1 - p))


def invert(p, beta):
    """Return (positive exchange g, absolute slope D) for one unfolded beta."""
    if not 0 < p < 1 or not 0 <= beta < limit(p):
        raise ValueError("Outside the first contact branch")
    a = sqrt(1 - p)

    def pair(t):
        w = acos(a * cos(t))
        ratio = w / sin(w) if w else 1.0
        return sqrt(p) * ratio, 2 * a * sin(t) * ratio

    lo, hi = 0.0, min(pi / 2, beta / 2)
    for _ in range(64):
        mid = (lo + hi) / 2
        _, slope = pair(mid)
        if mid + slope < beta / 2:
            lo = mid
        else:
            hi = mid
    return pair((lo + hi) / 2)


def intervals(crossing, unfolded):
    """Enclose (g_lo, g_hi), (D_lo, D_hi) over a full rectangle in (p, beta)."""
    p, q = crossing
    a, b = unfolded
    if p > q or a > b:
        raise ValueError("Reversed bounds")
    eps = 1e-12
    g = (invert(p, a)[0] - eps, invert(q, b)[0] + eps)
    slope = (max(0.0, invert(q, a)[1] - eps), invert(p, b)[1] + eps)
    return g, slope


def candidates(first, second):
    """Use only the two sharp return banks, before any guide observations."""
    a, b = guide.bounds(first)
    p, q = 1 - sqrt(b), 1 - sqrt(a)
    triple = [2 * z * (1 - z) for z in (p, q)]
    if p <= 0.5 <= q:
        triple.append(0.5)
    u, v = min(triple), max(triple)
    y, z = guide.bounds(second)
    c = [
        num / den
        for num, den in product(
            (a * a + u * u - z, b * b + v * v - y), (2 * a * u, 2 * b * v)
        )
    ]
    if min(c) <= -1 or max(c) >= 1:
        raise ValueError("Unresolved folded phase")
    low, high = acos(max(c)) / 2, acos(min(c)) / 2
    choices = []
    # The first-contact bound is strictly below 3π. The last possible
    # window begins at 3π−high. Do not drop a partly allowed rectangle.
    for k in range(3):
        for left, right in (
            (k * pi + low, k * pi + high),
            ((k + 1) * pi - high, (k + 1) * pi - low),
        ):
            if left >= limit(p):
                continue
            if right >= limit(q):
                raise ValueError("Unresolved contact branch boundary")
            g, d = intervals((p, q), (left, right))
            choices.append(dict(beta=[left, right], g=list(g), D=list(d)))
    return dict(crossing=[p, q], folded=[low, high], aliases=choices)


def witness(g, slope):
    w = sqrt(g**2 + slope**2 / 4)
    p = (g * sin(w) / w) ** 2
    beta = 2 * slope + 2 * asin(slope * sin(w) / (2 * w * sqrt(1 - p)))
    a = (1 - p) ** 2
    b = 2 * p * (1 - p)
    return [a, a * a + b * b - 2 * a * b * cos(2 * beta)]


def forecast(crossing, slope, counts, n=11):
    lo, hi = crossing
    a, b = slope
    mid = guide.alternate((lo + hi) / 2, counts * (a + b) / 2, (n,))[0]
    error = (
        2 * n * (asin(sqrt(hi)) - asin(sqrt(lo)))
        + n * (n - 1) * counts * (b - a) / 2
        + 1e-10
    )
    return [max(0.0, mid - error), min(1.0, mid + error)]


def fit(rows, counts):
    if len(rows) != 2:
        raise ValueError("Need two distinct panels")
    panels = [candidates(*pair) for pair in rows]
    matches = []
    for i, a in enumerate(panels[0]["aliases"]):
        for j, b in enumerate(panels[1]["aliases"]):
            lo = max(a["g"][0], b["g"][0])
            hi = min(a["g"][1], b["g"][1])
            if lo <= hi:
                matches.append(([i, j], [lo, hi]))
    if len(matches) != 1:
        raise ValueError("Common exchange does not isolate one pair")
    indices, common = matches[0]
    for bank, panel, index in zip(rows, panels, indices, strict=True):
        d = panel["aliases"][index]["D"]
        panel["selected"] = index
        panel["witness_rates"] = witness(sum(common) / 2, sum(d) / 2)
        for row, y in zip(bank, panel["witness_rates"], strict=True):
            a, b = guide.bounds(row)
            if not a <= y <= b:
                raise ValueError("Common exchange witness failed")
        panel["predicted"] = forecast(panel["crossing"], d, counts)
        panel["next_alias_control"] = (
            forecast(panel["crossing"], panel["aliases"][index + 1]["D"], counts)
            if index + 1 < len(panel["aliases"])
            else None
        )
    return common, panels


def read(mounted=False):
    raw = Path(staggered.__file__).with_suffix(".json").read_bytes()
    source = json.loads(raw)
    local, _ = staggered.wiring(mounted)
    for key in ("manifest_sha256", "archive_sha256", "release", "seed"):
        assert source[key] == local[key]
    assert source["origin"] == 40 and source["local_counts_per_sweep"] == 6
    assert source["trials"] == guide.TRIALS and source["stops"][:2] == [1, 2]
    path, _, layers, _ = guide.guide_alias.setup()
    if mounted and guide.slice_guide.read(guide.MOUNT) != path:
        raise ValueError("Different mounted Level 202 guide")
    labels = ("-1", "0")
    common, panels = fit([source["panels"][f]["home"][:2] for f in labels], len(layers))
    # The target counts enter only after every prediction is fixed.
    held = Path(guide.__file__).with_suffix(".json").read_bytes()
    target = json.loads(held)
    assert target["manifest_sha256"] == path["manifest_sha256"]
    assert target["guide_sha256"] == guide.guide_alias.GUIDE_SHA
    assert target["origin"] == path["source_offsets"][guide.CENTRE]
    assert (
        target["counts_per_sweep"] == len(layers) and target["trials"] == guide.TRIALS
    )
    for name, panel in zip(labels, panels, strict=True):
        seen = target["panels"][name]["native"][target["native_stops"].index(11)]
        panel["observed"] = list(guide.bounds(seen))
        assert guide.compatible(panel["predicted"], seen)
        assert not guide.compatible(panel["next_alias_control"], seen)
    return dict(
        release=source["release"],
        staggered_sha256=sha256(raw).hexdigest(),
        guide_sha256=sha256(held).hexdigest(),
        manifests=[source["manifest_sha256"], target["manifest_sha256"]],
        observers=[source["origin"], target["origin"]],
        counts_per_sweep=[source["local_counts_per_sweep"], len(layers)],
        forecast_sweep=11,
        trials=guide.TRIALS,
        frequency_error=guide.RADIUS,
        common_g=common,
        panels=dict(zip(labels, panels, strict=True)),
    )


if __name__ == "__main__":
    guide.cli(read, __file__)
