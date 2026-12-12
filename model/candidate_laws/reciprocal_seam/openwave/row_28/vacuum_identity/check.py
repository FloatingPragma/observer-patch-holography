"""Bound the horizon label from three responders, with a free source offset."""

from fractions import Fraction as F
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "optical_area/readings.json"
HASH = "15c5673aabad089f6fb9a123dee63554f8dbc42b41b55cc5a4a04f54d4b8ac34"
LIMIT = F(263, 250)


def read(d):
    assert (
        d["level_release_manifest_sha256"]
        == "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
    )
    assert d["emitter"] == 0 and d["release"] == "20261203-electric-seams-v1"
    rings = d["oriented_nested_apertures"]
    boxes = []
    for h in rings:
        boxes.append(tuple(F(str(v)) for v in h["share_interval"]))
    for n, (row, owner) in enumerate(zip(rings[1:], [18, 6, 33], strict=True), 1):
        assert row["answering_observer"] == owner
        early, late, silent = row["radar"]
        assert silent["home_host_read"] is None and not silent["reply_enabled"]
        assert late["home_host_read"] - early["home_host_read"] == 3
        for v, sign, wait in [(early, 1, 0), (late, -1, 3)]:
            assert v["reply_enabled"] and v["sign"] == sign and v["wait"] == wait
            assert v["remote_field_stamp"] - v["launch"] - 1 == n
            assert v["reply_at"] - v["remote_host_read"] == wait
            assert v["home_echo_field_stamp"] - v["reply_at"] - 1 == n
            assert v["corrected_round_trip"] == 2 * n
    assert all(0 < lo < hi < 1 for lo, hi in boxes)
    assert all(hi < lo for (_, hi), (lo, _) in zip(boxes, boxes[1:]))
    return boxes


def lowerroot(x):
    n = isqrt(int(x * 10**24))
    assert F(n, 10**12) ** 2 <= x < F(n + 1, 10**12) ** 2
    return F(n, 10**12)


def margin(boxes):
    (_, a), (b, _), (c, C), (d, _) = boxes
    z = lowerroot(b - a)
    bound = 1 + (C - b) / ((lowerroot(c - a) + z) * (lowerroot(d - a) + z))
    assert d < LIMIT and bound**2 < F(7, 5)
    values = [(h - C) ** 2 - F(7, 5) * (h - b) * (h - d) for h in (d, LIMIT)]
    return dict(
        maximum_factor_squared=float(bound**2),
        endpoint_margins=list(map(str, values)),
        excluded_through=str(LIMIT),
    )


def shares(offset, k, start, step):
    ans = []
    x = start
    for _ in range(4):
        assert x > 0 and k * x * x < 1
        ans.append(offset + x * x)
        x = (x + step) / (1 + k * x * step)
    return ans


def run():
    b = SOURCE.read_bytes()
    assert sha256(b).hexdigest() == HASH
    d = json.loads(b)
    boxes = read(d)
    m = margin(boxes)
    assert min(map(F, m["endpoint_margins"])) > 0
    params = list(map(F, [".036659169", ".944799406", ".115502515", ".485569372"]))
    s = shares(*params)
    assert all(lo < x < hi for (lo, hi), x in zip(boxes, s, strict=True))
    return dict(
        manifest=d["level_release_manifest_sha256"],
        source=HASH,
        owners=[0, 18, 6, 33],
        times=[0, 2, 4, 6],
        bound=m,
        control=dict(
            offset_k_start_step=list(map(str, params)),
            shares=list(map(float, s)),
            horizon=float(params[0] + 1 / params[1]),
        ),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(json.dumps(run(), indent=2))
