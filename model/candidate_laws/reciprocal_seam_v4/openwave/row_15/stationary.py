"""A one-sweep port prepares two stationary prices at a fixed neutral reading."""

from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path

from . import residual as r

SCALE = 244 / 27 + 11 * pi / 2
Z = complex(1, -1) / sqrt(2)


def ports(k, values, power, z=Z):
    u, du, _ = values
    d = r.price(k)
    # The pre-visit electric reading has the same trace moment at each stop.
    a = float((z * u.mean()).real)
    b = float((z * du.mean()).real)
    electric = float((z * (u * power).mean()).real) / 27
    rows = []
    for s in [1, -1]:
        p = (1 + s * a) / 2
        per = (d + s * b) / (2 * p)
        field = (52 / 27 + s * electric) / (2 * p)
        signs = (per - field) / (11 * pi / 2)
        assert 12 <= field * 27 <= 244 and 0 < signs < 1
        yes = p * per / SCALE
        rows.append(
            dict(
                sign=s,
                probability=p,
                field=field,
                mean_odd=signs,
                duration=per,
                joint_yes=yes,
                joint_no=p - yes,
            )
        )
    return dict(
        k=k,
        randomized=d,
        ports=rows,
        difference=rows[0]["duration"] - rows[1]["duration"],
        contrast=(b - a * d) / SCALE,
    )


def read(mounted=False):
    raw = Path(r.__file__).with_suffix(".json").read_bytes()
    old = json.loads(raw)
    args = r.layouts(mounted)
    chart, q, power, _ = args
    manifest = r.e.m.source(mounted)[0]["manifest_sha256"]
    assert manifest == old["manifest_sha256"] and all(
        old[k] == v for k, v in chart.items()
    )
    assert len(q) == 13860 and (power.min(), power.max()) == (12, 244)
    settings = []
    for (k, _, values), row in zip(
        r.calculate(*args, 1.0), old["sectors"], strict=True
    ):
        assert row["k"] == k
        rec = ports(k, values, power)
        signal = (row["normalized_re"] + row["normalized_im"]) / sqrt(2)
        assert abs(rec["contrast"] * SCALE - signal) < 1.0e-12
        assert rec["contrast"] > 0.00436 and rec["difference"] > 0.23
        settings.append(rec)
        if k == 1:
            quarter = ports(k, values, power, -1j)
    return dict(
        release=old["release"],
        manifest_sha256=manifest,
        **chart,
        trace_sha256=sha256(raw).hexdigest(),
        scale=SCALE,
        chance_of_field=244 / (27 * SCALE),
        settings=settings,
        quarter=quarter,
    )


if __name__ == "__main__":
    r.e.cli(read, __file__)
