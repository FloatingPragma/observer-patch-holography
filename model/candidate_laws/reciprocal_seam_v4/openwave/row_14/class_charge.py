"""Does the charge profile itself distinguish N and P on the same attempts?"""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import eigvalsh

from . import centre as c
from ..row_13 import identity as i

STOPS = (20, *range(36, 97, 4))


def detectors(w):
    # The decision reads two cuts on each pass. Misses contribute zero.
    panel = c.detectors(w)[0]
    h = panel["leading"].astype(float)
    q3, q4 = (panel["leading" + k] for k in ("3", "4"))
    frozen = Path(i.__file__).with_suffix(".json").read_bytes()
    table = json.loads(frozen)["readers"]["classical"]["weights"]
    guess_n = (1 + np.array(table)[i.labels(w)] / i.UNIT) / 2
    fixed = np.asarray(i.e.m.Q)[w[:, 3:9]].sum(1) / 3
    count = (w[:, 3:9] == 5).sum(1)
    return dict(
        pass_rate=h,
        three=q3,
        four=q4,
        score=6 * q4 - h,
        old=h * guess_n,
        fixed=fixed,
        count=count,
        negative=h * (q3 < 0),
    )


def compare(effects, block):
    h, a, b, d, old, fixed, count, negative = [x[block, block] for x in effects]

    def ends(x, y=None):
        return eigvalsh(x, y)[[0, -1]].tolist()

    return dict(
        pass_rate=ends(h),
        three=ends(a, h),
        four=ends(b, h),
        score=ends(d),
        old_guess_n=ends(old, h),
        fixed=ends(fixed),
        count=ends(count),
        negative=ends(negative, h),
    )


def read(mounted=False):
    prior = Path(c.__file__).with_suffix(".json").read_bytes()
    earlier = json.loads(prior)
    frozen = Path(i.__file__).with_suffix(".json").read_bytes()
    chart = i.e.m.route(12, mounted)
    manifest = i.e.m.source(mounted)[0]["manifest_sha256"]
    for bank in (earlier, json.loads(frozen)):
        assert bank["manifest"] == manifest and all(
            bank[k] == v for k, v in chart.items()
        )
    results = {}
    for t, w, v, *_ in i.e.stops(mounted, "release", STOPS):
        if t == STOPS[0]:
            panel = detectors(w)
            weights = np.stack(list(panel.values()))
        gram = (v.conj().transpose(0, 2, 1) @ v).reshape(-1, 36)
        effects = (weights @ gram).reshape(-1, 6, 6)
        banks = {k: c.f.measure(a) for k, a in zip(panel, effects, strict=True)}
        if str(t) in earlier["series"]:
            parent = earlier["series"][str(t)]["banks"]
            for name, key in zip(
                ("pass_rate", "three", "four"),
                ("leading", "leading3", "leading4"),
                strict=True,
            ):
                assert max(abs(np.subtract(banks[name], parent[key]))) <= 1
        results[str(t)] = dict(
            banks=banks, N=compare(effects, slice(3)), P=compare(effects, slice(3, 6))
        )
    return dict(
        manifest=manifest,
        **chart,
        profile_sha256=sha256(prior).hexdigest(),
        table_sha256=sha256(frozen).hexdigest(),
        unit=c.f.UNIT,
        series=results,
    )


if __name__ == "__main__":
    i.cli(read, __file__)
