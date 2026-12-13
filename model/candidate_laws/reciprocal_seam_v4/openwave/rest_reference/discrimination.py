"""Resolution of the catalogue releases by one terminal detector on fresh copies."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...runner import check
from ..slice202 import long

HERE = Path(__file__).parent


def spacing(p, step=1, offset=0):
    order = np.argsort(p)
    gaps = np.diff(p[order])
    gap = float(np.min(gaps))
    # Keep every adjacent pair indistinguishable at the replay resolution.
    pairs = sorted(
        (order[j : j + 2] * step + offset).tolist()
        for j in np.flatnonzero(gaps <= gap + 2e-11)
    )
    result = dict(min_gap=gap, nearest=pairs[0])
    if len(pairs) > 1:
        result["also_nearest"] = pairs[1:]
    return result


def survey(x, stops):
    gap = np.min(np.diff(np.sort(x, axis=0), axis=0), axis=0)
    peak = int(np.argmax(gap))
    rows = {}
    for count in sorted({*stops, peak}):
        p = x[:, count]
        rows[str(count)] = dict(
            probabilities=p.tolist(),
            all_panels=spacing(p),
            zero=spacing(p[::2], 2),
            minus_one=spacing(p[1::2], 2, 1),
        )
    return dict(best_sampled_count=peak, readings=rows)


def read():
    def source(p):
        raw = p.read_bytes()
        return json.loads(raw), sha256(raw).hexdigest()

    roster, h1 = source(HERE / "eligible.json")
    beat, h2 = source(HERE / "beat.json")
    inputs, h3 = source(long.HERE / "long_13952.json")
    assert roster["source_sha256"] == beat["source_sha256"] == h3
    pools = {}
    merged = []
    times = []
    for group in roster["issuer_index"]["groups"]:
        for name in group["panels"]:
            assert name == f"panel_{len(times):02d}"
            t = inputs["panels"][name]
            y = long.history(
                t["charge_A"], t["write_AH"], t["birth_first"], t["gate_reference"]
            )
            check(y[list(long.STOPS)].tolist(), t["stops"])
            times.append(y)
            a = beat["panels"][name]
            key = (a["h"], a["f"])
            entry = pools.setdefault(
                key,
                dict(
                    h=a["h"],
                    f=a["f"],
                    gap=a["gap"],
                    high_gap=a["odd_phase"][2] - a["even_phase"][2],
                    panels=[],
                    issuers=0,
                ),
            )
            assert abs(entry["gap"] - a["gap"]) < 1e-12
            entry["panels"].append(name)
            entry["issuers"] += group["count"]
    a = np.array(times)
    for i, j in ((4, 8), (5, 9), (6, 10), (7, 11)):
        assert np.max(abs(a[i, :, 5:] - a[j, :, 5:])) < 1e-10
        merged.append([i, j])
    for i in (2, 3):
        assert np.max(abs(a[i, 1:, :3] - a[i + 2, :-1, :3])) < 1e-10
    levels = np.array([v["gap"] for v in pools.values()])
    return dict(
        manifest_sha256=roster["manifest_sha256"],
        eligible_sha256=h1,
        beat_sha256=h2,
        source_sha256=h3,
        first_lines=list(pools.values()),
        closest_frequency=float(min(np.diff(np.sort(levels)))),
        marked_equal=merged,
        lower=survey(a[:, :, 2], (4, 6)),
        occupied=survey(a[:, :, 3], (4,)),
        upper=survey(a[:, :, 3] - a[:, :, 2], (4, 20)),
        odd_AB=survey(a[:, :, 4], (3,)),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    opt = p.parse_args()
    if not __debug__:
        p.error("checks required")
    d = read()
    path = Path(__file__).with_suffix(".json")
    if opt.write:
        path.write_text(json.dumps(d, indent=2) + "\n")
    check(d, json.loads(path.read_bytes()))
    print("Terminal comparisons verified")
