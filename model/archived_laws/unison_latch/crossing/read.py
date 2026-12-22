"""Read signs from all verified deliveries. Do not use generator amplitudes."""

import json
from math import asin, sqrt

import numpy as np
from ...unison_reply import packet, front
from . import forecast as F, experiment as E

TOL = 1e-9
BIN = 2.0**-E.STEPS


def inverse(mode, j, bracket):
    c, s, w = F.curve(mode)
    lo, hi = bracket
    return sorted(
        (asin((y - c) / s) - j * F.DELTA) / w for y in (lo - BIN - TOL, hi + BIN + TOL)
    )


def read():
    original, t, h = F.delivery()
    basis = F.bases(original, t)
    brackets = {(m, j): [0.0, 1.0] for m, j in F.SETTINGS}
    n = writes = 0
    for (m, j, k), probe, (i, u, g) in E.load():
        n += 1
        writes += len(g)
        if i["initial_loads"] != original["initial_loads"]:
            raise ValueError("different preparation")
        np.testing.assert_array_equal(front._words(i)[0], front._words(original)[0])
        np.testing.assert_array_equal(g[0, :8], h[0, :8])
        left, right, site, condition = F.settings(basis, m, j)
        for key in t:
            expected = t[key][0].copy()
            if key == "view":
                for a, ray in ((8, left), (18, right)):
                    if ray is not None:
                        expected[a] = ray
            np.testing.assert_allclose(u[key][0], expected, atol=1e-10, rtol=0)
        b = brackets[m, j]
        if (
            (condition and g[0, 8] != condition)
            or probe != sum(b) / 2
            or abs(g[0, site]) != 1
        ):
            raise ValueError("conditional threshold")
        b[int(g[0, site] < 0)] = probe

    raw = json.loads((F.HERE / "forecast.json").read_bytes())
    current = F.forecast()
    if (
        current["receipt"] != raw["receipt"]
        or current["preparation"] != raw["preparation"]
    ):
        raise ValueError("changed forecast")
    for a, b in zip(current["trials"], raw["trials"], strict=True):
        if (a["mode"], a["shift"]) != (b["mode"], b["shift"]):
            raise ValueError("changed settings")
        for key in ("full", "short"):
            np.testing.assert_allclose(a[key], b[key], atol=1e-12, rtol=0)
    for mode, p in current["native"].items():
        np.testing.assert_allclose(p, raw["native"][mode], atol=1e-12, rtol=0)
    rows = []
    durations = {}
    for a in ("8", "18"):
        bounds = [[-1, 1]]
        for trial in raw["trials"]:
            m, j = trial["mode"], trial["shift"]
            if m[1:] != a:
                continue
            lo, hi = brackets[m, j]
            outer = inverse(m, j, (lo, hi))
            bounds.append(outer)
            rows.append(
                dict(
                    **trial,
                    interval=[lo, hi],
                    full_ok=lo - TOL <= trial["full"] <= hi + TOL,
                    short_ok=lo - TOL <= trial["short"] <= hi + TOL,
                    loss=outer,
                )
            )
        durations[a] = [1 - min(b[1] for b in bounds), 1 - max(b[0] for b in bounds)]
        if durations[a][1] < durations[a][0]:
            raise ValueError("incompatible transitions")
    tests = {}
    for m, p in raw["native"].items():
        lo, hi = brackets[m, 0]
        tests[m] = dict(prediction=p, interval=[lo, hi], ok=lo - TOL <= p <= hi + TOL)
    ruler = json.loads((F.HERE / "ruler.json").read_bytes())
    if ruler["receipt"] != raw["receipt"] or ruler["arm"][-2] != F.SEED:
        raise ValueError("different reference")
    length = ruler["lower"]["chord"]
    mean = (durations["8"][0] + durations["18"][0]) / 2
    budget = length**2 + mean**2
    return dict(
        receipt=packet.digest(E.paths("crossing")[0]),
        ruler=packet.digest(F.HERE / "ruler.json"),
        settlements=n,
        writes=writes,
        receipts=20 * n,
        trials=rows,
        native=tests,
        durations=durations,
        mean_lower=mean,
        unit_lapse_max_chord=sqrt(max(0, 1 - mean**2)),
        length_lower=length,
        min_peak_no_hands=length,
        min_peak=sqrt(budget),
        conditional_compactness=1 - 1 / budget,
    )


if __name__ == "__main__":
    data = read()
    (F.HERE / "read.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )
    print({k: v for k, v in data.items() if k != "trials"})
    print(
        [(t["mode"], t["shift"], t["full_ok"], t["short_ok"]) for t in data["trials"]]
    )
