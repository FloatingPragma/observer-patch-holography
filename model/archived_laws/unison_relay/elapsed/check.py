"""Test held-out signs, alternative timings, and matched terminal angles."""

import json

import numpy as np
from flint import arb, ctx

from ...unison_reply import packet
from . import runs, inverse as inv, alternatives as alt, extra_runs as extra


def possibly(pair):
    return arb((pair[0] + pair[1]) / 2, (pair[1] - pair[0]) / 2 + inv.PADDING)


def tight(result):
    return dict(
        loss_excluded=result["total"][0] > 1.99,
        sum_resolved=result["total"][0] > 1.99 and result["total"][1] < 2.01,
        legs_resolved=not alt.uncertain(result),
    )


def end_angle(arm, record, reading):
    a, b = record["origin"], record["mid"]
    setup, path = inv.factors(arm, a, b)
    if [list(x) for x in path] != record["path"]:
        raise ValueError("changed movements")
    result = record["result"]
    nominal = inv.probabilities(setup, 1, 1)[0]
    target = possibly(reading)
    if not nominal.overlaps(target):
        raise ValueError("missed setting")
    if "strips" in result:
        o = inv.probabilities(setup, 0.5, 1.5)[0]
        if not nominal.overlaps(o):
            raise ValueError("failed invariance control")
        return dict(bracket=reading, strip=True, **tight(result))
    # Only subdivide if necessary. The shifted test is a filter on the
    # original boxes. No fourth-phase observations are used.
    kept = []
    for n, box in enumerate(result["leaves"]):
        x, y = box["out"], box["back"]
        todo = [(x, y, 0)]
        while todo:
            x, y, d = todo.pop()
            if not inv.probabilities(setup, possibly(x), possibly(y))[0].overlaps(
                target
            ):
                continue
            if (x[0] > 0.99 and x[1] < 1.01 and y[0] > 0.99 and y[1] < 1.01) or d >= 20:
                kept.append(dict(out=x, back=y, total=box["total"], original=n))
                break
            if x[1] - x[0] > y[1] - y[0]:
                m = sum(x) / 2
                todo.extend([([x[0], m], y, d + 1), ([m, x[1]], y, d + 1)])
            else:
                m = sum(y) / 2
                todo.extend([(x, [y[0], m], d + 1), (x, [m, y[1]], d + 1)])
    # If even one part is compatible, retain the entire training cell.
    saved = [result["leaves"][k["original"]] for k in kept]
    remain = {q: inv.hull([s[q] for s in saved]) for q in ("out", "back", "total")}
    return dict(
        bracket=reading,
        strip=False,
        cells=[k["original"] for k in kept],
        **remain,
        **tight(remain),
    )


def inventory(src):
    positions = []
    writes = []
    for name, (i, t, h) in src.load():
        writes.append(len(h))
        positions.extend(runs.tags(i, t))
    return dict(
        receipt=packet.digest(src.BOOK),
        histories=len(writes),
        writes=sum(writes),
        stopped=[writes.count(0), writes.count(1)],
        first=sum(b is None for a, b, c in positions),
        second=sum(b is not None for a, b, c in positions),
        returns=sum(a == c and b not in (None, a) for a, b, c in positions),
    )


def changes(src):
    cases = json.loads(src.read_bytes())["cases"]
    return dict(
        receipt=packet.digest(src),
        histories=len(cases),
        writes=sum(r["writes"] for r in cases.values()),
        seals=sum(len(r["seals"]) for r in cases.values()),
    )


def original_draw(seed, a, arm):
    # Acquisition integrity only. These inputs are never used to infer time.
    m, n, index = runs.settings(arm, a)
    source = np.random.default_rng([seed, 638])
    source.random(m)
    return float(source.random(n)[index])


def check_shift(setup):
    # Synthetic detector calibration under a changed round-trip time.
    p = inv.probabilities(setup, 0.9, 1)
    band = []
    for a in p[:3]:
        k = int((a * 2**runs.N).floor().unique_fmpz())
        band.append((k / 2**runs.N, (k + 1) / 2**runs.N))
    perturbed = inv.cover(setup, inv.measurement(band))
    retained = (
        perturbed["out"][0] <= 0.9 <= perturbed["out"][1]
        and perturbed["back"][0] <= 1 <= perturbed["back"][1]
    )
    if not retained or not perturbed["total"][0] <= 1.9 <= perturbed["total"][1]:
        raise ValueError("lost injected duration")
    return dict(
        total=perturbed["total"],
        excludes_two=perturbed["total"][0] > 2 or perturbed["total"][1] < 2,
    )


def report():
    ref = alt.data()
    held = runs.brackets(True)
    tests = {}
    altered = json.loads(alt.EXTRA.read_bytes())["rows"]
    with ctx.workprec(144):
        for seed, a, b, arm in runs.panel():
            k = str(seed)
            r = ref[k]
            obs = held[seed, a, 3]
            p, q = r["thresholds"][3]
            if (
                not obs[0] < p <= q < obs[1]
                or not r["fourth"][0] <= p <= q <= r["fourth"][1]
            ):
                raise ValueError("fourth phase")
            u = original_draw(seed, a, arm)
            recorded = int(arm[2][1, a])
            lo, hi = r["training"][0]
            if lo <= u <= hi or (u < lo) != (recorded > 0):
                raise ValueError("ordinary draw")
            estimate = r["result"]
            for name, value in (("out", 1), ("back", 1), ("total", 2)):
                if not estimate[name][0] <= value <= estimate[name][1]:
                    raise ValueError("missing nominal reading")
            setup, path = inv.factors(arm, a, b)
            tests[k] = dict(
                held=obs,
                ordinary=recorded,
                calibration=check_shift(setup),
                **tight(estimate),
            )
        for seed, arm, reading in extra.read():
            k = str(seed)
            value = end_angle(arm, ref[k], reading)
            for label in ("nominal", "alternative"):
                a, b = altered[k][label]
                value[label] = not (
                    a > reading[1] + inv.PADDING or b < reading[0] - inv.PADDING
                )
            tests[k]["extra"] = value
    return dict(
        inventory=[inventory(s) for s in (runs.first, runs.second)],
        scans=[changes(x) for x in (runs.BOOK, runs.HOLD, extra.BOOK)],
        forecast=packet.digest(alt.FORECAST),
        extra=packet.digest(alt.EXTRA),
        counts={
            key: sum(z[key] for z in tests.values()) for key in tight(ref[k]["result"])
        },
        shifted_excludes=sum(z["calibration"]["excludes_two"] for z in tests.values()),
        after=sum(z.get("extra", z)["legs_resolved"] for z in tests.values()),
        rows=tests,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
