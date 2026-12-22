"""Compare closures on the outer ring to receipts at a withheld face."""

import argparse
from hashlib import sha256
import json
from math import hypot, log, sqrt
from pathlib import Path

import numpy as np
from scipy.stats import fisher_exact

from . import echo, echo_clocks, face_trial as trial, flight, outside

RATIO = 2647 / 4118
DIAGONAL = (3 / 19) * (724 / 2059)


def runs(folder):
    raw = (folder / "manifest.json").read_bytes()
    manifest = json.loads(raw)
    inputs = json.loads((folder / "inputs.json").read_bytes())
    assert inputs == {k: v for k, v in manifest.items() if k != "runs"}
    cases = manifest["runs"]
    assert [(r["law"], r["arm"], r["seed"]) for r in cases] == list(
        trial.designs(folder.name)
    )
    return cases


def deliver(rows, sites):
    """Supplied post-release union. Publish only questions internal to sites.

    Each occurrence on its own contact gets its own serial, so identical
    successive reports survive. No serial between different contacts exists.
    """
    counters = {}
    pages = {h: set() for h in sites}
    graph = outside.contacts()
    for kind, _, _, homes, bits, _, before, after, _ in rows:
        if not sites.issuperset(homes):
            continue
        key = (kind, tuple(homes))
        counters[key] = counters.get(key, 0) + 1
        report = (key, counters[key], tuple(bits), tuple(before), tuple(after))
        for h in homes:
            pages[h].add(report)
    # All participants use the same calibrated links, also on short runs.
    # Flood source addresses, then read the union of their unchanged pages.
    origins = {h: {h} for h in sites}
    for _ in range(len(sites) - 1):
        origins = {
            h: own.union(*(origins[k] for k in graph[h] if k in sites))
            for h, own in origins.items()
        }
    assert all(v == sites for v in origins.values())
    reports = set.union(*pages.values())
    assert len(reports) == sum(counters.values())
    return reports


def ring_read(reports):
    closed = 0
    clocks = []
    occupied = empty = both = blank = 0
    for (kind, homes), _, bits, before, after in reports:
        assert trial.RING.issuperset(homes)
        if kind == "reserve":
            closed += int(8 in after)
        if kind != "load":
            continue
        clocks.append((*homes, *bits))
        if before == (7, 7):
            occupied += 1
            both += int(not any(bits))
        elif before == (6, 6):
            empty += 1
            blank += int(not any(bits))
    assert closed in (0, 1)
    return dict(
        closed=closed,
        score=outside.ring_score(clocks),
        occupied=occupied,
        both=both,
        empty=empty,
        blank=blank,
    )


def face_read(reports, sites):
    closed = 0
    views = inside = 0
    home = 13 if sites == trial.FRONT else 0
    ready = filled = 0
    for (kind, homes), _, bits, before, after in reports:
        assert sites.issuperset(homes)
        if kind == "reserve":
            closed += int(8 in after)
        if kind != "face":
            continue
        assert set(homes) == sites
        views += 1
        ready += int(bits[homes.index(home)])
        filled += int(before[homes.index(home)] == 7)
        holders = [h for h, n in zip(homes, before, strict=True) if n == 7]
        if len(holders) == 2 and holders[0] not in outside.contacts()[holders[1]]:
            inside += 1
    assert closed in (0, 1)
    return dict(closed=closed, inside=inside, views=views, filled=filled, ready=ready)


def estimate(rows, key, exposure=None):
    """Pooled rate with variation across whole releases, including empty ones."""
    y = np.array([r[key] for r in rows])
    x = np.array([r[exposure] if exposure else 1 for r in rows])
    if len(x) < 2 or x.sum() == 0:
        raise ValueError("Insufficient independent releases or exposure")
    mean = y.sum() / x.sum()
    se = (y - mean * x).std(ddof=1) * sqrt(len(rows)) / x.sum()
    return [float(mean), float(se)]


def difference(left, right):
    return [left[0] - right[0], hypot(left[1], right[1])]


def wait_test(panel):
    """Sequential likelihood ratio for joint refusal on occupied ring edges."""
    p, q = echo_clocks.P, echo_clocks.Q
    z = q / p
    native = (1 - q) ** 2
    shared = 1 - z + z * (1 - p) ** 2
    n = sum(r["occupied"] for r in panel)
    k = sum(r["both"] for r in panel)
    a = sum(r["empty"] for r in panel)
    b = sum(r["blank"] for r in panel)
    evidence = k * log(shared / native) + (n - k) * log((1 - shared) / (1 - native))
    verdict = "unresolved"
    if abs(evidence) >= log(100):
        verdict = "duet_shared" if evidence > 0 else "duet"
    bare, risk = outside.decide([r["score"] for r in panel])
    return dict(
        occupied=[k, n],
        empty=[b, a],
        expected_empty=a * (1 - p) ** 2,
        log_ratio=evidence,
        decision=verdict,
        clock_only=bare,
        clock_only_risk=float(risk),
        clock_only_mean=estimate(panel, "score"),
    )


def forecast(folder):
    all_runs = runs(folder)
    result = {}
    for name in flight.LAWS:
        arms = {}
        for arm in trial.ARMS:
            arms[arm] = [
                ring_read(deliver(echo.packet(folder, r), trial.RING))
                for r in all_runs
                if r["law"] == name and r["arm"] == arm
            ]
        counts = [sum(x["closed"] for x in part) for part in arms.values()]
        d = difference(*(estimate(part, "closed") for part in arms.values()))
        result[name] = dict(
            counts=counts,
            ring=d,
            waits=wait_test(arms["belts"] + arms["spokes"]),
            closed=[v * RATIO for v in d],
            inside=[v * DIAGONAL for v in d],
        )
    return dict(
        sha256=sha256((folder / "manifest.json").read_bytes()).hexdigest(),
        panels=result,
    )


def check(folder, forecasts):
    all_runs = runs(folder)
    result = {}
    for name in flight.LAWS:
        inputs = forecasts["panels"][name]
        by_arm = {}
        for arm in trial.ARMS:
            rows = []
            for r in all_runs:
                if r["arm"] != arm or r["law"] != name:
                    continue
                page = echo.packet(folder, r)
                front = face_read(deliver(page, trial.FRONT), trial.FRONT)
                back = face_read(deliver(page, trial.BACK), trial.BACK)
                rows.append(dict(**front, caps=front["closed"] + back["closed"]))
            by_arm[arm] = rows
        rates = {
            arm: {
                k: estimate(
                    part, k, "views" if k in ("inside", "ready", "filled") else None
                )
                for k in ("closed", "inside", "caps", "ready", "filled")
            }
            for arm, part in by_arm.items()
        }
        totals = {
            arm: {
                k: sum(r[k] for r in part)
                for k in ("closed", "views", "inside", "caps", "filled", "ready")
            }
            for arm, part in by_arm.items()
        }
        change = {
            k: difference(*(r[k] for r in rates.values())) for k in rates["belts"]
        }
        expected = {k: inputs[k] for k in ("closed", "inside")}
        expected["caps"] = [2 * x for x in inputs["closed"]]
        err = {k: difference(change[k], v) for k, v in expected.items()}
        p = fisher_exact(
            [
                [t["closed"], len(by_arm[arm]) - t["closed"]]
                for arm, t in totals.items()
            ],
            alternative="two-sided",
        ).pvalue
        result[name] = dict(totals=totals, changes=change, error=err, fisher=float(p))
    return result


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("action", choices=("seal", "score"))
    args = parser.parse_args()
    base = args.directory
    seal = base / "forecast.json"
    if args.action == "seal":
        result = forecast(base / "ring")
        with seal.open("xb") as f:
            f.write(flight.encode(result))
    else:
        raw = seal.read_bytes()
        assert (
            sha256(raw).hexdigest()
            == json.loads((base / "face/inputs.json").read_bytes())["forecast"]
        )
        forecasts = json.loads(raw)
        assert (
            forecasts["sha256"]
            == sha256((base / "ring/manifest.json").read_bytes()).hexdigest()
        )
        result = check(base / "face", forecasts)
    print(json.dumps(result))
