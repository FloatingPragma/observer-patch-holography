"""Retrospective Minkowski counterexamples for the two L1 launch conventions."""

from collections import Counter
import json
from pathlib import Path

import numpy as np

from ....unison_reply import packet
from ..refinement import chart
from . import acquire, further

OUT = Path(__file__).with_suffix(".json")

# Fitted auxiliary coordinates T,R in flat spacetime, not journal data.
# Entries are multiplied by three to allow a full unit of proper time.
# Shells differ across interpretations, never across arms of a given test.
KNOTS = {
    "gain": (
        [-2.59, -1.28, -0.46, 0, 1.03, 1.65, 2.13, 2.53, 3.04],
        [2, 1.58, 1.13, 1, 1.78, 1.90, 1.98, 1.99, 2],
    ),
    "loop": (
        [-20.393, -1.6, -0.741, 0, 1.205, 1.872, 20.333, 20.82, 21.5],
        [20, 1.7, 1.255, 1, 1.857, 1.918, 20, 20, 20],
    ),
}


def path(model):
    """Insert one radial turn per interval at proper time j+1/2."""
    t, r = 3 * np.asarray(KNOTS[model], dtype=float)
    dt, dr = np.diff(t), np.diff(r)
    separation = np.sqrt(dt**2 - dr**2)
    if not (np.all(dt > 0) and np.all(r > 0) and np.all(separation > 1)):
        raise ValueError("infeasible station motion")
    mean = np.arctanh(dr / dt)
    split = np.arccosh(separation)
    rapidity = np.column_stack([mean + split, mean - split]).ravel()
    steps = np.stack([np.cosh(rapidity), np.sinh(rapidity)]) / 2
    knots = np.array([t, r])
    events = np.empty((2, 2 * len(t) - 1))
    events[:, ::2] = knots
    events[:, 1::2] = knots[:, :-1] + steps[:, ::2]
    np.testing.assert_allclose(np.diff(events), steps, atol=1e-11, rtol=0)
    if not np.all(events[1] > 0):
        raise ValueError("centre crossing")
    return events


def reach2(model, launch):
    """Largest reachable squared half-angle sine, uncapped, at integer times."""
    t, r = path(model)[:, ::2]
    T, R = t[launch], r[launch]
    return ((t[launch:] - T) ** 2 - (r[launch:] - R) ** 2) / (4 * R * r[launch:])


def arrivals(model, w, angles):
    """Loop times are zero based. An opening is emitted at t=0 in both readings."""
    launch = w - int(model == "gain" and w > 0)
    q = reach2(model, launch)
    reachable = np.sin(np.asarray(angles)[..., None] / 2) ** 2 <= q
    hit = launch + reachable.argmax(axis=-1)
    # For gain emission only the source's own loop report is deferred one tick.
    return np.where(reachable.any(axis=-1), np.maximum(w, hit), -1)


def structure(model, m):
    """Check timing bins independently of any measured response."""
    rows = []
    for w in (0, 2, 3):
        t = arrivals(model, w, m["angle"])
        nominal = m["ring"] - 1 + w
        if (t < 0).any():
            raise ValueError("short witness")
        seams = chart.contact_bins(t + 1 - w, m["edges"])
        rows.append(
            dict(
                write=w,
                vertex_hits=int((t == nominal).sum()),
                vertex_total=t.size,
                offsite_hits=int((seams == m["graph"]).sum() - len(seams)),
                offsite_total=seams.size - len(seams),
            )
        )
    return rows


def archive():
    old = json.loads(further.OUT.read_bytes())
    for phase, digest in old["receipts"].items():
        if packet.digest(further.acquire.paths(phase)[0]) != digest:
            raise ValueError("changed earlier archive")
    refs = {}
    new = []
    for phase in acquire.PHASES:
        for (seed, w, e, sign), trial in acquire.load(phase):
            if e == -1:
                refs[seed] = trial
                continue
            result = further.panel(refs[seed], trial, e, sign, w)
            new.append(dict(phase=phase, seed=seed, **result))
    receipts = {k: packet.digest(acquire.paths(k)[0]) for k in acquire.PHASES}
    receipts["earlier"] = packet.digest(further.OUT)
    return old["trials"] + new, receipts, chart.maps(next(iter(refs.values()))[0])


def compare(model, panels, m):
    scores = {}
    examples = []
    for run in panels:
        w, e = run["w"], run["e"]
        group = f"{run['phase']}/w{w}"
        totals = scores.setdefault(group, [Counter() for _ in further.LEVELS])
        if not run["prepared"]:
            for counter in totals:
                counter["unprepared"] += len(run["rows"])
            continue
        forecast = arrivals(model, w, m["angle"][e])
        for row in run["rows"]:
            v = row["v"]
            expected = int(forecast[v])
            for k, total in enumerate(totals):
                when = row["first"][k]
                if when < 0:
                    total["censored"] += 1
                elif not row["isolated"][k]:
                    total["confounded"] += 1
                else:
                    total["isolated"] += 1
                    total["matched"] += int(when == expected)
                    if w and v in run["source"]:
                        total["at_source"] += 1
            if (run["seed"], w, e, v) in {
                (202612904, 3, 69, 12),
                (202612904, 3, 69, 17),
                (202612905, 2, 75, 16),
                (202612905, 2, 75, 2),
                (202612905, 3, 68, 23),
                (202612905, 3, 68, 25),
            }:
                examples.append(
                    dict(
                        seed=run["seed"],
                        w=w,
                        edge=e,
                        vertex=v,
                        first=row["first"],
                        isolated=row["isolated"],
                        predicted=expected,
                    )
                )
    return dict(scores=scores, examples=examples)


def report():
    panels, receipts, m = archive()
    results = {}
    for model in KNOTS:
        probe = np.radians([36, 60, 72])
        events = path(model)
        results[model] = dict(
            structure=structure(model, m),
            **compare(model, panels, m),
            radial_speed_max=float(
                np.max(abs(np.diff(events[1]) / np.diff(events[0])))
            ),
            proposed_w4=dict(
                angles_deg=[36, 60, 72], predicted_t=arrivals(model, 4, probe).tolist()
            ),
        )
    return dict(receipts=receipts, thresholds=list(further.LEVELS), results=results)


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
