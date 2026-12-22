"""Retrospective first arrivals on all 42 L1 loop records of the timing panel."""

import json
from pathlib import Path

import numpy as np

from ....unison_reply import packet
from ..refinement import acquire, chart, later, read

OUT = Path(__file__).with_suffix(".json")
LEVELS = read.LEVELS


def competitors(m, diff, e, w):
    """Earliest possible other input at each loop, zero-based.

    An altered gain in write i+1 enters its two incident loop readings at t=i+1.
    Every further step can reach loops across one more seam. A first-write
    offer exchange also changes the initial link before the gain is applied.
    """
    ring = m["ring"]
    if not (
        diff.ndim == 2
        and diff.shape[1] == len(ring)
        and 0 <= w <= len(diff)
        and 0 <= e < len(ring)
    ):
        raise ValueError("unexpected source or record shape")
    if w and not diff[w - 1, e]:
        raise ValueError("source gain did not change")
    changed = diff.copy()
    if w:
        changed[w - 1, e] = False
    when, edge = np.nonzero(changed)
    arrival = when[:, None] + ring[edge]
    if w == 1:
        # The opening link is a confound for timing the gain.
        arrival = np.vstack((arrival, ring[e] - 1))
    return arrival.min(axis=0, initial=len(diff))


def isolated(m, diff, e, w, v, t):
    """Is the gain (or opening shift, w=0) alone in v's cone through t?

    w is the one-based gain write, t is zero-based loop time. The input
    must be a complete matched gain-difference mask through t.
    """
    if not (0 <= t < len(diff) and 0 <= v < m["ring"].shape[1]):
        raise ValueError("censored time or unknown receiver")
    return bool(competitors(m, diff, e, w)[v] > t)


def panel(base, trial, e, sign, w, m=None):
    """First detectable loop changes, including early, late and confounded hits."""
    if m is None:
        m = chart.maps(base[0])
    loop, _, diff, _ = read.match(base, trial, e, sign, w)
    n = len(loop)
    blocked = competitors(m, diff, e, w)
    swaps = np.argwhere(diff[:w]).tolist()
    ready = (
        not loop[:w].any()
        and np.array_equal(np.flatnonzero(loop[w]), m["edges"][e])
        and (swaps == [[w - 1, e]] if w else not diff[0].any())
    )
    first = np.array([read.hits(loop, tol) - 1 for tol in LEVELS])
    raw = read.hits(loop, 0) - 1
    nominal = m["ring"][e] - 1 + w
    rows = []
    for v, times in enumerate(first.T):
        # -1 indicates a right-censored trace, never a prompt arrival.
        rows.append(
            dict(
                v=v,
                angle=float(m["angle"][e, v]),
                target=int(nominal[v]),
                raw=int(raw[v]),
                raw_change=float(loop[raw[v], v]) if raw[v] >= 0 else None,
                first=times.tolist(),
                isolated=((times >= 0) & (times < blocked[v])).tolist(),
                other_from=int(blocked[v]) if blocked[v] < n else None,
            )
        )
    return dict(
        e=e,
        sign=sign,
        w=w,
        writes=n,
        source=m["edges"][e].tolist(),
        prepared=bool(ready),
        gains=np.argwhere(diff[:8]).tolist(),
        rows=rows,
    )


def cases():
    refs = {}
    m = None
    for (seed, e, sign), _, trial in acquire.load("aperture"):
        if e < 0:
            refs[seed] = trial
            if m is None:
                m = chart.maps(trial[0])
        else:
            yield "aperture", seed, refs[seed], trial, e, sign, 0, m
    for phase in ("later", "repeat"):
        for key, _, trial in later.load(phase):
            seed, w, e, sign = key if phase == "repeat" else (later.SEED, *key)
            yield phase, seed, refs[seed], trial, e, sign, w, m


def report():
    records = []
    for phase, seed, base, trial, e, sign, w, m in cases():
        records.append(
            dict(phase=phase, seed=seed, **panel(base, trial, e, sign, w, m))
        )
    summary = {}
    for phase in ("aperture", "later", "repeat"):
        rows = [v for p in records if p["phase"] == phase for v in p["rows"]]
        stats = []
        for k in range(len(LEVELS)):
            hits = [v for v in rows if v["first"][k] >= 0]
            clean = [v for v in hits if v["isolated"][k]]
            stats.append(
                dict(
                    total=len(rows),
                    censored=len(rows) - len(hits),
                    confounded=len(hits) - len(clean),
                    isolated=len(clean),
                    on_target=sum(v["first"][k] == v["target"] for v in clean),
                )
            )
        summary[phase] = stats
    return dict(
        receipts={phase: packet.digest(acquire.paths(phase)[0]) for phase in summary},
        thresholds=list(LEVELS),
        summary=summary,
        trials=records,
    )


if __name__ == "__main__":
    data = report()
    if OUT.exists() and data != json.loads(OUT.read_bytes()):
        raise ValueError("receipt comparison changed")
    if not OUT.exists():
        # Keep a line per comparison, including every detector and threshold.
        OUT.write_text(
            json.dumps(data, separators=(",", ":"), allow_nan=False).replace(
                '},{"v":', '},\n{"v":'
            )
            + "\n"
        )
    print(data["summary"])
