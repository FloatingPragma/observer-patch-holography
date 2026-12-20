"""Allow the changed final setting to have an independent last increment."""

import json
from flint import arb, ctx

from ...unison_reply import packet
from . import (
    inverse as inv,
    alternatives as alt,
    check,
    extra_runs as extra,
    transfer_runs as trial,
)


def endpoints(setup, x, observation):
    # For every possible first duration in the alternate root box, find
    # an IVT interval covering the entire observed phase-zero threshold.
    before = None
    for j in range(211):
        t = arb(j) / 100
        p = inv.probabilities(setup, x, t)[0]
        side = -1 if p < observation else (1 if p > observation else 0)
        if side:
            if before and before[1] != side:
                return dict(
                    left=before[0],
                    right=j,
                    left_probability=before[2],
                    right_probability=inv.bounds(p),
                    unit=0.01,
                )
            before = j, side, inv.bounds(p)
    raise ValueError("no IVT witness")


def compatible(setup, cell, bands):
    """Enclose over this original first-leg range and all new second legs."""
    todo = [(cell["out"], [0.0, 2.1], 0)]
    while todo:
        x, y, d = todo.pop()
        p = inv.probabilities(setup, check.possibly(x), check.possibly(y))
        if any(not p[j].overlaps(target) for j, target in enumerate(bands)):
            continue
        if d >= 32:
            return True
        if x[1] - x[0] > y[1] - y[0]:
            m = sum(x) / 2
            todo.extend([([x[0], m], y, d + 1), ([m, x[1]], y, d + 1)])
        else:
            m = sum(y) / 2
            todo.extend([(x, [y[0], m], d + 1), (x, [m, y[1]], d + 1)])
    return False


def report():
    probes = trial.read()
    reference = alt.data()
    predictions = json.loads(alt.EXTRA.read_bytes())["rows"]
    rows = {}
    with ctx.workprec(144):
        for seed, arm, pair in extra.read():
            key = str(seed)
            shifted = probes[seed]
            row = predictions[key]
            old = reference[key]["result"]
            setup, _ = inv.factors(arm, row["origin"], row["mid"])
            bands = [
                check.possibly(pair),
                check.possibly((shifted["low"], shifted["high"])),
            ]
            nominal = inv.probabilities(setup, 1, 1)
            if any(not nominal[j].overlaps(p) for j, p in enumerate(bands)):
                raise ValueError("nominal prediction")
            witness = endpoints(setup, check.possibly(row["x"]), bands[0])
            data = rows[key] = dict(phase_one=shifted, phase_zero_only=witness)
            if "strips" in old:
                p = inv.probabilities(setup, 0.5, 1.5)
                if not all(p[j].overlaps(band) for j, band in enumerate(bands)):
                    raise ValueError("axial control")
                data.update(strip=True, resolved=False)
                continue
            cells = old["leaves"]
            # Keep all close cells, even if the new data could narrow them.
            retain = [
                n
                for n, z in enumerate(cells)
                if not alt.uncertain(z) or compatible(setup, z, bands)
            ]
            remaining = {
                field: inv.hull([cells[n][field] for n in retain])
                for field in ("out", "back", "total")
            }
            if not any(
                all(cells[n][k][0] <= 1 <= cells[n][k][1] for k in ("out", "back"))
                for n in retain
            ):
                raise ValueError("nominal periods lost")
            data.update(
                strip=False,
                retained=retain,
                resolved=not alt.uncertain(remaining),
                **remaining,
            )
    return dict(
        acquisition=check.changes(trial.BOOK),
        forecast=packet.digest(alt.FORECAST),
        resolved=sum(r["resolved"] for r in rows.values()),
        rows=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
