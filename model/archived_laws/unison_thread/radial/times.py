"""Read ancestry of committed versions and test a separate emitter-rate budget."""

import json

import numpy as np

from . import sky


def delay(neighbors, receiver):
    """Backward induction through self and all three previous-version handles."""
    links = np.asarray(neighbors)
    reached = np.zeros(len(links), dtype=bool)
    reached[receiver] = True
    steps = np.zeros(len(links), dtype=int)
    while not reached.all():
        more = reached | reached[links].any(axis=1)
        if np.array_equal(more, reached):
            raise ValueError("disconnected origins")
        steps += ~reached
        reached = more
    return steps


def assess(labels):
    if len(labels) < 2:
        raise ValueError("short interval")
    jumps = np.diff(labels)
    behind = np.maximum.accumulate(labels) - labels
    end = int(behind.argmax())
    start = int(labels[: end + 1].argmax())
    # Least uniform adjustment for a nondecreasing fit.
    tolerance = int(behind[end]) / 2
    repaired = np.maximum.accumulate(labels - tolerance)
    if not (
        np.all(np.diff(repaired) >= 0) and np.max(abs(repaired - labels)) <= tolerance
    ):
        raise ArithmeticError("isotonic check")
    return dict(
        ties=int((jumps == 0).sum()),
        backwards=int((jumps < 0).sum()),
        drop=int(behind[end]),
        half_width=tolerance,
        pair=[start, end] if tolerance else None,
    )


def access(info, keep, sites, home):
    d = delay(info["neighbors"], home)
    writes = keep + 1
    full = writes + d[sites]
    stop = np.flatnonzero(full > info["passes"])
    n = int(stop[0]) if len(stop) else len(full)
    table = np.column_stack([writes, sites, full])[:n]
    check = assess(full[:n])
    pair = check.pop("pair")
    witness = table[pair].tolist() if pair is not None else []
    return dict(
        receiver=home,
        first=int(writes[0]),
        through=int(writes[n - 1]),
        count=n,
        max_delay=int(d.max()),
        **check,
        witness=witness,
        fixed=assess(writes[:n] + d[sites[0]]),
    )


def budget(directions):
    """Unit reception intervals and assumed unit emitter ticks in flat spacetime."""
    chord2 = np.sum(np.diff(directions, axis=0) ** 2, axis=1)
    amount = float(chord2.sum() / 2)
    # Demonstrate simultaneous attainability by straight timelike segments.
    # Pick an arbitrary first radius of one light-write for this control.
    radius = 1 / (1 + np.r_[0.0, np.cumsum(chord2) / 2])
    points = directions * radius[:, None]
    dt = 1 - np.diff(radius)
    tau2 = dt**2 - np.sum(np.diff(points, axis=0) ** 2, axis=1)
    error = float(np.max(abs(tau2 - 1)))
    if error > 1e-11 or np.min(dt) <= 0:
        raise ArithmeticError("incompatible proper intervals")
    return dict(
        steps=len(chord2),
        changing=int(np.sum(chord2 > 0)),
        inverse_increase=amount,
        end_ceiling=1 / amount if amount else None,
        final_if_start_one=float(radius[-1]),
        max_error=error,
        fastest_chord=float(np.sqrt(chord2.max())),
    )


def report(panel):
    info, _, _ = sky.read(panel)
    keep, q, _ = sky.source(info)
    sites = q.argmin(axis=1)
    dirs = sky.directions(info)[sites, :3]
    basis = sky.HERE / "observed" / (panel + "_sky.json")
    meta = json.loads(basis.read_bytes())
    outputs = [access(info, keep, sites, h) for h in (0, 1279)]
    for row, seal in zip(outputs, meta["seals"], strict=True):
        if (
            row["max_delay"] + info["passes"] != seal["last_receipt"]
            or row["receiver"] != seal["receiver"]
        ):
            raise ValueError("wrong receiver")
    return dict(
        source=sky.run.booking.digest(basis),
        plan=sky.run.booking.digest(sky.HERE / "TIME_PLAN.md"),
        access=outputs,
        aligned=budget(dirs),
        stationary=budget(np.broadcast_to(dirs[0], dirs.shape)),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            {panel: report(panel) for panel in sky.KEYS}, indent=1, allow_nan=False
        )
    )
