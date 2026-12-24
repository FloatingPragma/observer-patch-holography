"""An empty contrast channel distinguishes two opposite launch changes."""

from collections import deque
import json
import numpy as np
from flint import arb, ctx, fmpq as Q
from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_ratio.agreement import switched
from . import (
    kernel,
    prepare,
    rays,
    relay,
    ray_trial,
    tracer,
    tracer_audit,
    tracer_inverse,
    tracer_multi,
    tracer_merge,
)

SETTINGS = {
    2: (15, 5, 104, 160, 6),
    3: (63, 10, 586, 639, 12),
    4: (192, 16, 12, 41, 16),
}


def layout(s, corner):
    """Controller. Find the receivers with a single shortest incoming path."""
    queue = deque(int(h) for h, row in enumerate(s.homes) if corner in row)
    depth = dict.fromkeys(queue, 0)
    unique = {h: [h] for h in queue}
    while queue:
        h = queue.popleft()
        for v in s.across[h]:
            j = int(v)
            if j not in depth:
                depth[j] = depth[h] + 1
                unique[j] = unique[h] + [j] if unique[h] else []
                queue.append(j)
            elif depth[j] == 1 + depth[h]:
                unique[j] = []
    return depth, unique


def hear(words):
    """Find a contrast arrival without knowing the source address or distance."""
    for i, group in enumerate(words):
        changed = [k for k in range(3) if tracer.spread(group[:, k]) > 2 * relay.EPS]
        if changed:
            [k] = changed
            return i + 1, group, k
    raise ValueError("No contrast received")


def receivers(s, seen, depth, paths, zone, radius):
    first = [h for h in depth if depth[h] == 1]
    second = [h for h in depth if depth[h] == 2]
    got = {i: hear(seen[:, i]) for i in first + second}

    def lane(i):
        _, packet, k = got[i]
        return packet[:, k]

    estimates = []
    for j in second:
        [_, i, _] = paths[j]
        choice = tracer.possibilities(tracer.spread(lane(i)), tracer.spread(lane(j)))
        if len(choice) != 1:
            raise ValueError("Source sign missed")
        estimates.append(choice[0])
    [sign] = set(estimates)
    k = tracer.coefficient(1 + Q(sign, 3 * (2 if sign == 1 else 3) ** 2))
    for homes, scale in ((first, 1), (second, 2 * k * k)):
        total = (
            5 * sum(tracer.strength(tracer.ball(lane(h))) for h in homes) / (3 * scale)
        )
        if (
            not total.is_finite()
            or not total.contains(20)
            or not total.rad() < Q(1, 10**9)
        ):
            raise ValueError("Difference launch not recovered")
    timed = []
    for j, path in paths.items():
        d = depth[j]
        if not path or d < 3 or d + zone[j] > radius:
            continue
        i = path[-2]
        earlier, previous, _ = hear(seen[:, i])
        now, packet, changed = hear(seen[:, j])
        choices = tracer.clock(*seen[:2, j], packet)
        if (
            choices != [d]
            or now != d
            or earlier != d - 1
            or int(s.across[j, changed]) != i
        ):
            raise ValueError(("Clock mismatch", j, d, choices))
        forecast, fixed, _ = tracer.next_spread(seen[0, i], previous, earlier)
        measured = arb(tracer.spread(packet[:, changed]), 2 * relay.EPS)
        if (
            not measured.is_finite()
            or not forecast.overlaps(measured)
            or not forecast.rad() < Q(1, 10**10)
        ):
            raise ValueError("Spread missed")
        timed.append([j, choices[0], int(not fixed.overlaps(measured))])
    return dict(
        positive=estimates.count(1), negative=estimates.count(-1), timed=sorted(timed)
    )


def experiment(level, turn=0):
    s = Screen(level)
    seed = 14130426 + turn if turn else 14130422 + level
    centre, radius, corner, other, groups = SETTINGS[level]
    if turn == 2:
        corner, other = 14, 38
    depth, paths = layout(s, corner)
    zone = ray_trial.depths(s, centre)
    separation = min(depth[h] for h, row in enumerate(s.homes) if other in row)
    if separation <= 2 * groups or sum(d == 0 for d in depth.values()) != 6:
        raise ValueError("Interacting launches or irregular centre")
    pilot, start, _ = kernel.release(s, law.opening(s, seed), 1, bits=144)
    base, _ = prepare.prepare(s, pilot[0], centre, radius, turn)
    calibration = {}
    reports = []
    for b in (2, 3):
        marks = np.full(s.n_corners, b == 3)
        quiet = prepare.prescribe(s, base, marks)
        marks[[corner, other]] ^= True
        active = prepare.prescribe(s, base, marks)
        signs = switched(s, quiet, [centre])
        jobs = [("uniform", quiet), ("switch", signs), ("source", active)]
        for kind, op in (jobs[-1:] if turn == 2 else jobs):
            data, digest, error, internal = tracer_audit.execute(s, op, groups)
            seen = rays.detector(data, error, relay.BITS)
            initial, charge, accounts = tracer.balances(s, seen)
            if np.any(abs(seen) > 100) or error >= Q(1, 10**25):
                raise ValueError("Exceeded audit range")
            if np.any(abs(accounts - internal) > Q(1, 10**9)):
                raise ValueError("Charge disagrees with audit")
            # Each of three contacts carries a copy of the full launch triple.
            launch = Q(5, 3) * (seen[0] ** 2).sum()
            row = dict(b=b, kind=kind, trace=digest)
            if kind != "source":
                if np.any(charge != 0) or launch != 15 * b * b * s.n_homes:
                    raise ValueError("Control generated contrast")
                reports.append(row)
                continue
            sign = 5 - 2 * b
            if sum(initial) != 120 or launch - 15 * b * b * s.n_homes != sign * 300:
                raise ValueError("Initial charges differ")
            budgets = []
            for r in range(3):
                inside = [i for i in depth if depth[i] <= r]
                if sum(initial[inside]) != 60:
                    raise ValueError("Wrong launch")
                total, _ = tracer.boundary(s, inside, charge, 60)
                if np.any(total != accounts[:, inside].sum(axis=1)):
                    raise ValueError("Regional balance disagrees")
                budgets.append(
                    [int((t * Q(10**6, 60) + Q(1, 2)).floor()) for t in total]
                )
            with ctx.workprec(128):
                panel = receivers(s, seen, depth, paths, zone, radius)
                gain = Q(3, b)
                books = {
                    j: rays.detector(
                        data[: radius - zone[j], j] * gain, error * gain, relay.BITS
                    )
                    for j in sorted(paths)
                    if depth[j] >= 3 and depth[j] + zone[j] <= radius
                }
                panel["other"] = tracer_multi.panel(books, paths, depth)
                if panel["positive"] != (12 if sign == 1 else 0):
                    raise ValueError("Source sign missed")
                blind = {}
                background = np.sign(seen[0, :, 0, :]).astype(int)
                for j in zone:
                    if zone[j] > radius:
                        background[j] = 0
                if panel["other"]:
                    panel["joined"] = tracer_merge.score(
                        s, background, books, panel["other"]
                    )
                for j, _, _ in panel["timed"]:
                    words = books[j]
                    if not np.array_equal(
                        calibration.setdefault(j, words[:2]), words[:2]
                    ):
                        raise ValueError("Different normalized calibration")
                    position, alarm, _ = hear(words)
                    if tracer_multi.assess(words)["stop"] != "accepted":
                        raise ValueError("Isolated path failed the combined test")
                    coarse = rays.detector(
                        data[position - 1, j] * gain, error * gain, 16
                    )
                    blind[str(j)] = tracer_inverse.challenge(
                        s, j, background, *words[:2], alarm, coarse, sign, corner
                    )
            summary = {}
            for home, outcome in blind.items():
                key = (
                    outcome["words"],
                    outcome["hits"],
                    outcome["signs"],
                    outcome["spans"],
                    tuple(outcome["corners"]),
                    outcome["range"],
                    tuple(outcome["coarse"]),
                    outcome["tail"],
                    tuple(outcome["unsigned"]),
                )
                summary.setdefault(key, []).append(int(home))
            compressed = [
                [addresses, *[list(t) if isinstance(t, tuple) else t for t in key]]
                for key, addresses in summary.items()
            ]
            reports.append(dict(**row, remaining=budgets, blind=compressed, **panel))
    return dict(
        level=level,
        turn=turn,
        seed=seed,
        centre=centre,
        pilot=start,
        corner=corner,
        remote=other,
        separation=separation,
        error=str(error),
        reports=reports,
    )


if __name__ == "__main__":
    print(
        json.dumps(
            [experiment(level) for level in SETTINGS]
            + [experiment(3, 1), experiment(4, 2)],
            indent=2,
        )
    )
