"""Opposing source launches through a Hinge Votes disk."""

from collections import deque
import json
import numpy as np
from ..hinge import law
from ..hinge.screen import Screen
from ..hinge.packet_clock.field import unfold
from ..hinge_ratio.agreement import switched
from . import kernel, prepare, rays, single

BEARINGS = ((1, 0), (-1, 1), (0, -1))


def depths(s, start):
    """Shortest contact distances on the entire sphere, for the execution audit only."""
    depth = {start: 0}
    queue = deque([start])
    while queue:
        h = queue.popleft()
        for j in s.across[h]:
            if j not in depth:
                depth[j] = depth[h] + 1
                queue.append(j)
    return depth


def path(s, start, end):
    dist = depths(s, end)
    homes = [start]
    while homes[-1] != end:
        here = homes[-1]
        [nxt] = [int(i) for i in s.across[here] if dist[i] == dist[here] - 1]
        homes.append(nxt)
    return homes


def transfer(s, i, j, alarms, bits):
    """Match the first changed reply and reject the undisturbed transmission."""
    eps = single.EPS / (1 << (bits - 16))
    a, b = alarms[i], alarms[j]
    [k] = np.flatnonzero(s.across[i] == j)
    peer = int(s.back[i, k])
    if (
        len(a.changed) != 1
        or k in a.changed
        or b.changed != [peer]
        or b.position != a.position + 1
    ):
        raise ValueError(
            ("Failed straight link", i, j, a.position, a.changed, b.position, b.changed)
        )
    reply = a.predict(int(k), peer)
    measured = b.reported[:, peer]
    old = b.clock[b.position - 1, :, peer]
    # The unrounded target differs by <= (5/2)*sqrt(3)*EPS from the
    # prediction. Allow one further half bin in the recipient reading.
    if max(abs(reply - measured)) > 6 * eps or max(abs(old - measured)) <= eps:
        raise ValueError("Changed reply disagrees")
    return int(max(abs(measured - rays.detector(old, 0, bits))) * (1 << bits))


def layout(s, centre, radius, turn, h):
    chart = unfold(s, centre, radius, origin=(0, 0, 0, turn))
    address = {(x, y): int(i) for i, (x, y, side, _, _) in chart.items() if not side}
    arms = [path(s, centre, address[h // 2 * x, h // 2 * y]) for x, y in BEARINGS]
    sources = [
        [address[sign * (h + 4) // 2 * x, sign * (h + 4) // 2 * y] for sign in (1, -1)]
        for x, y in BEARINGS
    ]
    return chart, arms, sources


def surface(chart, i, j):
    x, y = chart[i][:2]
    u, v = chart[j][:2]
    return 2 * int(max(abs(x - u), abs(y - v), abs(x + y - u - v)))


def experiment(level, rotated=False):
    seed = 14130414 if rotated else 14130409 + level
    centre, radius, h = {3: (63, 10, 2), 4: (192, 16, 4)}[level]
    turn = colour = 0 if rotated else level - 2
    n = 2 * h + 4
    s = Screen(level)
    chart, arms, sources = layout(s, centre, radius, turn, h)
    stations = [centre] + [arm[-1] for arm in arms]
    pilot, pilot_sha, _ = kernel.release(s, law.opening(s, seed), 1)
    _, op = prepare.prepare_disk(s, pilot[0], centre, radius, turn, colour)
    quiet, quiet_sha, error = kernel.release(s, op, n)
    for i in set(sum(arms, [])):
        if any(rays.listen(quiet[:, i], error, bits) is not None for bits in (16, 32)):
            raise ValueError("Quiet false alarm")
    rows = []
    for arm, pair in zip(arms, sources, strict=True):
        for direction, src in enumerate(pair):
            opening = switched(s, op, [src])
            data, trace, bound = kernel.release(s, opening, n)
            check_switch(s, src, quiet[0], data[0])
            route = arm if direction else arm[::-1]
            dist = depths(s, src)
            homes = list(dict.fromkeys(route + stations))
            for i in homes:
                if dist[i] + chart[i][-1] > radius:
                    raise ValueError("Receiver outside the prepared domain")
                if not np.array_equal(data[: dist[i] - 1, i], quiet[: dist[i] - 1, i]):
                    raise ValueError("Early difference")
            coarse = {i: rays.listen(data[:, i], bound, 16) for i in homes}
            alarms = {i: rays.listen(data[:, i], bound, 32) for i in homes}
            for i, alarm in alarms.items():
                t = dist[i]
                if alarm is None or alarm.position != t:
                    raise ValueError(
                        ("Missed forecast", src, i, t, alarm and alarm.position)
                    )
                if np.any(alarm.reported != rays.detector(data[t - 1, i], bound, 32)):
                    raise ValueError("Wrong packet matched")
            steps = [transfer(s, i, j, alarms, 32) for i, j in zip(route, route[1:])]
            for i, j in zip(route, route[1:]):
                transfer(s, i, j, coarse, 16)
            times = [alarms[i].position for i in stations]
            if times != [surface(chart, src, i) for i in stations]:
                raise ValueError("Chart prediction missed")
            minima = []
            for i in stations:
                t = alarms[i].position - 1
                value = max(abs(data[t, i] - quiet[t, i]).flat) - bound - error
                minima.append(int((value * 2**32).floor()))
            rows.append(
                dict(
                    source=src,
                    sha256=trace,
                    positions=times,
                    changed=[alarms[i].changed for i in stations],
                    coarse=[coarse[i] and coarse[i].position for i in stations],
                    coarse_arm=[coarse[i] and coarse[i].position for i in route],
                    minimum_bins=minima,
                    route=[alarms[i].position for i in route],
                    word_changes=steps,
                )
            )
    return dict(
        level=level,
        seed=seed,
        turn=turn,
        colour=colour,
        radius=radius,
        pilot=pilot_sha,
        quiet=quiet_sha,
        error=str(error),
        stations=stations,
        arms=arms,
        runs=rows,
    )


def check_switch(s, source, ordinary, changed):
    different = np.any(changed != ordinary, axis=1)
    signs = np.ones(s.n_homes, dtype=int)
    signs[source] = -1
    expected = signs[:, None] != signs[s.across]
    if np.any(different != expected) or np.any(abs(ordinary) != abs(changed)):
        raise ValueError("Wrong first contact or launch magnitude")


def survey():
    return [experiment(3), experiment(4), experiment(4, True)]


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
