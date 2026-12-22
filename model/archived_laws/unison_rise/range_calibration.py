"""Read the first Reach pulse before using bearings or later trip detections."""

from collections import deque
from hashlib import sha256
import json

import numpy as np

from ..unison.round_screen import angular, crests, geometry, neighbours, series, transit
from . import optical, receive, trips


def unit(x):
    return x / np.linalg.norm(x)


def rms(x):
    return float(np.sqrt(np.mean(x * x)))


def _peak(signal, threshold=512):
    mark = transit.mark(signal, threshold)
    if mark is None:
        raise ValueError("unresolved crest")
    j, d = mark
    return dict(write=j, offset=d, age=j - 0.5 + d)


def pair(rate, sites):
    return _peak(rate[:, list(sites), 1].mean(axis=1))


def fans(faces):
    """Cyclic local neighbours from oriented triples, anchored at smallest ID."""
    paths = [{} for _ in range(int(np.max(faces)) + 1)]
    for a, b, c in faces:
        paths[a][b], paths[b][c], paths[c][a] = c, a, b
    rings = []
    for row in paths:
        v = [min(row)]
        for _ in range(len(row) - 1):
            v.append(row[v[-1]])
        if set(v) != row.keys() or row[v[-1]] != v[0]:
            raise ValueError("broken fan")
        rings.append(v)
    return rings


def bearing(ring, age):
    """Azimuth to earlier reports, in equal sectors of the ordered fan."""
    rays = np.exp(2j * np.pi * np.arange(len(ring)) / len(ring))
    gradient = -(age[ring] - np.mean(age[ring])) @ rays * 2 / len(ring)
    return float(np.angle(gradient)), float(abs(gradient))


def _bearing_check(log, age, xyz, source, theta, opposite):
    local = fans(log["faces"])
    # A graph-only control uses the same rays and the shortest edge count.
    hops = np.full(len(local), -1)
    hops[source] = 0
    todo = deque([source])
    while todo:
        i = todo.popleft()
        for j in local[i]:
            if hops[j] < 0:
                hops[j] = hops[i] + 1
                todo.append(j)
    rows = []
    for i, ring in enumerate(local):
        if i in (source, opposite):
            continue
        observed, amplitude = bearing(ring, age)
        tangent = xyz[ring] - (xyz[ring] @ xyz[i])[:, None] * xyz[i]
        first = unit(tangent[0])
        second = np.cross(xyz[i], first)
        second *= np.sign(second @ tangent[1])
        target = np.arctan2(xyz[source] @ second, xyz[source] @ first)
        shifted = observed + 2 * np.pi / len(ring)
        graph, strength = bearing(ring, hops)
        rows.append([i, observed, target, amplitude, shifted, graph, strength])
    values = np.array(rows)
    sites = values[:, 0].astype(int)

    def metrics(index):
        v = values[index]
        delta = np.angle(np.exp(1j * (v[:, 1] - v[:, 2])))
        control = np.angle(np.exp(1j * (v[:, 4] - v[:, 2])))
        resolved = v[:, 6] > 1e-10
        graph_error = np.angle(np.exp(1j * (v[resolved, 5] - v[resolved, 2])))
        return dict(
            count=len(delta),
            graph_unresolved=int((~resolved).sum()),
            graph_rms_degrees=rms(np.degrees(graph_error)),
            rms_degrees=rms(np.degrees(delta)),
            worst_degrees=float(np.max(abs(np.degrees(delta)))),
            shifted_rms_degrees=rms(np.degrees(control)),
            min_strength=float(np.min(v[:, 3])),
        )

    near = theta[sites] <= np.pi / 2 + 1e-10
    return dict(
        all=metrics(np.ones_like(near)),
        near=metrics(near),
        far=metrics(~near),
        columns=["corner", "measured_rad", "chart_rad", "strength_count"],
        values=values[:, :4].round(7).tolist(),
    )


def _growth(age, area, du):
    # Interpolated marker times. The later confirming write is separate.
    t = np.arange(1, 52)
    near = (t >= 4) & (t <= 24)
    far = t > 24

    def panel(weights):
        f = (age[None, :] <= t[:, None]) @ (weights / np.sum(weights))
        angle = np.arccos(np.clip(1 - 2 * f, -1, 1))
        u = t[near]
        slope = float((u @ angle[near]) / (u @ u))

        def prediction(v):
            return np.clip(v * ((v[near] @ f[near]) / (v[near] @ v[near])), 0, 1)

        def cap(d):
            return (1 - np.cos(np.minimum(np.pi, d * t))) / 2

        models = dict(
            pin_step=cap(du),
            near_cap=cap(slope),
            linear=prediction(t),
            flat_disk=prediction(t * t),
        )
        return dict(
            near_slope=slope,
            held_rms={k: rms(v[far] - f[far]) for k, v in models.items()},
            measured_fraction=f.tolist(),
        )

    return dict(
        counts=t.tolist(), by_area=panel(area), by_address=panel(np.ones_like(area))
    )


def _angular_check(theta, age, source, opposite, du):
    i = np.arange(len(age))
    eligible = (i != source) & (i != opposite)
    near = theta <= np.pi / 2 + 1e-10
    train = eligible & (i % 2 == 0) & near
    held = eligible & (i % 2 == 1) & ~near

    def fit(x):
        return float(x[train] @ age[train] / (x[train] @ x[train]))

    slope = fit(theta)
    chord = 2 * np.sin(theta / 2)
    return dict(
        near_even=int(train.sum()),
        far_odd=int(held.sum()),
        near_counts_per_rad=slope,
        far_angle_rms=rms((age - theta * slope)[held]),
        far_chord_rms=rms((age - chord * fit(chord))[held]),
        far_pin_step_rms=rms((age - theta / du)[held]),
        order=transit.pair_order(theta[held], age[held], 0.05),
    )


def _rotations(faces, xyz, rate, src):
    perm = angular.rotation(faces, src)
    a = unit(xyz[list(crests.A)].sum(axis=0))
    b = np.array(crests.RELAYS[15])
    rows = []
    for _ in range(5):
        ray = unit(xyz[b].sum(axis=0))
        rows.append(
            dict(
                sites=b.tolist(),
                age=pair(rate, b)["age"],
                midpoint_angle=float(np.arccos(np.clip(a @ ray, -1, 1))),
            )
        )
        b = perm[b]
    return rows


def before(log, tape):
    """Input ends at the last commit before the first differential kick."""
    offset = series.OFFSET
    if len(tape["rate"]) != offset + series.SEND[0]:
        raise ValueError("need exactly the pre-trip commits")
    cal = optical.step(tape, coverage=0.995)
    du = cal["du"]
    data = tape["rate"][offset:]
    src = log["faces"][0][0]
    if (
        tuple(log["faces"][0][1:]) != crests.A
        or tuple(log["faces"][15][:2]) != crests.RELAYS[15]
    ):
        raise ValueError("unexpected station addresses")
    rows = transit.read_times(dict(rate=data), src)
    age = np.zeros(len(rows) + 1)
    for i, m in rows.items():
        age[i] = m["age"]
    a = pair(data, crests.A)
    b = pair(data, crests.RELAYS[15])
    gap = b["age"] - a["age"]
    whole = b["write"] - a["write"]
    measurements = dict(
        sender=a,
        relay=b,
        gap=gap,
        whole_gap=whole,
        angle=gap * du,
        angle_interval_step_only=[gap * d for d in cal["interval"]],
        neighbours_scale=gap * np.pi / neighbours.D,
        marker_allowance=[
            (whole - 1) * cal["interval"][0],
            (whole + 1) * cal["interval"][1],
        ],
    )
    # Reveal supplied directions and area weights only after timing all corners.
    surface = geometry.chart(log["faces"])
    opposite = int(surface.opposite[src])
    theta = np.arccos(np.clip(surface.xyz @ surface.xyz[src], -1, 1))
    return dict(
        step=cal,
        radial=measurements,
        rotations=_rotations(log["faces"], surface.xyz, data, src),
        placements={
            str(home): pair(data, sites)["age"] - a["age"]
            for home, sites in crests.RELAYS.items()
        },
        antipode=dict(
            corner=opposite, age=float(age[opposite]), write=rows[opposite]["write"]
        ),
        last_needed=offset + 1 + max(v["write"] for v in rows.values()),
        changed_thresholds={
            k: sum(v[k] is None or v[k][0] != v["write"] for v in rows.values())
            for k in ("low", "high")
        },
        angular=_angular_check(theta, age, src, opposite, du),
        growth=_growth(age, surface.area, du),
        bearings=_bearing_check(log, age, surface.xyz, src, theta, opposite),
        columns=["corner", "peak_write", "age", "assigned_chart_angle"],
        markers=[
            [i, v["write"], round(v["age"], 7), round(float(theta[i]), 7)]
            for i, v in rows.items()
        ],
    )


def compare(log, tape, prior):
    marks = trips.marks(trips.detect(log, tape))
    observed = np.diff(marks, axis=1)
    r = prior["radial"]
    du = prior["step"]["du"]
    past = crests.RESULT.read_bytes()
    report = json.loads(past)
    comparison = []
    for row in report["timing"]:
        if row["status"] != "resolved":
            raise ValueError("control changed")
        home = row["home"]
        predicted = prior["placements"][str(home)]
        comparison.append(
            dict(
                home=home,
                chart=crests.angular(log["faces"], home)["midpoint"],
                radial_counts=predicted,
                radial_angle=predicted * du,
                other_crest_counts=row["travel"] / 2,
            )
        )
    left = np.array([v["radial_counts"] for v in comparison])
    right = np.array([v["other_crest_counts"] for v in comparison])
    return dict(
        marks=marks.tolist(),
        leg_counts=observed.tolist(),
        operational_angles=(observed * du).tolist(),
        discrepancy_count_rms=rms(r["gap"] - observed),
        discrepancy_angle_rms=rms(r["angle"] - observed * du),
        discrepancy_integer_rms=rms(r["whole_gap"] - observed),
        earlier_sha256=sha256(past).hexdigest(),
        earlier=comparison,
        held_other_crest_rms=rms((left - right)[1:]),
        held_fixed_rms=rms((right[0] - right)[1:]),
    )


def audit():
    log, tape, _, receipts, *_ = receive.load("reach")
    end = series.OFFSET + series.SEND[0]
    pre = before(dict(faces=log["faces"]), dict(rate=tape["rate"][:end]))
    return dict(
        receipts=receipts, pre_trip_end=end, before=pre, later=compare(log, tape, pre)
    )


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2, allow_nan=False))
