"""Condition two static Einstein interiors on the source chart and test a third clock."""

import argparse
from cmath import phase
from hashlib import sha256
from itertools import combinations
import json
from math import asin, ceil, floor, hypot, log, pi, sqrt
from pathlib import Path

from ....row_28.comoving_echo.shared_order import measure as native

HERE = Path(__file__).resolve().parent
CHART = HERE.parent / "chart98.json"
SHELL = HERE.parent / "readings.json"
HANDS = HERE.parents[1] / "paired_clock_chart/receipt.json"
SAMPLE = HERE / "material.json"
RECEIPT = HERE / "readings.json"
STATIONS = (1597173349, 1597173354, 1597173357)


def acquire(archive, owners):
    samples = []
    for cut in native.st.MANIFESTS:
        row = native.st.mounted_rows(archive, int(cut.split("-r")[1]))
        at = native.st.services(row)
        reached = set(owners)
        front = reached.copy()
        for _ in range(8):
            front = {v for u in front for v in at(u)} - reached
            reached.update(front)
        rows = []
        for u in sorted(reached):
            peers, data = row(u)
            slots = [[s, v] for s, v in enumerate(peers) if v in at(u)]
            rows.append([u, int(data[0]), slots])
        samples.append(rows)
    assert samples[0] == samples[1]
    return dict(
        release="20261203-electric-seams-v1",
        manifests_sha256=native.st.MANIFESTS,
        sampled=samples[0],
    )


def histories(sample, points, older):
    _, parents = native.history(sample)
    events = [tuple(e) for e in older["events"]]
    owners = sorted({u for u, _ in events})
    all_orders = {}
    for policy in ("credited", "all_consultations"):
        views = [native.past((u, 8), policy, parents) for u in owners]
        _, order = native.merged(views)
        all_orders[policy] = order
    credited, consulted = all_orders.values()
    for e, word in zip(events, older["ancestry_hex"], strict=True):
        assert int(word, 16) == sum(
            1 << i for i, q in enumerate(events) if q in credited[e]
        )
    added = [(p, q) for q in events for p in events if p in consulted[q] - credited[q]]
    for q in events:
        assert credited[q] <= consulted[q]
    assert added and not any(p in points and q in points for p, q in added)
    center = json.loads(native.SAMPLE.read_bytes())
    graph, central_parents = native.history(center)
    central_tips = [(u, 8) for u in [native.CENTRAL, *graph[native.CENTRAL].values()]]
    central_events, _ = native.merged(
        [native.past(t, "credited", central_parents) for t in central_tips]
    )
    central_owners = {u for u, _ in central_events}
    assert len(central_events) == 379 and not (central_owners & set(owners))
    return credited, dict(
        source_chart_owners=owners,
        complete_versions_0_to_8=len(events),
        extra_consulted_comparisons_135=len(added),
        first_extra=added[0],
        extra_consulted_comparisons_98=0,
        central_tips=central_tips,
        central_events=len(central_events),
        central_owners=len(central_owners),
        common_owner_ids=sorted(set(owners) & central_owners),
        common_event_ids=sorted(points.keys() & central_events.keys()),
    )


def rate_bins(counts, marks, shots, error):
    gaps = ((5 - sqrt(5)) / 2, (5 + sqrt(5)) / 2)
    reads = []
    for station, panel in zip(counts, marks, strict=True):
        lower, upper = [], []
        duration = (panel[1][0] - panel[0][0]) * pi / 6
        for i, gap in enumerate(gaps):
            z = [
                complex(a[i][0] / shots - 1 / 6, a[i][1] / shots - 1 / 6)
                for a in station
            ]
            radius = sum(asin(sqrt(2) * error / abs(x)) for x in z)
            turn = phase(z[1] * z[0].conjugate())
            lift = turn + 2 * pi * round((duration * gap - turn) / (2 * pi))
            assert abs(lift - duration * gap) + radius < 0.3
            lower.append((lift - radius) / gap)
            upper.append((lift + radius) / gap)
        reads.append((max(lower), min(upper)))
    result = []
    for b in reads[1:]:
        s = reads[0]
        result.append(
            [floor(1e10 * b[0] / s[1]) / 1e10, ceil(1e10 * b[1] / s[0]) / 1e10]
        )
    return result


def compare():
    points = {(u, v): p for u, v, *p in json.loads(CHART.read_bytes())}
    shell = json.loads(SHELL.read_bytes())
    hands = json.loads(HANDS.read_bytes())
    sample = json.loads(SAMPLE.read_bytes())
    assert (
        shell["manifests"]
        == hands["manifests"]
        == sample["manifests_sha256"]
        == native.st.MANIFESTS
    )
    source = shell["source"]["spacetime"]
    credited, history = histories(sample, points, source["native_135_order"])
    geometry = source["chart_98"]["constant_curvature_witness"]
    k, R, scale = (
        geometry[s]
        for s in ("stereographic_k", "reference_radius", "central_length_scale")
    )
    center = source["smooth_geometry"]["chart_center"]

    def u_at(owner, v):
        xyz = points[owner, v][1:]
        return sum((a / 1000 - b) ** 2 for a, b in zip(xyz, center, strict=True)) / R**2

    s, n, h = [u_at(o, 0) for o in STATIONS]
    W = (h - s) * (1 + k * n) / ((n - s) * (1 + k * h))
    assert h < s < n < 1 and W < 0
    branches = {}
    for beta in (1, 1.5):

        def excess(u):
            return 2 * beta * k * u / (1 + k * u)

        def relative_ppb(u):
            return (
                1e9
                * 2
                * beta
                * k
                * (u - s)
                / ((1 + k * u) * (1 + k * s) * (1 + excess(s)))
            )

        def p_over_rho(u):
            return (-1 + 2 * beta * (1 - k * u) / (1 + k * u) / (1 + excess(u))) / 3

        # Positive beta gives monotone lapse and decreasing pressure on the ball.
        assert 0 < p_over_rho(1) <= p_over_rho(0) < 1
        minimum_spacelike, minimum_timelike = float("inf"), float("inf")
        times, spaces = 0, 0
        F_min = scale / (1 + 4 * k)
        N_max = 1 + excess(4)
        for a, b in combinations(points, 2):
            x, y = points[a], points[b]
            dt = y[0] - x[0]
            d = hypot(*(j - i for i, j in zip(x[1:], y[1:], strict=True)))
            if a in credited[b] or b in credited[a]:
                assert (a in credited[b]) == (dt > 0)
                minimum_timelike = min(minimum_timelike, (abs(dt) - scale * d) / 1000)
                times += 1
            else:
                minimum_spacelike = min(
                    minimum_spacelike, (F_min * d - N_max * abs(dt)) / 1000
                )
                spaces += 1
        assert (
            minimum_spacelike > 0
            and minimum_timelike > 0
            and (times, spaces) == (2299, 2454)
        )
        assert abs(relative_ppb(h) - W * relative_ppb(n)) < 1e-12
        branches[str(beta)] = dict(
            near_minus_sender_ppb=relative_ppb(n),
            held_minus_sender_ppb=relative_ppb(h),
            pressure_over_density_center_and_boundary=[p_over_rho(0), p_over_rho(1)],
            timelike=times,
            spacelike=spaces,
            minimum_global_cone_slacks_chart_units=[
                minimum_timelike,
                minimum_spacelike,
            ],
        )
    marks = hands["level202"]["detected_current_marks"]
    panels = hands["qualified_clock_gain_readers"]["level202"]
    shots = hands["simulated_shots_per_quadrature"]
    error = sqrt(log(2 * 2 * len(panels) * 3 * 2 * 4 / 0.01) / (2 * shots))
    tests = {}
    for arm, data in panels.items():
        near, held = rate_bins(data["raw_quadrature_counts"], marks, shots, error)
        assert near == data["near_over_sender"] and held == data["held_over_sender"]
        prediction = [1 + W * (x - 1) for x in reversed(near)]
        overlap = max(held[0], prediction[0]) <= min(held[1], prediction[1])
        assert overlap == (arm == "reference")
        tests[arm] = dict(
            near=near, predicted_held=prediction, observed_held=held, overlap=overlap
        )
    split = abs(
        branches["1.5"]["held_minus_sender_ppb"]
        - branches["1"]["held_minus_sender_ppb"]
    )
    return dict(
        release=shell["release"],
        manifests_sha256=shell["manifests"],
        inputs_sha256={
            p.name
            if p not in (SHELL, native.SAMPLE)
            else ("shell_readings" if p == SHELL else "central_material"): sha256(
                p.read_bytes()
            ).hexdigest()
            for p in (CHART, SHELL, HANDS, SAMPLE, native.SAMPLE)
        },
        order_and_domain=history,
        stationary_clock_hypothesis=dict(
            owners=STATIONS,
            radius=R,
            center=center,
            squared_radius_over_R2=[s, n, h],
            version_1_squared_radius_over_R2=[u_at(o, 1) for o in STATIONS],
            k=k,
            common_spatial_scale=scale,
            sectional_curvature=geometry["sectional_curvature"],
            held_weight=W,
            candidates=branches,
            held_separation_ppb=split,
        ),
        simulated_qualified_clock_tests=tests,
        terminal_outer_and_corrected_pulses=[
            i["hand_outbound_and_corrected_pulses"]
            for i in hands["level202"]["archive_hand_bookings"]
        ],
        native_hand_uses_signed_mark_seam=[
            i["signal_uses_same_enrolled_seam"]
            for i in hands["level202"]["archive_hand_bookings"]
        ],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable verification assertions")

    def verify(path, result):
        data = json.dumps(result, indent=2) + "\n"
        if args.write:
            path.write_text(data)
        elif path.read_text() != data:
            raise SystemExit(f"Recomputed comparison differs in {path.name}")

    if args.archive:
        owners = {p[0] for p in json.loads(CHART.read_bytes())}
        verify(SAMPLE, acquire(args.archive, owners))
    verify(RECEIPT, compare())
    print(
        "Verified source order, two Einstein interiors and five held clock comparisons."
    )
