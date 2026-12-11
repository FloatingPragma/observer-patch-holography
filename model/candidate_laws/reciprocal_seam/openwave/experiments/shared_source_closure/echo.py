"""Calibrate two local directions at each end of the native Level 1 call and reply."""

import argparse
from collections import deque
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from ...row_27.charged_wave_ranging import acquire as wave
from ...row_27.charged_wave_ranging import bearing, clock_reader as clock
from ....electric import CHARGE_THIRDS, swap_term

HERE = Path(__file__).resolve().parent
FACES = (1, 16)
B = 33


def require(test, message):
    if not test:
        raise ValueError(message)


def rounded_pair(E, ports, signs):
    return np.rint(wave.UNIT * E[list(ports)]).astype(np.int64) * signs[:, None]


def quiet_response(step, C, ports, signs, weights, age):
    E = np.zeros((len(C), weights.shape[1]))
    b = np.zeros((C.shape[1], weights.shape[1]))
    launch = C @ weights
    for t in range(age):
        wave.drive(E, launch, t, 1)
        step.step(E, b)
    return rounded_pair(E, ports, signs)


def beacon_pair(step, C, D, owner, primary, age):
    """Choose by local port and face index, using only the quiet calibration."""
    for other in np.flatnonzero(D[owner]):
        if other == primary:
            continue
        ports = (primary, int(other))
        signs = D[owner, list(ports)]
        matrix = quiet_response(step, C, ports, signs, np.eye(C.shape[1]), age)
        for f, g in combinations(range(C.shape[1]), 2):
            columns = matrix[:, [f, g]].T.tolist()
            determinant = bearing.determinant_interval(*columns)
            if determinant[0] <= 0 <= determinant[1]:
                continue
            weights = np.zeros((C.shape[1], 1))
            weights[[f, g], 0] = [2, -1]
            mixed = quiet_response(step, C, ports, signs, weights, age)[:, 0].tolist()
            try:
                check = bearing.direction(columns, mixed)
            except ValueError:
                continue
            if all(
                lo <= value <= hi
                for (lo, hi), value in zip(check["beacon_coefficients"], (2, -1))
            ):
                return dict(
                    ports=list(ports),
                    faces=[f, g],
                    calibration=columns,
                    determinant=determinant,
                    held_mixture=mixed,
                    mixture_coefficients=check["beacon_coefficients"],
                )
    return None


def reader(chart, C, D, step, source_sites):
    distances = {0: 0}
    queue = deque([0])
    while queue:
        v = queue.popleft()
        for edge in np.flatnonzero(D[v]):
            a, b = int(chart.seam_a[edge]), int(chart.seam_b[edge])
            u = b if a == v else a
            if u not in distances:
                distances[u] = distances[v] + 1
                queue.append(u)
    far_port = wave.outward_readers(chart)[1]
    zero_rank = int(np.linalg.matrix_rank(C[np.flatnonzero(D[0])]))
    require(zero_rank == 1, "Original receiver has changed")
    rejected = []
    for owner in sorted(distances, key=lambda u: (distances[u], u)):
        ports = np.flatnonzero(D[owner])
        if owner in source_sites | {B, 74} or not np.any(C[ports, FACES[0]]):
            continue
        if np.linalg.matrix_rank(C[ports]) < 2:
            rejected.append([owner, "rank below two"])
            continue

        def local_slot(e):
            return int(
                chart.seam_slot[e] if chart.seam_a[e] == owner else chart.seam_back[e]
            )

        for j in sorted(ports, key=local_slot):
            peer = int(chart.seam_b[j] if chart.seam_a[j] == owner else chart.seam_a[j])
            if not C[j, FACES[0]] or peer in source_sites | {B, 74}:
                continue
            prim = [int(j), far_port]
            try:
                pilots = [wave.calibrate(step, C, prim, i) for i in (0, 1)]
            except (StopIteration, AssertionError):
                continue
            ages = [
                next(
                    k
                    for k in range(wave.WINDOW - 1, wave.APPOINTMENTS)
                    if wave.recognizes(
                        pilots[i]["quiet_pilot"][: k + 1], pilots[i]["signature"], 1
                    )
                )
                for i in (0, 1)
            ]
            banks = [
                beacon_pair(step, C, D, station, prim[i], ages[1 - i])
                for i, station in enumerate((owner, B))
            ]
            if all(banks):
                return owner, peer, prim, pilots, banks, distances[owner], rejected
        rejected.append([owner, "no resolved two-ended timed aperture"])
    raise ValueError("No eligible station on the existing call face")


def echo_pairs(
    step, C, D, initial, stations, mounts, events, polarity, wait_changed, traces
):
    """Acquire the simultaneous second ports and bind each to its first-port tape."""
    E = np.repeat(initial[:, None], 3, axis=1).astype(float)
    b = np.zeros((C.shape[1], 3))
    _, heard, release, returned = events
    marks = [None, None]
    for t in range(wave.APPOINTMENTS + 1):
        for i, (owner, mount) in enumerate(zip(stations, mounts)):
            shift = 1 - i
            ports = mount["ports"]
            signs = D[owner, ports]
            pairs = rounded_pair(E[:, shift : shift + 2], ports, signs)
            require(
                pairs[0].tolist() == [int(signs[0]) * x for x in traces[i][t]],
                "Second port belongs to a different trial",
            )
            if t == (returned, heard)[i]:
                marks[i] = (pairs[:, 1] - pairs[:, 0]).tolist()
        wave.drive(E[:, 1:], C[:, FACES[0], None], t, polarity)
        if release is not None:
            wave.drive(E[:, 2:], C[:, FACES[1], None], t - release, -polarity)
            if wait_changed and t == release + 1:
                continue
        step.step(E, b)
    return marks


def run(ldc, archive):
    chart, C, D, seam, source_face, _, event, Stepper = wave.pinned_geometry(
        ldc, archive
    )
    step = Stepper(chart)
    source_sites = {10, 11, 13, 75, 76, 77}
    a, peer, prim, pilots, mounts, distance, rejected = reader(
        chart, C, D, step, source_sites
    )
    stations = [a, B]
    # The neutral material hands live on these two distinct enrolled contacts.
    for j, expected in zip(prim, [(a, peer), (B, 74)]):
        require(
            set(expected) == {int(chart.seam_a[j]), int(chart.seam_b[j])},
            "Incorrect hand mount",
        )
    for start in [(0, 4), (4, 0)]:
        term = swap_term(*start)
        require(
            (term.left, term.right) == start[::-1]
            and term.flux == 0
            and CHARGE_THIRDS[start[0]] == CHARGE_THIRDS[start[1]] == 0,
            "Charged clock hand",
        )
    rng = np.random.default_rng(271312)
    results = []
    # A seed exercises the hands' resolvability. Each hand reports its own two
    # quadratures on replicas. The exposure per booking is supplied by the apparatus.
    settings = [(s, c, 1, True, False) for s in (10, 13) for c in (False, True)]
    settings += [
        (10, False, -1, True, False),
        (10, False, 1, False, False),
        (10, False, 1, True, True),
    ]
    hand_queries = 2 * clock.CHECKPOINTS * (len(settings) - 1) * 2
    for s, c, sign, reply, delayed in settings:
        initial = wave.survey.balanced_field(chart, D, seam) + C[:, source_face]
        initial[seam] += 3 * int(s == 13) + (3 if s == 10 else -3) * int(c)
        events, at_b, at_a, _ = wave.trial(
            step, C, prim, initial, pilots, 0, 1, sign, delayed, reply
        )
        marks = echo_pairs(
            step, C, D, initial, stations, mounts, events, sign, delayed, [at_a, at_b]
        )
        coords = [
            bearing.direction(m["calibration"], pair)["beacon_coefficients"]
            if pair is not None
            else None
            for m, pair in zip(mounts, marks)
        ]
        hands = []
        if reply:
            require(all(v is not None for v in events), "Lost call or authorized reply")
            for start, end, origin in [
                (0, events[3], 0.37),
                (events[1], events[2], 1.1),
            ]:
                bank = clock.hand_counts(
                    start, end, 0.8, origin, clock.CHECKPOINTS, rng
                )
                hands.append(
                    dict(
                        banks=bank,
                        interval=clock.outward(clock.elapsed(bank, hand_queries)),
                    )
                )
        else:
            require(events[2:] == [None, None] and marks[0] is None, "Phantom return")
        results.append(
            dict(
                source=s,
                crossed=c,
                polarity=sign,
                reply=reply,
                delayed=delayed,
                events=events,
                marks=marks,
                coefficients=coords,
                local_hands=hands,
            )
        )
    standard = results[0]
    deviations = []
    for candidate in results[:4]:
        require(
            candidate["events"] == standard["events"],
            "Source-dependent arrival resolved",
        )
        deviations.extend(
            abs(x - y)
            for a, b in zip(candidate["marks"], standard["marks"])
            for x, y in zip(a, b)
        )
    require(max(deviations) <= 2, "Source-dependent bearing resolved")
    require(
        all(
            abs(x + y) <= 2
            for a, b in zip(results[4]["marks"], standard["marks"])
            for x, y in zip(a, b)
        ),
        "Polarity control failed",
    )
    require(
        results[-1]["events"][3] == standard["events"][3] + 1
        and results[-1]["local_hands"][0]["interval"][0]
        > standard["local_hands"][0]["interval"][1],
        "The home hand failed to resolve the delayed return",
    )
    changed = Stepper(chart, area_rule="unit")
    changed_pilots = [wave.calibrate(changed, C, prim, i) for i in (0, 1)]
    initial = wave.survey.balanced_field(chart, D, seam) + C[:, source_face]
    events, at_b, at_a, _ = wave.trial(
        changed, C, prim, initial, changed_pilots, 0, 1, 1, False, True
    )
    require(all(t is not None for t in events), "Changed pilot missed its reply")
    marks = echo_pairs(
        changed, C, D, initial, stations, mounts, events, 1, False, [at_a, at_b]
    )
    turned = [
        bearing.determinant_interval(before, after)
        for before, after in zip(standard["marks"], marks, strict=True)
    ]
    require(
        all(lo > 0 or hi < 0 for lo, hi in turned),
        "Changed propagation gave an unresolved direction",
    )
    return dict(
        release="20261203-electric-seams-v1",
        manifest_sha256=event["manifest_sha256"],
        archive_sha256=event["archive_sha256"],
        collider_lf_sha256=wave.PIN,
        observers=stations,
        hand_peers=[peer, 74],
        move_in_enrolled_links=distance,
        rejected_before_selection=rejected,
        mounts=mounts,
        hand_seed=271312,
        clock_counter_scope="seeded draw on calibrated neutral dimer, 0.8 rad per booking",
        max_placement_difference_in_counter_divisions=max(deviations),
        trials=results,
        unit_face_weight_control=dict(
            events=events,
            marks=marks,
            determinant_against_native=turned,
            protocol="Same ports and signed launch, quiet recognition calibrated on changed field step",
        ),
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--collider", type=Path, required=True)
    cli.add_argument("--archive", type=Path, required=True)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = run(args.collider, args.archive)
    if args.verify:
        require(
            result == json.loads((HERE / "echo.json").read_text()),
            "Echo receipt differs",
        )
        print(
            "Verified both native directional apertures, seven optical trials and local clock controls."
        )
    else:
        print(json.dumps(result, indent=2))
