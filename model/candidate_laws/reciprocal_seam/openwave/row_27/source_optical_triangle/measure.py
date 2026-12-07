"""Predict a source-shell optical triangle from two clocks and test two native return arms."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import acos, asin, dist, hypot, sqrt
from copy import deepcopy
from pathlib import Path

import sympy as sp

from ....electric import CHARGE_THIRDS, ElectricField, swap_term
from ...row_26.guard_reconstruction import reservoir as res
from ...row_26.instrumented_survey.autonomous import phase_table
from ...row_26.paired_clock_chart import replay as pc
from ...row_26.shell_mass.observer_metric import measure as shell
from ..marked_front.measure import charts

HERE = Path(__file__).resolve().parent
OUT = HERE / "readings.json"
INFO = pc.HERE.parent / "guard_reconstruction/sphere-transfer.json"
PARK = (
    (1597173370, 1597173371, 1597173369),
    (1597173355, 1597173353, 1597173358),
    (1597173359, 1597173356),
)
LOOP = (
    pc.SOURCE,
    1597173351,
    1597173348,
    1597170328,
    1597170352,
    1597170308,
    1597173320,
    1597173323,
    1597173322,
    1597173369,
    1597173371,
    1597173370,
)
ANCHOR, SPARE = 1597170328, 1597170331
# Different response loops, both confined away from the sender head. The near
# station's shortest private alternative is used; the far loop also passes near.
REPLIES = (
    (
        1597173354,
        1597173355,
        1597173352,
        1597173364,
        1597173367,
        1597173366,
        1597173372,
        1597173375,
        1597173373,
        1597173365,
    ),
    (1597173357, 1597173354, 1597173355, 1597173353, 1597173358, 1597173359),
)
HEADS = pc.HEADS
SHUTTER = HERE.parent / "optical_transfer/face-probe.json"


def optics():
    points = {(u, v): p for u, v, _, *p in json.loads(shell.CHART.read_bytes())}
    model = json.loads(shell.SHELL.read_bytes())["source"]["spacetime"]
    witness = model["chart_98"]["constant_curvature_witness"]
    center = model["smooth_geometry"]["chart_center"]
    k, R, C = [
        witness[s]
        for s in ("stereographic_k", "reference_radius", "central_length_scale")
    ]
    xyz = [
        tuple(x / 1000 - a for x, a in zip(points[owner, 0], center, strict=True))
        for owner in shell.STATIONS
    ]
    S, N, H = xyz
    u = [(hypot(*p) / R) ** 2 for p in xyz]
    r = dist(S, H) / dist(S, N)
    assert max(u) < 1
    # Genuine time-of-flight enclosure for every exterior of the certified cutoff class.
    # Inside the ball, the short optical geodesic stays in its geodesically convex
    # spherical cap. Any outside competitor must pay a Euclidean detour.
    multiplier = (1 + 4 * k) * (1 + 16 * k / (1 + 4 * k))
    for target in (N, H):
        d = dist(S, target)
        clearance = R - max(hypot(*S), hypot(*target))
        assert sqrt(d * d + 4 * clearance**2) > multiplier * d
    lower, upper = r / multiplier, r * multiplier

    def prediction(beta):
        lam = k * (1 + 2 * beta)
        rate = (1 + lam * u[1]) * (1 + k * u[0]) / ((1 + lam * u[0]) * (1 + k * u[1]))
        # 2nd station fixes the nonlinear optical parameter without reading the held return.
        measured = rate * (1 + k * u[1]) / (1 + k * u[0])
        recovered = (measured - 1) / (u[1] - measured * u[0])
        assert abs(lam - recovered) < 3e-15

        def length(j):
            c = recovered / (R * R)
            sin_half = (
                sqrt(c)
                * dist(S, xyz[j])
                / sqrt((1 + recovered * u[0]) * (1 + recovered * u[j]))
            )
            return C * asin(sin_half) / sqrt(c)

        def tangent(j):
            d = dist(S, xyz[j]) ** 2
            return [
                (1 + recovered * u[0]) * (b - a) + recovered * d * a / R**2
                for a, b in zip(S, xyz[j])
            ]

        a, b = tangent(1), tangent(2)
        angle = acos(sum(x * y for x, y in zip(a, b)) / (hypot(*a) * hypot(*b)))
        ratio = length(2) / length(1)
        assert lower < ratio < upper
        return {
            "near_rate": rate,
            "recovered_optical_parameter": recovered,
            "held_over_near_radar": ratio,
            "bearing_between_rays_rad": angle,
            "two_sender_round_trips": [
                2 * (1 + lam * u[0]) / (1 + k * u[0]) * length(j) for j in (1, 2)
            ],
        }

    profiles = {str(beta): prediction(beta) for beta in (1, 1.5)}
    apparatus = json.loads(shell.HANDS.read_bytes())["qualified_clock_gain_readers"][
        "level202"
    ]

    def rate(beta):
        return (1 + 2 * beta * k * u[1] / (1 + k * u[1])) / (
            1 + 2 * beta * k * u[0] / (1 + k * u[0])
        )

    physically_allowed = [rate(0.5), rate(2)]
    accepts = {
        name: max(bounds["near_over_sender"][0], physically_allowed[0])
        <= min(bounds["near_over_sender"][1], physically_allowed[1])
        for name, bounds in apparatus.items()
    }
    assert accepts == {name: name == "reference" for name in apparatus}
    return dict(
        near_clock_allowed_by_nonnegative_DEC=physically_allowed,
        native_near_panel_compatible=accepts,
        source_coordinates_centered=xyz,
        stereographic_k=k,
        reference_radius=R,
        scale=C,
        charts=profiles,
        all_nonnegative_DEC_radar_bounds=[lower, upper],
        source_clock_half_error_needed_for_range_exclusion=4
        * (1 - upper)
        / (1 + upper),
        named_scope="Stationary version-zero sites and common direct null flights",
    )


def amounts(key):
    stocks = dict(key[0])
    return tuple(
        CHARGE_THIRDS[stocks.get(b, 4)] - CHARGE_THIRDS[stocks.get(a, 4)]
        for a, b in HEADS
    )


def source_and_ports(sample):
    graph, edges, faces = charts(sample)

    def at(u):
        return dict.fromkeys(graph[u].values())

    info = json.loads(INFO.read_bytes())["level202"]
    work, pairs = res.experiment(
        info, at, pc.booking(info["roles"]), pc.neighbourhood(info["roles"][2], at, 8)
    )
    assert (
        next(r for r in work["reservoirs"] if r["reservoir_degree"] == 2)["total_work"]
        == "8"
    )
    steps = []
    for path in PARK:
        swaps = list(zip(path, path[1:]))
        steps.extend(swaps + swaps[-2::-1] if len(swaps) > 1 else swaps)
    assert all(v in at(u) for u, v in steps)

    def setup(wave):
        for edge in steps:
            wave = res.stroke(wave, edge, res.exchange)
        return wave

    def net(wave):
        return sum(res.energy(wave, at).values())

    gains = Counter()
    with_reference = Counter()
    prepared_work = set()
    rework = set()
    at_launch = set()
    families = set()
    loop_costs = set()
    loop_differentials = set()
    signed_fluxes = set()
    assert set(LOOP).isdisjoint(u for pair in HEADS[1:] for u in pair)

    def winding(wave, direction, loop=LOOP, anchor=ANCHOR, spare=SPARE):
        seq = loop if direction == 1 else tuple(reversed(loop))
        p = seq.index(anchor)
        seq = seq[p:] + seq[:p]
        tour = list(zip(seq, seq[1:] + seq[:1]))
        shoulder = (anchor, spare)
        assert all(b in at(a) for a, b in [*tour, shoulder])
        for pair in [*tour, shoulder, *reversed(tour), shoulder]:
            wave = res.stroke(wave, pair, res.exchange)
        return wave

    def check_winding(before, after, orientation, loop=LOOP):
        step = tuple(zip(loop, loop[1:] + loop[:1]))
        for (stock, raw, collar), amp in before.items():
            (new,) = [key for key in after if key[0] == stock and key[2] == collar]
            assert after[new] == amp
            field = Counter(dict(raw))
            measured = (
                dict(new[1]).get(tuple(sorted(step[0])), 0)
                - field[tuple(sorted(step[0]))]
            )
            forward = measured * (1 if step[0][0] < step[0][1] else -1)
            assert abs(forward) == 1
            if loop == LOOP:
                signed_fluxes.add((orientation, forward))
            for a, b in step:
                field[tuple(sorted((a, b)))] += forward * (1 if a < b else -1)
            assert {e: i for e, i in field.items() if i} == dict(new[1])

    reply_checks = set()

    def free(wave, n):
        evolved = Counter()
        for (stocks, raw, collars), amp in wave.items():
            old = dict(raw)
            f = ElectricField(edges, {e: v for e, v in raw if e in edges}, faces=faces)
            if len(collars) == 3:
                for i, value in collars[-1]:
                    f._magnetic[faces[i]] = value
                collars = collars[:2]
            for _ in range(n):
                f.step()
            new = {**old, **{e: f.read(*e) for e in edges}}
            magnetic = tuple((i, x) for i, x in enumerate(f._magnetic.values()) if x)
            evolved[res.seal(dict(stocks), new, (*collars, magnetic))] += amp
        return evolved

    for first, changed in pairs.values():
        q, r = setup(first), setup(changed)
        for wave in (q, r):
            inverse = wave
            for edge in reversed(steps):
                inverse = res.stroke(inverse, edge, res.exchange)
            assert inverse == (first if wave is q else changed)
        prepared_work.add(net(r) - net(q))
        for orient in (1, -1):
            qloop, rloop = winding(q, orient), winding(r, orient)
            check_winding(q, qloop, orient)
            check_winding(r, rloop, orient)
            loop_costs.add((orient, net(qloop) - net(q), net(rloop) - net(r)))
            loop_differentials.add(net(rloop) - net(qloop))
            if orient == 1:
                qf, rf = free(qloop, 2), free(rloop, 2)
                before = net(rf) - net(qf)
                for j, ring in enumerate(REPLIES):
                    # The quiet spectator adjacent to the reply head carries a different
                    # charge in every retained material branch after pilot installation.
                    anchor, spare = (
                        (1597173355, 1597173353),
                        (1597173359, 1597173356),
                    )[j]
                    qr = winding(qf, 1, ring, anchor, spare)
                    rr = winding(rf, 1, ring, anchor, spare)
                    check_winding(qf, qr, 1, ring)
                    check_winding(rf, rr, 1, ring)
                    after = net(rr) - net(qr)
                    last = net(free(rr, 1)) - net(free(qr, 1))
                    reply_checks.add((j, before, after, last))
        at_launch.add(
            net(res.stroke(r, HEADS[0], res.exchange))
            - net(res.stroke(q, HEADS[0], res.exchange))
        )
        rework.add((net(q) - net(first), net(r) - net(changed)))
        assert len(q) == len(r) == 16
        for wave, other in ((first, changed), (q, r)):
            common = set()
            for key in wave:
                # Same fields, signed collars and real detector transfer; the other arm
                # keeps a vacancy at the guard rather than its compensating reservoir.
                (partner,) = [
                    p for p in other if p[1:] == key[1:] and amounts(p) == amounts(key)
                ]
                assert wave[key] == other[partner]
                common.add(partner)
                bucket = with_reference if wave is q else gains
                bucket[amounts(key)] += 1
                if wave is q:
                    for initial in (key, partner):
                        stocks = dict(initial[0])
                        labels = tuple(
                            (stocks.get(a, 4), stocks.get(b, 4)) for a, b in HEADS
                        )
                        families.add((initial[1], labels))
            assert common == set(other)
    assert prepared_work == loop_differentials == {Q(8)} and at_launch == {Q(31, 4)}
    assert reply_checks == {(0, Q(8), Q(8), Q(8)), (1, Q(8), Q(8), Q(8))}
    assert sorted(x[1] for x in signed_fluxes) == [-1, 1]

    return (
        graph,
        edges,
        faces,
        families,
        dict(
            source_work_at_receipt_after_reply_and_return=[
                [j, str(v), str(w), str(z)] for j, v, w, z in sorted(reply_checks)
            ],
            loop_traversal=LOOP,
            spare_contact=(ANCHOR, SPARE),
            swaps_per_winding=2 * len(LOOP) + 2,
            energy_of_winding_by_polarity_and_source=[
                [s, str(a), str(b)] for s, a, b in sorted(loop_costs)
            ],
            work_difference_after_either_stock_restoring_winding=list(
                map(str, loop_differentials)
            ),
            measured_oriented_winding_current=[list(v) for v in sorted(signed_fluxes)],
            distinct_unstaged_charge_patterns=len(gains),
            guard_work_after_actual_launch=list(map(str, sorted(at_launch))),
            matched_inputs=sum(gains.values()),
            staged_contacts=steps,
            intact_charge_steps={str(k): v for k, v in gains.items()},
            prepared_charge_steps={str(k): v for k, v in with_reference.items()},
            closures_ready_before=sum(v for k, v in gains.items() if all(k)),
            closures_ready_after=sum(v for k, v in with_reference.items() if all(k)),
            guard_work_after_pilot_installation=list(map(str, sorted(prepared_work))),
            installation_work_in_each_matched_source_pair=[
                [str(x), str(y)] for x, y in sorted(rework)
            ],
            distinct_source_fields_and_actual_gate_stocks=len(families),
        ),
    )


def native(sample):
    graph, edges, faces, families, report = source_and_ports(sample)
    # Retain the explicit first four read schedules; the comparison is algebraic in
    # arbitrary common initial flux, so equivalent paired stocks and fields share records.
    monitors = [(pc.SOURCE, v) for v in graph[pc.SOURCE].values()]

    def observe(
        edge,
        amount,
        background=(),
        window=5,
        actual=None,
        ring_list=faces,
        seam_list=edges,
    ):
        field = ElectricField(seam_list, dict(background), faces=ring_list)
        base = ElectricField(seam_list, dict(background), faces=ring_list)
        u, v = edge
        # Select a native charge pair with this measured transfer. Only the charge
        # difference enters a signed flux swap. Staged circuit holds these stocks fixed
        # between interrogation and the receiving station's conditional reply.
        x, y = actual or next(
            (a, b)
            for a, q in enumerate(CHARGE_THIRDS)
            for b, r in enumerate(CHARGE_THIRDS)
            if r - q == amount
        )
        assert CHARGE_THIRDS[y] - CHARGE_THIRDS[x] == amount
        field.apply_term(u, v, swap_term(x, y, field.read(u, v)))
        result = []
        for _ in range(window + 1):
            result.append(
                tuple(field.read(*p) - base.read(*p) for p in (*HEADS, *monitors))
            )
            field.step()
            base.step()
        return result

    # Reciprocity and delayed reply are tested on the local responses at both ends.
    unit = [observe(p, 1) for p in HEADS]
    front = next(t for t, r in enumerate(unit[0]) if r[1] and r[2])
    reverse = [next(t for t, r in enumerate(unit[j]) if r[0]) for j in (1, 2)]
    assert front == 2 and reverse == [2, 2]
    # A separate parked copy provides an autonomous local phase hand on the same
    # sender's seam, with a single surveyed autonomous six-cycle and no external exposure.
    cycle = next(
        f
        for f in faces
        if len(f) == 6
        and any({a, f[(i + 1) % 6]} == set(HEADS[0]) for i, a in enumerate(f))
    )
    ed = list(zip(cycle, cycle[1:] + cycle[:1]))
    hand = ElectricField(ed, {e: 1 for e in ed}, faces=[cycle])
    start = hand.read(*HEADS[0])
    previous = Q(1)
    marks = []
    for t in range(7):
        now = hand.read(*HEADS[0]) / start
        marks.append(phase_table(6)[previous, now])
        previous = now
        hand.step()
    assert marks == list(range(7))
    # Directly reproduce all distinct enrolled baseline fields/amplitudes at relevant
    # appointments and execute the local conditional reply only after the received tag.
    bins = Counter()
    for background, labels in families:
        amps = tuple(CHARGE_THIRDS[y] - CHARGE_THIRDS[x] for x, y in labels)
        baseline = tuple((p, v) for p, v in background if p in edges)
        sent = observe(HEADS[0], amps[0], baseline, 2, actual=labels[0])
        assert all(sent[t][j] == 0 for t in range(front) for j in (1, 2))
        assert all(sent[front][j] == amps[0] * unit[0][front][j] != 0 for j in (1, 2))
        for j, lag in ((1, 0), (2, 0), (2, 1)):
            turn = front + lag
            # Freeze the entire pre-turn field and stocks across twins. Linear kicks
            # propagate the reply independently of their common launched signal.
            outgoing = ElectricField(edges, dict(baseline), faces=faces)
            u, v = HEADS[0]
            outgoing.apply_term(u, v, swap_term(*labels[0], outgoing.read(u, v)))
            for _ in range(turn):
                outgoing.step()
            sham = deepcopy(outgoing)
            u, v = HEADS[j]
            outgoing.apply_term(u, v, swap_term(*labels[j], outgoing.read(u, v)))
            first = None
            for t in range(turn, turn + 3):
                vector = tuple(outgoing.read(*p) - sham.read(*p) for p in monitors)
                if first is None and any(vector):
                    first = t
                    assert vector == tuple(amps[j] * q for q in unit[j][t - turn][3:])
                outgoing.step()
                sham.step()
            assert first == turn + 2
            bins[j, lag, marks[first] - marks[0]] += 1

    closures = {}
    cycle_edges = list(zip(LOOP, LOOP[1:] + LOOP[:1]))
    for sign in (-1, 1):
        relative = ElectricField(edges, {e: sign for e in cycle_edges}, faces=faces)
        assert not any(relative.divergence().values())
        rows = []
        for t in range(5):
            rows.append([relative.read(*p) for p in HEADS])
            relative.step()
        assert rows[0][1:] == rows[1][1:] == [0, 0] and rows[2][1:] == [
            Q(sign, 81),
            Q(-sign, 81),
        ]
        closures[str(sign)] = [list(map(str, r)) for r in rows]
    return_windings = []
    for ring in REPLIES:
        assert set(ring).isdisjoint(HEADS[0])
        links = list(zip(ring, ring[1:] + ring[:1]))
        f = ElectricField(edges, {e: 1 for e in links}, faces=faces)
        assert f.read(*HEADS[0]) == 0 and not any(f.divergence().values())
        f.step()
        first = f.read(*HEADS[0])
        assert first
        return_windings.append(
            dict(
                loop=ring,
                first_per_unit_oriented_flux=str(first),
                sender_landmark=marks[front + 1],
            )
        )
    v1, v2 = [u[2][3:] for u in unit[1:]]
    assert v1 == tuple(-q for q in v2) and v1.count(0) == 1

    # Test exact polarimetric degeneracy for arbitrary time, on *this* fixed aperture.
    # Forward Krylov on integer Gram action. For a seam launch e, the driven magnetic
    # coordinate is D^T e, observed after any kicks through recorded rows of D.
    def signature(f, a, b):
        for i, u in enumerate(f):
            v = f[(i + 1) % len(f)]
            if (u, v) == (a, b):
                return 1
            if (v, u) == (a, b):
                return -1
        return 0

    D = sp.Matrix([[signature(f, *a) for f in faces] for a in edges])
    gram = D.T * D
    launchsum = sp.Matrix([sum(signature(f, *HEADS[j]) for j in (1, 2)) for f in faces])
    observe_rows = sp.Matrix([[signature(f, *p) for f in faces] for p in monitors])
    first_visible = None
    for power in range(len(faces)):
        if any(observe_rows * launchsum):
            first_visible = power
            break
        launchsum = gram * launchsum
    repair = json.loads(SHUTTER.read_bytes())["commissioned_controls"]["forward"]
    extra = tuple(repair["faces"][0])
    added = tuple(sorted(repair["commissioned_seam"]))
    assert added not in edges
    commissioned = [
        observe(HEADS[j], 1, ring_list=faces + [extra], seam_list=edges + [added])
        for j in (1, 2)
    ]
    first_vectors = []
    for trial in commissioned:
        t, vec = next((t, row[3:]) for t, row in enumerate(trial) if any(row[3:]))
        first_vectors.append((t, vec))
    rank = sp.Matrix([list(r) for _, r in first_vectors]).rank()
    assert rank == 2 and first_visible is None
    return dict(
        source_meter=report,
        booked_faces=len(faces),
        one_way_interrogation=front,
        one_way_return=reverse,
        sender_phase_marks=marks,
        hand_face=cycle,
        nonloading_winding_traces=closures,
        stock_restoring_replies=return_windings,
        raw_first_sender_vectors_per_unit_tag=[list(map(str, v)) for v in (v1, v2)],
        sender_seams_by_native_slot=monitors,
        retarded_far_reply=marks[5],
        prompt_radar_ratio="1",
        tested_front_groups={str(k): v for k, v in bins.items()},
        first_moment_distinguishing_near_plus_held_on_sender_ports=first_visible,
        opened_seam=added,
        opened_face=extra,
        first_earliest_vectors_with_added_face=[
            [t, list(map(str, v))] for t, v in first_vectors
        ],
        opened_vector_rank=rank,
        checked_moments=len(faces) if first_visible is None else first_visible + 1,
    )


def run(archive=False):
    sample = json.loads(shell.SAMPLE.read_bytes())
    if archive:
        owners = sorted({u for u, *_ in json.loads(shell.CHART.read_bytes())})
        assert shell.acquire(shell.native.st.DEFAULT, owners) == sample
    return dict(
        release=sample["release"],
        manifests_sha256=sample["manifests_sha256"],
        inputs_sha256={
            str(p.relative_to(shell.HERE.parents[3])): sha256(
                p.read_bytes()
            ).hexdigest()
            for p in (
                shell.CHART,
                shell.SHELL,
                shell.HANDS,
                shell.SAMPLE,
                INFO,
                SHUTTER,
            )
        },
        held_metric_prediction=optics(),
        measured=native(sample),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", action="store_true")
    ap.add_argument("--write", action="store_true")
    flags = ap.parse_args()
    if not __debug__:
        raise SystemExit("Use normal Python with assertions")
    result = json.dumps(run(flags.archive), indent=2, allow_nan=False) + "\n"
    if flags.write:
        OUT.write_text(result)
    else:
        assert OUT.read_text() == result
    print("Verified source work, marked replies, observer clock and optical ruler.")
