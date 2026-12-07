"""Earliest marked responses along every enrolled face route from three disjoint local contacts."""

from collections import Counter
from fractions import Fraction as Q
from functools import cache
from copy import deepcopy
from hashlib import sha256
import argparse
import json
from math import acos, asin, dist, hypot, log, sqrt
from pathlib import Path

import numpy as np

from ..source_optical_triangle import measure as old
from ....clocks.audit import GAP, SWING, UNIT, pulse_probabilities
from ....electric import CHARGE_THIRDS, ElectricField, swap_term
from ...row_28.read_beacon_evidence import unwrap_clicks
from ...row_26.guard_reconstruction import reservoir as res

HERE = Path(__file__).resolve().parent
SAMPLE = HERE / "material.json"
OUT = HERE / "readings.json"
# Sender, inner-side target, other target. All six members are different.
HEADS = ((1597173358, 1597173353), (1597173356, 1597173345), (1597173371, 1597173369))
STATIONS = tuple(a for a, _ in HEADS)
DEPTH = 6


def edge(a, b):
    return tuple(sorted((a, b)))


def sides(face):
    return list(zip(face, face[1:] + face[:1]))


def chart(row):
    @cache
    def right_face(a, b):
        start = (a, b)
        ring = []
        for _ in range(6):
            ring.append(a)
            peers = [v for v, _ in row(b)]
            a, b = b, peers[(peers.index(a) + 1) % 3]
            if (a, b) == start:
                off = ring.index(min(ring))
                return tuple(ring[off:] + ring[:off])
        raise ValueError("Invalid physical face")

    def active(a, b):
        m = dict(row(a))[b]
        assert m == dict(row(b))[a]
        return m > 0

    mouths = tuple((STATIONS[0], v) for v, k in row(STATIONS[0]) if k)
    balls = []
    all_faces = set()
    for seed in (*HEADS, *mouths):
        reached = {edge(*seed)}
        front = reached.copy()
        layers = []
        for _ in range(DEPTH):
            available = {
                right_face(u, v) for a, b in front for u, v in ((a, b), (b, a))
            }
            live = {f for f in available if all(active(a, b) for a, b in sides(f))}
            all_faces.update(live)
            after = {edge(a, b) for f in live for a, b in sides(f)} - reached
            reached.update(after)
            front = after
            layers.append(set(after))
        balls.append(layers)
    return sorted(all_faces), mouths, balls


def acquire():
    samples = []
    for name, sha in old.shell.native.st.MANIFESTS.items():
        path = old.shell.native.st.DEFAULT / name / "manifest.json"
        assert sha256(path.read_bytes()).hexdigest() == sha
        raw = old.pc.mounted_rows(old.pc.DEFAULT, int(name.split("-r")[1]))
        at = old.pc.services(raw)
        selected = {}

        def row(u):
            if u not in selected:
                selected[u] = [(v, int(at(u).get(v, 0))) for v in raw(u)[0]]
            return selected[u]

        chart(row)
        samples.append([[u, selected[u]] for u in sorted(selected)])
    assert samples[0] == samples[1]
    return {
        "release": "20261203-electric-seams-v1",
        "manifests_sha256": old.pc.MANIFESTS,
        "rows": samples[0],
    }


def geometry(archive):
    rows = dict(archive["rows"])
    faces, mouths, balls = chart(lambda u: rows[u])
    paths = [
        {edge(*h): 0, **{e: k for k, front in enumerate(layer, 1) for e in front}}
        for h, layer in zip((*HEADS, *mouths), balls)
    ]
    edges = sorted({edge(a, b) for f in faces for a, b in sides(f)})

    def pulse(head, removed=None, magnitude=1, extra=()):
        field = ElectricField(
            edges, {head: Q(magnitude)}, faces=[f for f in faces if f != removed]
        )
        rows = []
        for _ in range(DEPTH + 1):
            rows.append(tuple(field.read(*p) for p in (*HEADS, *mouths, *extra)))
            field.step()
        return rows

    return faces, edges, mouths, paths, pulse


def front(table, index):
    return next((i for i, row in enumerate(table) if row[index]), None)


def transfer(faces, mouths, paths, pulse):
    unit = [pulse(h) for h in HEADS]
    first = [[front(t, j) for j in range(3)] for t in unit]
    limits = [[p.get(edge(*h)) for h in HEADS] for p in paths[:3]]
    assert first == [[0, 6, 3], [6, 0, 4], [3, 4, 0]]
    assert limits == [[0, 2, 3], [2, 0, 4], [3, 4, 0]]
    station_vectors = []
    for t in unit[1:]:
        at, vector = next((k, row[3:]) for k, row in enumerate(t) if any(row[3:]))
        station_vectors.append([at, list(map(str, vector))])
    energies = [[int(bool(Q(v))) for v in row] for _, row in station_vectors]
    assert energies == [[1, 1, 0], [0, 1, 1]]
    # At each inner layer enumerate all possible seams on a three-step path.
    internals = []
    for i in (1, 2):
        candidates = [
            a for a, k in paths[0].items() if k == i and paths[2].get(a) == 3 - i
        ]
        (sentinel,) = candidates
        assert set(sentinel).isdisjoint(v for h in HEADS for v in h)
        at = pulse(HEADS[0], extra=(sentinel,))
        assert (
            front(at, -1) == i
            and pulse(HEADS[0], magnitude=-1, extra=(sentinel,))[i][-1] == -at[i][-1]
        )
        internals.append([sentinel, i, str(at[i][-1])])
    shutters = []
    for f in faces:
        if set(HEADS[0]) <= set(f):
            table = pulse(HEADS[0], removed=f)
            shutters.append([f, str(table[2][1]), front(table, 2)])
    assert {Q(v) for _, v, _ in shutters} == {Q(1, 81), -Q(1, 81)}
    return dict(
        heads=HEADS,
        sender_ports=mouths,
        enabled_faces=faces,
        earliest_possible_influence=limits,
        first_private_responses=first,
        sender_first_port_vectors=station_vectors,
        polarity_blind_energy_support=energies,
        forced_far_sentinels=internals,
        sender_face_shutters=shutters,
    )


def local_clocks(first):
    # The stations are independent. Each phase zero is private, with fresh
    # quadrature preparations for every destructive measurement and each source arm.
    rng = np.random.default_rng(2026120727)
    n = 2**20
    offsets = [1.2, 3.6, 6.4]
    total_panels = 2 * 3 + 1
    stop = 13
    epsilon = sqrt(log(4 * total_panels * (stop + 1) / 0.01) / (2 * n))
    phase_error = asin(sqrt(2) * epsilon / SWING)

    def hand(zero, gain):
        probs = pulse_probabilities(zero + gain * np.arange(stop + 1), GAP)
        counts = rng.binomial(n, probs)
        angle = unwrap_clicks(counts, n)
        assert np.max(abs(counts / n - probs)) <= epsilon
        return counts.tolist(), [(b - angle[0]) / (GAP * UNIT) for b in angle]

    panels = []
    for arm in range(2):
        phases = []
        counts = []
        for zero in offsets:
            raw, read = hand(zero, 1)
            counts.append(raw)
            phases.append(read)
        near = first[0][1] + first[1][0]
        far = first[0][2] + first[2][0]
        half = 2 * phase_error / (GAP * UNIT)
        n1, f1 = phases[0][near], phases[0][far]
        ratio_interval = [(f1 - half) / (n1 + half), (f1 + half) / (n1 - half)]
        assert ratio_interval[0] < 0.5 < ratio_interval[1] < 0.51
        panels.append(
            dict(
                arm=arm,
                counts=counts,
                remote_elapsed_at_receipt=[phases[j][first[0][j]] for j in (1, 2)],
                far_clock_converted_and_direct_first=[phases[2][3], phases[2][4]],
                sender_near_far_waited_near=[n1, f1, phases[0][near + 1]],
                far_over_near=f1 / n1,
                simultaneous_ratio_interval=ratio_interval,
            )
        )
    fast, read = hand(offsets[2], 1.1)
    assert abs(read[6] - 6.6) < half and read[6] - half > 6 + half
    return dict(
        owners=STATIONS,
        seed=2026120727,
        shots_per_quadrature=n,
        phase_zero_offsets=offsets,
        panels=panels,
        gain_control_counts=fast,
        gain_control_six_bookings=read[6],
        phase_halfwidth_radians=phase_error,
        duration_halfwidth_pulse_units=half,
        clock_rule="One local native port-zero hand pulse per enrolled field update; independent matched clock copies.",
    )


def positions():
    pts = {(u, k): x for u, k, _, *x in json.loads(old.shell.CHART.read_bytes())}
    metric = json.loads(old.shell.SHELL.read_bytes())["source"]["spacetime"]
    w = metric["chart_98"]["constant_curvature_witness"]
    k = w["stereographic_k"]
    xyz = [np.array(pts[u, 0], dtype=float) / 1000 for u in STATIONS]
    center = metric["smooth_geometry"]["chart_center"]
    radius = w["reference_radius"]
    chord = dist(xyz[0], xyz[2]) / dist(xyz[0], xyz[1])
    a, b = xyz[1] - xyz[0], xyz[2] - xyz[0]
    angle = acos(np.dot(a, b) / (hypot(*a) * hypot(*b)))
    # For 0 <= cutoff <= 4 and 1/2 <= beta <= 2, the global
    # maximum-to-minimum optical factor is bounded by 1+20k.
    low, high = chord / (1 + 20 * k), chord * (1 + 20 * k)
    threshold = (12 * low - 6) / (1 + low)
    return dict(
        chart_positions=np.array(xyz).tolist(),
        radius_over_ball=[hypot(*(v - center)) / radius for v in xyz],
        euclidean_bearing_separation_rad=angle,
        global_cutoff_optical_ratio=[low, high],
        minimum_independent_additive_arm_error_to_reach_family=threshold,
    )


def material(edges, faces, geometry_mouths, pulse):
    g, _, _ = old.charts(json.loads(old.shell.SAMPLE.read_bytes()))

    def at(u):
        return dict.fromkeys(g[u].values())

    info = json.loads(old.INFO.read_bytes())["level202"]
    guard = info["roles"][2]
    work, pairs = res.experiment(
        info, at, old.pc.booking(info["roles"]), old.pc.neighbourhood(guard, at, 8)
    )
    reserve = next(
        r["reservoir"] for r in work["reservoirs"] if r["reservoir_degree"] == 2
    )
    endpoints = {u for pair in HEADS for u in pair}
    assert len(endpoints) == 6 and endpoints.isdisjoint(
        {guard, reserve, *at(guard), *at(reserve)}
    )
    test = (guard, 1597173359)
    assert test[1] in at(guard) and endpoints.isdisjoint(test)
    blocked = {v for u in endpoints | {guard, reserve} for v in (u, *at(u))}
    sharp_quiet = {
        u
        for u in g
        if all(
            dict(key[0]).get(u, 4) == 4
            for pair in pairs.values()
            for arm in pair
            for key in arm
        )
    }
    routes = old.pc.neighbourhood(test[1], at, 4)
    donors = sorted(
        sharp_quiet & set(routes) - blocked, key=lambda u: (len(routes[u]), u)
    )[:3]
    assert len(donors) == 3 and test[1] in sharp_quiet

    def install(wave, site, donors, routes):
        fresh = {}
        for (stocks, raw, collars), amp in wave.items():
            charge = Counter(dict(raw))
            s = dict(stocks)
            s.update({u: 1 for u in donors})
            s[site] = 6
            for u in donors:
                route = tuple(reversed(routes[u]))
                for a, b in zip(route, route[1:]):
                    charge[edge(a, b)] += 1 if a < b else -1
            div = Counter()
            for (a, b), v in charge.items():
                div[a] += v
                div[b] -= v
            assert all(
                div[u] == CHARGE_THIRDS[s.get(u, 4)] for u in div.keys() | s.keys()
            )
            fresh[res.seal(s, charge, collars)] = amp
        return fresh

    def net(wave):
        return sum(res.energy(wave, at).values())

    costs = set()
    checks = set()
    spectra = set()
    labels = set()
    branch_count = 0

    # The matched absolute fields evolve in common; retain the full magnetic
    # labels for the exchange-meter inner products when comparing a later booking.
    @cache
    def free_fields(raw, mag, n):
        fld = ElectricField(edges, {e: v for e, v in raw if e in edges}, faces=faces)
        for i, v in mag:
            fld._magnetic[faces[i]] = v
        for _ in range(n):
            fld.step()
        f = dict(raw)
        f.update({e: fld.read(*e) for e in edges})
        return tuple(sorted((e, v) for e, v in f.items() if v)), tuple(
            (i, v) for i, v in enumerate(fld._magnetic.values()) if v
        )

    def free(wave, n):
        result = {}
        for (stocks, raw, labels), amp in wave.items():
            f, b = free_fields(raw, labels[2] if len(labels) == 3 else (), n)
            result[stocks, f, (*labels[:2], b)] = amp
        return result

    injector = (1597173356, test[1])
    assert injector[1] in at(injector[0])
    send_routes = old.pc.neighbourhood(injector[0], at, 5)
    # Replacing a +1 colour with the -3 double requires four +1 references.
    send_donors = sorted(
        sharp_quiet & set(send_routes) - blocked, key=lambda u: (len(send_routes[u]), u)
    )[:4]
    assert len(send_donors) == 4
    background_fields = set()
    charged_cost = set()
    emitted = set()
    no_launch = set()
    for baseline, source in pairs.values():

        def delta(pair):
            return net(pair[1]) - net(pair[0])

        pair = baseline, source
        branch_count += len(baseline)
        launched = tuple(res.stroke(w, HEADS[0], res.exchange) for w in pair)
        for j, d in ((1, 6), (2, 3)):
            # A receiver books its disjoint full swap only after its private hit.
            received = tuple(free(w, d) for w in launched)
            reply = tuple(res.stroke(w, HEADS[j], res.exchange) for w in received)
            # Only electric changes are needed by the field clock. Absolute
            # fields outside the retained light cone may evolve in common.
            checks.add((j, delta(pair), delta(launched), delta(received), delta(reply)))
        for w, other in ((baseline, source),):
            for key, amp in w.items():
                s = dict(key[0])
                (p,) = [
                    p
                    for p in other
                    if p[1:] == key[1:]
                    and all(dict(p[0]).get(u, 4) == s.get(u, 4) for u in endpoints)
                    and all(
                        dict(p[0]).get(u, 4) == s.get(u, 4)
                        for u in set(dict(p[0])) | set(s)
                        if u not in (guard, reserve)
                    )
                ]
                assert other[p] == amp
                labels.add(tuple((s.get(a, 4), s.get(b, 4)) for a, b in HEADS))
        loaded = tuple(install(w, test[1], donors, routes) for w in pair)
        observed = tuple(res.stroke(w, test, res.repair_terms) for w in loaded)
        costs.add(
            (
                delta(pair),
                delta(loaded),
                delta(observed),
                net(loaded[0]) - net(baseline),
                net(loaded[1]) - net(source),
            )
        )
        for w in loaded:
            distn = Counter()
            for key, amp in w.items():
                s = dict(key[0])
                x, y = (s.get(u, 4) for u in test)
                for term in res.repair_terms(x, y):
                    distn[term.flux] += amp**2 * Q(term.amplitude) ** 2
            spectra.add((x, tuple(sorted(distn.items()))))
        parked = tuple(install(w, injector[0], send_donors, send_routes) for w in pair)
        background_fields.update(raw for _, raw, _ in parked[0])
        assert background_fields.issuperset(raw for _, raw, _ in parked[1])
        for w in parked:
            assert res.stroke(w, test, res.repair_terms) == w
        fired = tuple(res.stroke(w, injector, res.exchange) for w in parked)
        detected = tuple(res.stroke(w, test, res.repair_terms) for w in fired)
        charged_cost.add((delta(pair), delta(parked), delta(fired), delta(detected)))
        for arm in range(2):
            masses = Counter()
            for key, amp in parked[arm].items():
                s = dict(key[0])
                assert (s[injector[0]], s.get(injector[1], 4)) == (6, 4)
                (emission,) = res.exchange(6, 4, 0)
                assert emission.flux == 3 and emission.right == 6
                x = s.get(guard, 4)
                quiet = res.repair_terms(x, 4)
                assert len(quiet) == 1
                no_launch.add(quiet[0].flux)
                for term in res.repair_terms(x, emission.right):
                    masses[term.flux] += amp**2 * Q(term.amplitude) ** 2
            emitted.add((arm, tuple(sorted(masses.items()))))
    assert no_launch == {0} and emitted == {
        (0, ((0, Q(1)),)),
        (1, ((-3, Q(1, 2)), (0, Q(1, 2)))),
    }
    assert checks == {(1, Q(8), Q(8), Q(8), Q(8)), (2, Q(8), Q(8), Q(8), Q(8))}
    assert labels == {((1, 4), (1, 4), (4, 1))}
    assert spectra == {(4, ((0, Q(1)),)), (0, ((-3, Q(1, 2)), (0, Q(1, 2))))}
    native = pulse(test, magnitude=-3)
    conversions = [
        [front(native, j), str(native[front(native, j)][j])] for j in range(3)
    ]
    # The identical independent pilot is added both with and without a
    # registered conversion, keeping even a nonzero common background.
    for amp in (0, -3):
        pilot = pulse(HEADS[0], magnitude=-1)
        b = ElectricField(edges, {test: amp}, faces=faces)
        both = ElectricField(edges, {test: amp, HEADS[0]: -1}, faces=faces)
        for t in range(DEPTH + 1):
            assert tuple(both.read(*p) - b.read(*p) for p in HEADS) == pilot[t][:3]
            b.step()
            both.step()
    direct = pulse(injector, magnitude=3)
    charged = []
    for z in (0, -3):
        # The same physical local flight pilot is also the material fuel for
        # the paid source conversion. The no-launch sham has neither current.
        scatter = pulse(test, magnitude=z)
        both = ElectricField(edges, {injector: 3, test: z}, faces=faces)
        combined = []
        for t in range(DEPTH + 1):
            live = tuple(both.read(*h) for h in (*HEADS, *geometry_mouths))
            assert live == tuple(
                x + y for x, y in zip(direct[t], scatter[t], strict=True)
            )
            combined.append(live)
            both.step()
        first_far = front(combined, 2)
        first_panel = next(
            (t, list(map(str, row[3:])))
            for t, row in enumerate(combined)
            if any(row[3:])
        )
        charged.append(
            dict(
                conversion_current=z,
                far_first=first_far,
                far_flux=str(combined[first_far][2]),
                angular_panel=first_panel,
            )
        )
    assert [x["far_first"] for x in charged] == [4, 3]
    assert [x["angular_panel"] for x in charged] == [
        (1, ["-1/3", "1/3", "0"]),
        (1, ["-1/3", "0", "1/3"]),
    ]
    # Can a station read the scattered mark without learning a hidden birth
    # branch? Commission blank, ordinary and converted templates on the same
    # four registered openings, then test all absolute local observations.
    absolute = {kind: set() for kind in ("blank", "direct", "converted")}
    angles = {kind: set() for kind in absolute}
    for raw in background_fields:
        for kind, currents in (
            ("blank", ()),
            ("direct", ((injector, 3),)),
            ("converted", ((injector, 3), (test, -3))),
        ):
            b = ElectricField(edges, {e: q for e, q in raw if e in edges}, faces=faces)
            for (u, v), q in currents:
                b._put(u, v, b.read(u, v) + q)
            far_history = []
            local_history = []
            for t in range(5):
                far_history.append(b.read(*HEADS[2]))
                if t <= 1:
                    local_history.append(tuple(b.read(*h) for h in geometry_mouths))
                b.step()
            absolute[kind].add(tuple(far_history))
            angles[kind].add(tuple(local_history))

    def project(words, n):
        return set(w[:n] for w in words)

    earlier = project(absolute["blank"] | absolute["direct"], 4)
    later = project(absolute["direct"], 5)
    ordinary = project(absolute["blank"], 5)
    early_dist = min(
        max(abs(a - b) for a, b in zip(x, y, strict=True))
        for x in project(absolute["converted"], 4)
        for y in earlier
    )
    late_dist = min(
        max(abs(a - b) for a, b in zip(x, y, strict=True))
        for x in later
        for y in ordinary
    )
    angular_dist = min(
        max(
            abs(a - b)
            for i, j in zip(x, y, strict=True)
            for a, b in zip(i, j, strict=True)
        )
        for x in angles["converted"]
        for y in angles["direct"]
    )
    assert early_dist > 0 and late_dist > 0 and angular_dist > 0
    meters = dict(
        initial_field_families=len(background_fields),
        number_absolute_F_templates={
            name: len(words) for name, words in absolute.items()
        },
        minimum_Linfty_template_separation_early_late_angular=list(
            map(str, (early_dist, late_dist, angular_dist))
        ),
        absolute_F_templates={
            name: [list(map(str, w)) for w in sorted(words)]
            for name, words in absolute.items()
        },
    )
    # Delay only the material gate by one complete field update. The positive
    # converted branch then loses both the one-update lead and its first-angle switch.
    delayed = [
        [x + (scatter[t - 1][j] if t else Q(0)) for j, x in enumerate(row)]
        for t, row in enumerate(direct)
    ]
    assert front(delayed, 2) == 4 and delayed[1][3:] == list(direct[1][3:])
    # Threshold is fixed before selecting a source arm. At poorer sensitivity
    # the direct first mark is missed; interpreted travel times would change.
    threshold = Q(1, 3000)
    firsts = []
    for z in (0, -3):
        reemitted = pulse(test, magnitude=z)
        flux = [direct[t][2] + reemitted[t][2] for t in range(DEPTH + 1)]
        firsts.append(
            [
                next(t for t, v in enumerate(flux) if abs(v) >= r)
                for r in (threshold, Q(1, 1000))
            ]
        )
    assert firsts[0][0] == 4 and firsts[0][1] > 4 and firsts[1] == [3, 3]
    rng = np.random.default_rng(2026120703)
    bank = {}
    for arm, distn in sorted(emitted):
        keys, probs = zip(*distn, strict=True)
        currents = rng.choice(keys, 512, p=[float(p) for p in probs])
        bank[str(arm)] = {str(z): int(sum(currents == z)) for z in keys}
    tagged = dict(
        absolute_local_readers=meters,
        trials=bank,
        seed=2026120703,
        copies_per_source=512,
        far_threshold=str(threshold),
        moderate_and_degraded_thresholds=[str(threshold), "1/1000"],
        far_first_by_threshold=firsts,
        launch=injector,
        source_comparison=test,
        donor_routes=[send_routes[u] for u in send_donors],
        work_original_parked_injected_after_conversion=[
            list(map(str, c)) for c in sorted(charged_cost)
        ],
        probabilities_without_launch={"0": {"0": "1"}, "1": {"0": "1"}},
        probabilities_with_launch={
            str(arm): {str(z): str(q) for z, q in hist} for arm, hist in sorted(emitted)
        },
        branch_readings=charged,
        one_update_delayed_converter_far_first=front(delayed, 2),
        delayed_panel=list(map(str, delayed[1][3:])),
    )
    # Drive replies on the same clocked twin histories, exercising actual
    # stock swaps. A signal-only sham follows the same interactions until the
    # first private hit and omits only the receiver's return operation.
    returns = []
    sample_stocks = next(iter(labels))
    for j, wait in ((1, 0), (2, 0), (1, 1)):
        blank = ElectricField(edges, faces=faces)
        mark = deepcopy(blank)
        off = deepcopy(blank)
        u, v = HEADS[0]
        for f in (mark, off):
            f.apply_term(u, v, swap_term(*sample_stocks[0], f.read(u, v)))
        hit = returned = None
        for t in range(14):
            u, v = HEADS[j]
            if hit is None and mark.read(u, v) != blank.read(u, v):
                hit = t
            if hit is not None and t == hit + wait:
                mark.apply_term(u, v, swap_term(*sample_stocks[j], mark.read(u, v)))
            if returned is None and mark.read(*HEADS[0]) != off.read(*HEADS[0]):
                returned = t
            if returned is not None:
                break
            for f in (blank, mark, off):
                f.step()
        returns.append([j, wait, hit, returned])
    assert returns == [[1, 0, 6, 12], [2, 0, 3, 6], [1, 1, 6, 13]]
    return dict(
        conditional_local_replies=returns,
        launched_material_scattering=tagged,
        remote_input_stocks=next(iter(labels)),
        matched_branches=branch_count,
        guard=guard,
        reservoir=reserve,
        source_work_before_launch_after_launch_at_receipt_after_reply=[
            [j, *map(str, v)] for j, *v in sorted(checks)
        ],
        source_contact=test,
        donor_routes=[routes[u] for u in donors],
        differential_work_before_loading_after_loading_after_read_and_two_installation_costs=[
            list(map(str, c)) for c in sorted(costs)
        ],
        native_current_laws={
            str(s): [[v, str(p)] for v, p in distn] for s, distn in sorted(spectra)
        },
        remote_first_detections_given_conversion=conversions,
        single_pilot_after_same_source_blank_exactly_agrees_at_all_stations_through=DEPTH,
    )


def run(archive=False):
    sample = json.loads(SAMPLE.read_bytes())
    if archive:
        assert json.loads(json.dumps(acquire())) == sample
    faces, edges, mouths, paths, pulse = geometry(sample)
    transfer_records = transfer(faces, mouths, paths, pulse)
    return dict(
        release=sample["release"],
        manifests_sha256=sample["manifests_sha256"],
        inputs_sha256={
            p.name if p == SAMPLE else str(p.relative_to(old.HERE.parents[1])): sha256(
                p.read_bytes()
            ).hexdigest()
            for p in (
                SAMPLE,
                old.shell.CHART,
                old.shell.SHELL,
                old.shell.SAMPLE,
                old.INFO,
            )
        },
        transfer=transfer_records,
        clocks=local_clocks(transfer_records["first_private_responses"]),
        held_geometry=positions(),
        source=material(edges, faces, mouths, pulse),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", action="store_true")
    ap.add_argument("--write", action="store_true")
    opts = ap.parse_args()
    if not __debug__:
        raise SystemExit("Use Python with assertions")
    receipt = json.dumps(run(opts.archive), indent=2, allow_nan=False) + "\n"
    if opts.write:
        OUT.write_text(receipt)
    else:
        assert OUT.read_text() == receipt
    print(
        "Verified native fronts, local clocks, sentinels and source-dependent emission."
    )
