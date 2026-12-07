"""Decode a co-launched radiative mark and a nonlinear material mark on one unconditional local clock."""

import argparse
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations, product
from math import acos, atan2, pi, sin
import json
from pathlib import Path

from ..localized_paths import measure as p
from . import triangle

HERE = Path(__file__).resolve().parent
OUT = HERE / "readings.json"
SEED_RECEIPT = p.OUT
INJECT = (1597173356, 1597173359)
GUARD = (1597173357, INJECT[1])
FAR = p.HEADS[-1]
EMITTER_TETHER = (1597173358, 1597173353)
CLOCK_TETHER = (1597173369, 1597173322)
WINDOW = 6


def reader():
    sample = json.loads(p.SAMPLE.read_bytes())
    faces, edges, ports, _, _ = p.geometry(sample)

    def only_face(pair):
        (face,) = [
            f for f in faces if p.edge(*pair) in {p.edge(*e) for e in p.sides(f)}
        ]
        return face

    launch_face, clock_face = map(only_face, (INJECT, FAR))
    assert set(launch_face).isdisjoint(clock_face) and GUARD[0] not in launch_face
    heads = (FAR, *ports)

    @cache
    def history(raw, h=Q(1, 3), lag=-1):
        f = p.ElectricField(edges, dict(raw), faces=faces)
        rows = []
        for i in range(WINDOW + 1):
            rows.append(tuple(f.read(*head) for head in heads))
            if i != lag:
                f.step(h)
        return tuple(rows)

    return faces, edges, heads, launch_face, clock_face, history


def shift(raw, strokes):
    result = Counter(dict(raw))
    for (u, v), change in strokes:
        result[p.edge(u, v)] += change if u < v else -change
    return tuple(sorted((e, v) for e, v in result.items() if v))


def loop(ring, anchor, sign):
    seq = list(ring if sign > 0 else reversed(ring))
    i = seq.index(anchor[0])
    cycle = p.sides(tuple(seq[i:] + seq[:i]))
    return [*cycle, anchor, *reversed(cycle), anchor]


def paired_sources(seed, launch_face, clock_face):
    g, _, _ = p.old.charts(json.loads(p.old.shell.SAMPLE.read_bytes()))

    def at(u):
        return dict.fromkeys(g[u].values())

    info = json.loads(p.old.INFO.read_bytes())["level202"]
    _, pairs = p.res.experiment(
        info,
        at,
        p.old.pc.booking(info["roles"]),
        p.old.pc.neighbourhood(GUARD[0], at, 8),
    )
    donors = seed["source"]["launched_material_scattering"]["donor_routes"]

    def prepare(wave, stock):
        output = {}
        for (raw, flux, collars), amp in wave.items():
            s = dict(raw)
            assert s[INJECT[0]] == 1 and p.CHARGE_THIRDS[stock] == -3
            s[INJECT[0]] = stock
            changes = []
            for route in donors:
                assert s.get(route[-1], 4) == 4 and route[0] == INJECT[0]
                s[route[-1]] = 1
                changes.extend(((b, a), 1) for a, b in zip(route, route[1:]))
            flux = shift(flux, changes)
            divergence = Counter()
            for (u, v), q in flux:
                divergence[u] += q
                divergence[v] -= q
            assert all(
                divergence[u] == p.CHARGE_THIRDS[s.get(u, 4)]
                for u in divergence.keys() | s.keys()
            )
            output[p.res.seal(s, dict(flux), collars)] = amp
        return output

    winding_orientation = {}

    def to_sign(w, ring, tether, sense):
        def exchange(sign):
            after = w
            for e in loop(ring, tether, sign):
                assert e[1] in at(e[0])
                after = p.res.stroke(after, e, p.res.exchange)
            return after

        if ring not in winding_orientation:
            ordered = exchange(1)
            (s, f, c), amp = next(iter(w.items()))
            (winding_orientation[ring],) = [
                z
                for z in (-1, 1)
                if ordered.get((s, shift(f, [(a, z) for a in p.sides(ring)]), c)) == amp
            ]
        out = exchange(sense * winding_orientation[ring])
        for (s, f, c), amp in w.items():
            assert out.get((s, shift(f, [(a, sense) for a in p.sides(ring)]), c)) == amp
        return out

    def work(w):
        return sum(p.res.energy(w, at).values())

    meters = defaultdict(set)
    initial = set()
    spectra = {}
    total = 0
    for _, pair in pairs.items():
        total += len(pair[0])
        for stock in (5, 6):
            bases = [prepare(w, stock) for w in pair]
            seen = [{f for s, f, c in w} for w in bases]
            assert seen[0] == seen[1]
            initial.update(seen[0])
            clocks = [to_sign(w, clock_face, CLOCK_TETHER, 1) for w in bases]
            for pilot in (-1, 0, 1):
                waves = [
                    to_sign(w, launch_face, EMITTER_TETHER, pilot) if pilot else w
                    for w in clocks
                ]
                emitted = [p.res.stroke(w, INJECT, p.res.exchange) for w in waves]
                outcome = [p.res.stroke(w, GUARD, p.res.repair_terms) for w in emitted]
                if pilot == 1:
                    # The second sign uses the same tether after the strict write.
                    # All branch stocks, magnetic/collar labels and amplitudes return.
                    # Flux increments of the listed swaps are independent of prior flux.
                    for w in outcome:
                        to_sign(w, launch_face, EMITTER_TETHER, -1)
                for arm, w in enumerate(emitted):
                    probs = Counter()
                    for (s, f, c), amp in w.items():
                        labels = dict(s)
                        left, right = (labels.get(u, 4) for u in GUARD)
                        assert right == stock
                        for term in p.res.repair_terms(left, right):
                            probs[term.flux] += amp**2 * Q(term.amplitude) ** 2
                    assert probs == (
                        {0: Q(1, 2), -3: Q(1, 2)}
                        if (arm, stock) == (1, 6)
                        else {0: Q(1)}
                    )
                    k = arm, stock
                    assert spectra.setdefault(k, probs) == probs

                def contrast(w):
                    return work(w[1]) - work(w[0])

                meters[stock].add(
                    (
                        pilot,
                        contrast(bases),
                        contrast(waves),
                        contrast(emitted),
                        contrast(outcome),
                    )
                )
    assert total == 64
    return initial, dict(
        matched_pairs=total,
        guard_laws=[
            dict(
                source=a,
                tag=s,
                probability_by_extra_current={
                    str(z): str(q) for z, q in sorted(probs.items())
                },
            )
            for (a, s), probs in sorted(spectra.items())
        ],
        source_work_by_tag={
            s: [[sig, *map(str, v)] for sig, *v in sorted(values)]
            for s, values in meters.items()
        },
    )


def norm(x, y):
    return max(abs(a - b) for a, b in zip(x, y, strict=True))


def phase_hand(face, head, h, window=WINDOW):
    # A protected matched copy at this owner's own tap carries the isolated
    # uniform circulation. No externally posted port exposure drives the hand.
    k = p.sides(face)
    f = p.ElectricField(k, {e: 1 for e in k}, faces=[face])
    reference = f.read(*head)
    cosine = 1 - len(face) * h * h / 2
    theta = acos(float(cosine))
    last = Q(1)
    angles = []
    flux = []
    for t in range(window + 1):
        now = f.read(*head) / reference
        raw = atan2(float(last - cosine * now) / sin(theta), float(now))
        if angles:
            raw += 2 * pi * round((angles[-1] - raw) / (2 * pi))
        angles.append(raw)
        flux.append(now)
        last = now
        f.step(h)
    zero = angles[0]
    rel = [x - zero for x in angles]
    assert all(abs(x - i * theta) < 1e-12 for i, x in enumerate(rel))
    return flux, rel


def two_marks(
    backgrounds, faces, edges, source_ring, far_ring, heads, pilot, direct, convert
):
    sender, sender_time = phase_hand(source_ring, INJECT, Q(1, 3))
    _, far_time = phase_hand(far_ring, FAR, Q(1, 3))
    _, slower = phase_hand(far_ring, FAR, Q(1, 4))
    chronological = defaultdict(set)
    decode = defaultdict(set)
    raw_traces = {}

    def ring_field(f, sign):
        for u, v in p.sides(source_ring):
            f._put(u, v, f.read(u, v) + sign)

    def measure(baseline, sign, z, second, threshold):
        f = p.ElectricField(
            edges, dict(shift(baseline, [(INJECT, 3), (GUARD, z)])), faces=faces
        )
        ring_field(f, sign)
        emitted = None
        words = []
        for t in range(WINDOW + 1):
            if emitted is None and sender[t] < threshold:
                emitted = t
                ring_field(f, second)
            words.append(f.read(*FAR))
            f.step()
        return emitted, tuple(words)

    def blank(baseline):
        f = p.ElectricField(edges, dict(baseline), faces=faces)
        w = []
        for _ in range(WINDOW + 1):
            w.append(f.read(*FAR))
            f.step()
        return tuple(w)

    for base in backgrounds:
        quiet = blank(base)
        for sign, z in product((-1, 0, 1), (0, -3)):
            emitted, first = measure(base, sign, z, 0, 0)
            assert emitted == 2
            for sign2 in (-1, 0, 1):
                e, w = measure(base, sign, z, sign2, 0)
                assert e == emitted
                for t in range(1, WINDOW + 1):
                    chronological[t].add(w[t - 1 : t + 1])
                first_code = -729 * (w[3] - quiet[3])
                second_code = -729 * (
                    w[5]
                    - quiet[5]
                    - direct[5][0]
                    - (z != 0) * convert[5][0]
                    - sign * pilot[5][0]
                )
                assert first_code == sign + 3 * (z != 0) and second_code == sign2
                decode[sign, z, sign2].add(w[:6])
                if sign2:
                    assert (
                        next(
                            i
                            for i, (a, b) in enumerate(zip(w, first, strict=True))
                            if a != b
                        )
                        == 5
                    )
                raw_traces.setdefault((sign, z, sign2), w[:6])
    # Positive held phase challenge. The source takes its second reading
    # only after passing a stricter threshold on its physical local hand.
    base = next(iter(backgrounds))
    late, after = measure(base, 1, -3, -1, -1)
    _, without = measure(base, 1, -3, 0, -1)
    hit = next(i for i, (a, b) in enumerate(zip(after, without, strict=True)) if a != b)
    assert (late, hit) == (3, 6)
    f_ratio = (far_time[5] - far_time[3]) / (sender_time[2] - sender_time[0])
    control = (slower[5] - slower[3]) / (sender_time[2] - sender_time[0])
    assert abs(f_ratio - 1) < 1e-12 and control < 0.8

    def margin(groups):
        return min(
            norm(x, y)
            for i, j in combinations(groups, 2)
            for x, y in product(groups[i], groups[j])
        )

    tm, dm = margin(chronological), margin(decode)
    assert min(tm, dm) > 0 and len(decode) == 18
    return dict(
        sender_normalized_hand=list(map(str, sender)),
        source_phase_radians=sender_time,
        matched_receiver_phase_radians=far_time,
        ordinary_emissions_and_hits=[[0, 2], [3, 5]],
        held_emissions_and_hits=[[0, late], [3, hit]],
        received_over_emitted_phase_spacing=f_ratio,
        slower_receiver_phase_control=control,
        complete_decoder_classes=len(decode),
        six_word_separation=str(dm),
        two_word_live_clock_separation=str(tm),
        examples=[
            dict(first=s, converted=(z != 0), second=v, observed=list(map(str, w)))
            for (s, z, v), w in sorted(raw_traces.items())
        ],
    )


def run(archive=False):
    seed = json.loads(SEED_RECEIPT.read_bytes())
    if archive:
        assert json.loads(json.dumps(p.acquire())) == json.loads(p.SAMPLE.read_bytes())
    faces, edges, heads, launch_face, clock_face, history = reader()
    initial, source = paired_sources(seed, launch_face, clock_face)

    def raw(strokes):
        return shift((), strokes)

    def ring(face, sign):
        return [(e, sign) for e in p.sides(face)]

    direct = history(raw([(INJECT, 3)]))
    convert = history(raw([(GUARD, -3)]))
    radiative = history(raw(ring(launch_face, 1)))
    hand = history(raw(ring(clock_face, 1)))
    # DD^T e = - winding on the unique face of the oriented injection seam.
    assert tuple(reversed(INJECT)) in p.sides(launch_face)
    for t in range(WINDOW):
        previous = direct[max(t - 1, 0)]
        assert all(
            r == 3 * (b - 2 * x + a)
            for r, b, x, a in zip(
                radiative[t], direct[t + 1], direct[t], previous, strict=True
            )
        )
    source_reads = []
    calibration = {}
    chronological = defaultdict(set)
    joint = defaultdict(set)
    control_raw = {}
    for f in sorted(initial):
        baseline = tuple((e, v) for e, v in f if e in edges)
        with_clock = shift(baseline, ring(clock_face, 1))
        blank = history(with_clock)
        far = tuple(x[0] for x in blank)
        assert calibration.setdefault(far[:3], far) == far
        for sign, z in product((-1, 0, 1), (0, -3)):
            currents = [(INJECT, 3), (GUARD, z), *ring(launch_face, sign)]
            tr = history(shift(with_clock, currents))
            for t, row in enumerate(tr):
                assert row == tuple(
                    b + d + abs(z) // 3 * c + sign * r
                    for b, d, c, r in zip(
                        blank[t], direct[t], convert[t], radiative[t], strict=True
                    )
                )
            words = tuple(row[0] for row in tr)
            # Use only consecutive F values to identify the receiver clock
            # landmark. There is no controller-dependent advancement of a hand.
            for t in range(1, WINDOW + 1):
                chronological[t].add(words[t - 1 : t + 1])
            code = -729 * (words[3] - far[3])
            assert code == sign + 3 * (z != 0)
            joint[sign, z].add(words[:4])
            if not sign and not z:
                control_raw[baseline] = with_clock
        source_reads.append(far)
    separation = min(norm(a, b) for a, b in combinations(calibration, 2))
    class_separation = min(
        norm(a, b)
        for k, j in combinations(joint, 2)
        for a, b in product(joint[k], joint[j])
    )

    def separation_by_time(which):
        return min(
            norm(a, b)
            for k, j in combinations(which, 2)
            for a, b in product(which[k], which[j])
        )

    clock_margin = separation_by_time(chronological)
    assert min(separation, class_separation, clock_margin) > 0

    # The signed witness is independently read on exactly the same converted
    # and unconverted source histories, with matching clock, charge and stocks.
    def contrast(initial, currents, face_menu=None):
        a = shift(initial, currents + ring(launch_face, 1))
        b = shift(initial, currents + ring(launch_face, -1))
        if face_menu is None:
            x, y = history(a), history(b)
        else:

            def exposed(r):
                field = p.ElectricField(edges, dict(r), faces=face_menu)
                seen = []
                for _ in range(WINDOW + 1):
                    seen.append(tuple(field.read(*e) for e in heads))
                    field.step()
                return seen

            x, y = exposed(a), exposed(b)
        return [
            tuple((a - b) / 2 for a, b in zip(j, k, strict=True))
            for j, k in zip(x, y, strict=True)
        ]

    sample = next(iter(control_raw.values()))
    for f in control_raw.values():
        for z in (0, -3):
            assert contrast(f, [(INJECT, 3), (GUARD, z)]) == list(radiative)
    shut = contrast(
        sample, [(INJECT, 3), (GUARD, -3)], [f for f in faces if f != launch_face]
    )
    assert shut != list(radiative)
    # Under a true global hold the local raw clock must also remain parked.
    moved = shift(sample, [(INJECT, 3), (GUARD, -3), *ring(launch_face, 1)])
    nominal = history(moved)
    delayed = history(moved, lag=2)
    assert delayed[3] == nominal[2] and delayed[4:] == nominal[3:-1]
    # An added conversion lag suppresses the early change while preserving
    # the independent pilot. The held arrival uses the actual private F port.
    assert (
        direct[3][0] == convert[2][0] == 0 and convert[3][0] != 0 and direct[4][0] != 0
    )
    precision = seed["clocks"]["duration_halfwidth_pulse_units"]
    x, y = seed["clocks"]["panels"][1]["far_clock_converted_and_direct_first"]
    return dict(
        release=seed["release"],
        manifests_sha256=seed["manifests_sha256"],
        inputs_sha256={
            str(f.relative_to(p.old.HERE.parents[1])): sha256(
                f.read_bytes()
            ).hexdigest()
            for f in (SEED_RECEIPT, p.SAMPLE, p.old.shell.SAMPLE, p.old.INFO)
        },
        sources=source,
        reciprocal_triangle=triangle.radar(initial, phase_hand, archive),
        injector=INJECT,
        guard=GUARD,
        heads=heads,
        launch_face=launch_face,
        clock_face=clock_face,
        launch_tether=EMITTER_TETHER,
        clock_tether=CLOCK_TETHER,
        directly_read_transfers={
            name: [list(map(str, row)) for row in values]
            for name, values in [
                ("launched_current_3", direct),
                ("conditional_current_minus_3", convert),
                ("oriented_ring_pilot", radiative),
                ("far_face_hand", hand),
                ("withdrawn_launch_face_pilot", shut),
            ]
        },
        native_equal_charge_labels=[5, 6],
        step=WINDOW,
        masked_far_receiver=dict(
            raw_clock_blank_words=sorted(
                [list(map(str, s)) for s in set(source_reads)]
            ),
            calibration_prefix_margin=str(separation),
            two_sample_clock_margin=str(clock_margin),
            decoded_through_landmark_three=[
                dict(
                    sign=s,
                    extra_current=z,
                    absolute_far_words=sorted([list(map(str, row)) for row in words]),
                )
                for (s, z), words in sorted(joint.items())
            ],
            joint_decoding_separation=str(class_separation),
            field_families=len(initial),
            readout_codes={str(s + 3 * (z != 0)): [s, z] for s, z in sorted(joint)},
        ),
        far_material_clock=dict(
            early=x,
            ordinary=y,
            duration_halfwidth=precision,
            conservative_difference=y - x - 2 * precision,
        ),
        delayed_whole_process_repeats_previous_clock_and_signals=2,
        two_mark_comparison=two_marks(
            control_raw.values(),
            faces,
            edges,
            launch_face,
            clock_face,
            heads,
            radiative,
            direct,
            convert,
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--archive", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use Python with assertions")
    result = json.dumps(run(args.archive), indent=2, allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(result)
    else:
        assert OUT.read_text() == result
    print(
        "Verified equal-charge launches, independent radiative marks and the local live clock."
    )
