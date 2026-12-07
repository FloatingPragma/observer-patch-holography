"""Private edge taps and two electric phase modes on the stationary dimer owners."""

import argparse
from collections import Counter, deque
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

from ......electric import ElectricField, swap_term
from .....row_29.finite_pulse import edge, sides
from ....guard_reconstruction import reservoir as res
from ....guard_reconstruction import sphere_transfer as st
from ....instrumented_survey.autonomous import phase_table


HERE = Path(__file__).resolve().parent
GATES = {
    "level2": ((82, 83), (94, 89)),
    "level202": ((1597173372, 1597173361), (1597173375, 1597173373)),
}
WINDOW = 8


def face_book(row, at, a):
    rings = []
    for slot in range(3):
        x, start = a, (a, slot)
        ring = []
        while x not in ring:
            ring.append(x)
            y = row(x)[0][slot]
            slot = (row(y)[0].index(x) + 1) % 3
            x = y
        assert (x, slot) == start and len(ring) in (5, 6)
        if all(v in at(u) for u, v in sides(tuple(ring))):
            k = ring.index(min(ring))
            rings.append(tuple(ring[k:] + ring[:k]))
    return sorted(rings)


def private_loop(at, sender, other, withheld):
    def neighbours(x):
        return sorted(v for v in at(x) if edge(x, v) not in withheld)

    ends = [v for v in neighbours(sender) if v != other]
    if len(ends) != 2:
        return None
    first, last = ends
    queue = deque([[first]])
    seen = {sender, other, first}
    while queue:
        p = queue.popleft()
        if p[-1] == last:
            return (sender, *p)
        if len(p) < 24:
            for v in neighbours(p[-1]):
                if v not in seen:
                    queue.append([*p, v])
                    seen.add(v)
    return None


def circulation(face, gain=1):
    return Counter({edge(a, b): (gain if a < b else -gain) for a, b in sides(face)})


def check_winding(at, loop, dimer):
    # Charged and neutral reserves are a separate transmitter preparation.
    # A completed commutator of native swaps restores every matter label.
    station, spare = next(
        (x, v)
        for x in loop
        if x not in dimer
        for v in sorted(at(x))
        if v not in loop and v not in dimer
    )
    k = loop.index(station)
    loop = loop[k:] + loop[:k]
    tour = sides(loop)
    extra = edge(station, spare)
    edges = {edge(a, b) for a, b in tour} | {extra}
    for s, t in product((0, 4), repeat=2):
        # Deliberately place unequal and charged records along the transit path.
        stocks = {v: (i % 7) for i, v in enumerate(loop)}
        stocks.update({dimer[0]: s, dimer[1]: t, station: 4, spare: 1})
        prior = stocks.copy()
        field = ElectricField(edges)

        def exchange(a, b):
            term = swap_term(stocks[a], stocks[b], field.read(a, b))
            field.apply_term(a, b, term)
            stocks[a], stocks[b] = term.left, term.right

        for a, b in tour:
            exchange(a, b)
        exchange(station, spare)
        for a, b in reversed(tour):
            exchange(b, a)
        exchange(station, spare)
        assert (
            stocks == prior
            and field.read(station, spare) == 0
            and not any(field.divergence().values())
        )
        assert all(field.read(a, b) == 1 for a, b in tour)
    return dict(
        pilot_station=station, charged_spare=spare, completed_swaps=2 * len(loop) + 2
    )


def hands(faces, taps):
    tracks = []
    edges = {edge(a, b) for f in faces for a, b in sides(f)}
    for sensor, sign, eigen in zip(taps, (1, -1), (5, 7), strict=True):
        initial = circulation(faces[0])
        initial.update(circulation(faces[1], sign))
        field = ElectricField(edges, initial, faces=faces)
        gain = field.read(*sensor)
        assert gain
        previous = Q(1)
        table = phase_table(eigen)
        marks = []
        for n in range(WINDOW + 1):
            now = field.read(*sensor) / gain
            assert table[previous, now] == n
            marks.append([str(previous), str(now)])
            previous = now
            field.step()
        tracks.append(marks)
    return tracks


def transfer(faces, taps, loops, sender, delay):
    # Superpose a separately prepared, zero-divergence return template when the
    # remote owner detects its first edge change. No plane-wave travel time is supplied.
    edges = {edge(a, b) for f in (*faces, *loops) for a, b in sides(f)} | {
        edge(*t) for t in taps
    }
    receiver = 1 - sender
    outward = ElectricField(edges, circulation(loops[sender]), faces=faces)
    assert not any(outward.divergence().values()) and outward.read(*taps[receiver]) == 0
    reverse = ElectricField(edges, circulation(loops[receiver], -1), faces=faces)
    assert not any(reverse.divergence().values()) and reverse.read(*taps[sender]) == 0
    arriving = reflected = first_back = None
    starts = []
    arrivals = []
    for n in range(WINDOW + 1):
        a = outward.read(*taps[receiver])
        if a and arriving is None:
            arriving = n
        if arriving is not None and n == arriving + delay:
            reflected = n
        b = Q(0) if reflected is None else reverse.read(*taps[sender])
        if b and first_back is None:
            first_back = n
        starts.append(str(a))
        arrivals.append(str(b))
        outward.step()
        if reflected is not None:
            reverse.step()
    return dict(
        first=arriving,
        turn=reflected,
        back=first_back,
        outward_at_receiver=starts,
        returned_at_sender=arrivals,
    )


def radar(records, tracks):
    """Decode each event on the owner's own calibrated consecutive flux pair."""
    tables = [phase_table(k) for k in (5, 7)]

    def mark(owner, position):
        pair = tracks[owner][position]
        return dict(flux_pair=pair, landmark=tables[owner][tuple(map(Q, pair))])

    result = []
    for sender, r in enumerate(records):
        receiver = 1 - sender
        emit = mark(sender, 0)
        first = mark(receiver, r["first"])
        turn = mark(receiver, r["turn"])
        back = mark(sender, r["back"])
        elapsed = back["landmark"] - emit["landmark"]
        turnaround = turn["landmark"] - first["landmark"]
        result.append(
            dict(
                emission=emit,
                first_reception=first,
                turnaround=turn,
                return_to_sender=back,
                raw_radar_range=str(Q(elapsed, 2)),
                delay_corrected_range=str(Q(elapsed - turnaround, 2)),
            )
        )
    return result


def source_backgrounds(source, at, reservoir, faces, taps, loops, baseline):
    edges = {edge(a, b) for ring in (*faces, *loops) for a, b in sides(ring)}
    backgrounds = set()
    branches = 0
    for signs in product(range(2), repeat=2):
        wave = res.opening(
            st.booking(source["roles"]),
            source["charge_matched_reference"]["positive_charge_owners"],
            at,
            signs,
            reservoir,
        )
        for _, field, _ in wave:
            backgrounds.add(tuple((link, v) for link, v in field if link in edges))
            branches += 1
    assert branches == 64
    for background in backgrounds:
        for sender in range(2):
            signal = Counter(dict(background))
            signal.update(circulation(loops[sender]))
            base = ElectricField(edges, dict(background), faces=faces)
            active = ElectricField(edges, signal, faces=faces)
            assert active.divergence() == base.divergence()
            for val in baseline[sender]["outward_at_receiver"]:
                tap = taps[1 - sender]
                assert active.read(*tap) - base.read(*tap) == Q(val)
                base.step()
                active.step()
    return dict(branches=branches, distinct_restricted_fields=len(backgrounds))


def compare(row, panel, key, source):
    at = st.services(row)
    ab = tuple(panel["controls"]["dimer"])
    assert ab == tuple(g[0] for g in GATES[key])
    taps = []
    nearby = [face_book(row, at, u) for u in ab]
    (common,) = set(nearby[0]) & set(nearby[1])
    around = sorted({f for u in common for f in face_book(row, at, u)})
    for sender in ab:
        taps.append(
            next(
                (sender, v)
                for v in at(sender)
                if v not in ab and edge(sender, v) in circulation(common)
            )
        )
    companion = next(f for f in around if not set(f) & set(ab) and len(f) == 6)
    assert len(common) == len(companion) == 6 and set(circulation(common)) & set(
        circulation(companion)
    )
    tracks = hands((common, companion), taps)
    initial_loops = [private_loop(at, u, v, set()) for u, v in (ab, ab[::-1])]
    assert all(initial_loops)
    transmitters = [check_winding(at, f, ab) for f in initial_loops]
    # On the neutral dimer even/odd source, every live swap preserves its input flux;
    # at the spectators these exchange gates are already held in all material settings.
    held = {edge(*b) for b in panel["controls"]["parked_bonds"]}
    gates = [edge(*g) for g in GATES[key]]
    assert set(gates) <= held and edge(*ab) not in held
    for s, t, f in product((0, 4), (0, 4), (-3, 0, 3)):
        assert swap_term(s, t, f).flux == f
    baseline = [transfer(around, taps, initial_loops, i, 0) for i in range(2)]
    assert all(r["first"] == 1 and r["back"] == 2 for r in baseline)
    backgrounds = source_backgrounds(
        source, at, panel["reservoir"], around, taps, initial_loops, baseline
    )
    delayed = [transfer(around, taps, initial_loops, i, 1) for i in range(2)]
    assert all(r["first"] == 1 and r["back"] == 3 for r in delayed)

    # All phase periods are computed on private taps, in the independently
    # prepared modes. They verify the labels used for these finite comparisons.
    def stage(gate_bits, coupled):
        cut = (
            {g for g, b in zip(gates, gate_bits, strict=True) if b}
            if coupled
            else set()
        )
        faces = [f for f in around if not cut & set(circulation(f))]
        active = [private_loop(at, u, v, cut) for u, v in (ab, ab[::-1])]
        for loop in active:
            if loop:
                assert not set(circulation(loop)) & cut
        read = (
            [transfer(faces, taps, active, i, 0) for i in range(2)]
            if all(active)
            else None
        )
        # Separately keep the incoming prepared field differences fixed. This
        # diagnostic is allowed only when each loop still uses enrolled seams.
        fixed = (
            [transfer(faces, taps, initial_loops, i, 0) for i in range(2)]
            if all(not set(circulation(loop)) & cut for loop in initial_loops)
            else None
        )
        assert fixed is None or read == fixed
        clocked = common in faces and companion in faces
        if clocked:
            assert hands((common, companion), taps) == tracks
        oneway = []
        for sender, loop in enumerate(active):
            if not clocked or loop is None or edge(*taps[1 - sender]) in cut:
                oneway.append(None)
                continue
            edges = {edge(a, b) for ring in (*faces, loop) for a, b in sides(ring)} | {
                edge(*t) for t in taps
            }
            field = ElectricField(edges, circulation(loop), faces=faces)
            samples = []
            for _ in range(WINDOW + 1):
                samples.append(field.read(*taps[1 - sender]))
                field.step()
            first = next((j for j, v in enumerate(samples) if v), None)
            oneway.append(
                dict(
                    receiver_first_mark=first,
                    receiver_local_pair=tracks[1 - sender][first]
                    if first is not None
                    else None,
                    signed_arrival_amplitude=str(samples[first])
                    if first is not None
                    else None,
                )
            )
        return dict(
            material_bonds_held=[g for g, b in zip(gates, gate_bits, strict=True) if b],
            electrically_withdrawn=sorted(cut),
            enrolled_faces=len(faces),
            both_private_windings=all(active),
            calibrated_phase_pair_available=clocked,
            individual_one_way_records=oneway,
            reciprocal_measurement=read,
            ranges=radar(read, tracks) if read and clocked else None,
        )

    tests = {}
    for label, bits in zip(
        ("baseline", "right", "left", "both"), product(range(2), repeat=2), strict=True
    ):
        material = stage(bits, False)
        assert material["reciprocal_measurement"] == baseline
        tests[label] = dict(
            material_only=material, withdraw_electric_seams_too=stage(bits, True)
        )
    right_only = tests["right"]["withdraw_electric_seams_too"][
        "individual_one_way_records"
    ]
    assert right_only[0]["receiver_first_mark"] == 1 and right_only[1] is None
    via_face = [transfer([common], taps, initial_loops, i, 0) for i in range(2)]
    no_face = [transfer([companion], taps, initial_loops, i, 0) for i in range(2)]
    assert all(r["back"] is None and r["first"] is None for r in no_face)
    assert all(r["first"] == 1 and r["back"] == 2 for r in via_face)
    return dict(
        dimer=ab,
        source_field_check=backgrounds,
        taps=taps,
        endpoints_enrolled_faces=nearby,
        signal_faces=around,
        clock_faces=[common, companion],
        outward_and_return_windings=initial_loops,
        writing_circuits=transmitters,
        local_clock_pairs=tracks,
        settings=tests,
        hold_reflector_one_more_phase=delayed,
        delayed_ranges=radar(delayed, tracks),
        common_face_only=via_face,
        withdraw_common_face=no_face,
        threshold_crossings_at_three_twentieths=[
            next(
                (
                    i
                    for i, x in enumerate(r["outward_at_receiver"])
                    if abs(Q(x)) > Q(3, 20)
                ),
                None,
            )
            for r in baseline
        ],
    )


def run(archive):
    path = HERE.parent / "park.json"
    park = json.loads(path.read_bytes())
    raw = (st.HERE / "sphere-transfer.json").read_bytes()
    assert sha256(raw).hexdigest() == park["preparation_sha256"]
    transfer = json.loads(raw)
    runs = {}
    for c in ("level2", 3000, 7904):
        key = "level2" if c == "level2" else "level202"
        row = (
            st.small_rows(archive, c)[1]
            if c == "level2"
            else st.mounted_rows(archive, c)
        )
        panel = park["panels"]["level2" if c == "level2" else "level202-r3000"]
        source = (
            next(
                s
                for s in transfer["small_spheres"]["level2"]["sources"]
                if s["roles"][2] == 304
            )
            if c == "level2"
            else transfer["level202"]
        )
        runs[str(c)] = compare(row, panel, key, source)
    assert runs["3000"] == runs["7904"]
    runs["7904"] = {"matches": "3000"}
    return dict(
        release=park["release"],
        run_manifest_sha256=park["manifests"],
        parked_material_receipt_sha256=sha256(path.read_bytes()).hexdigest(),
        panels=runs,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=st.DEFAULT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable exact checks.")
    data = json.dumps(run(args.archive), indent=2) + "\n"
    out = HERE / "ranging.json"
    if args.write:
        out.write_text(data)
    elif data != out.read_text():
        raise SystemExit("Dimer timing records differ")
    print(
        "Verified the stationary dimer and the reciprocal electric phase comparisons."
    )
