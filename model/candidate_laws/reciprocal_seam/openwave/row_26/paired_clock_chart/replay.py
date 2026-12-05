"""Compare the same signed marks at three locally timed observers on Level 1 and 202."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import ceil, floor, log, pi, sqrt
from pathlib import Path
from struct import unpack_from

import numpy as np
from scipy.linalg import expm

from ....electric import ElectricField
from ...receipts import matches
from ...row_28.emitting_beacon.native import clocked_train as small
from ...row_28.volume_readout.level13_hands import GAPS, hand_chip
from ...row_20.route_memory import around
from ..guard_reconstruction.joint_exterior import neighbourhood
from ..guard_reconstruction.sphere_transfer import (
    DEFAULT,
    MANIFESTS,
    booking,
    mounted_rows,
    services,
)
from ..guard_reconstruction.reservoir import experiment as switch_source
from ..signed_loop import require
from ..stationary_source.replay import registry, rim_word
from .geometry import CHART, compare as compare_geometry

HERE = Path(__file__).resolve().parent
SOURCE = 1597173349
NEAR, HELD = 1597173354, 1597173357
HEADS = ((SOURCE, 1597173370), (NEAR, 1597173355), (HELD, 1597173359))
FACE = (1597173349, 1597173357, 1597173354, 1597173365, 1597173373, 1597173370)
MARKS = [(1, 1), (5, -1)]
WINDOW = 9
CLOCK_STEP = pi / 6  # commissioned exposure at each field update
SHIFT = Q(1, 40000)
CLOCK_ARMS = {
    "reference": (1, 1, 1),
    "emitter_only": (1 + SHIFT, 1, 1),
    "one_receiver_only": (1, 1 + SHIFT, 1),
    "one_receiver_slow": (1, 1 - SHIFT, 1),
    "both_receivers": (1, 1 + SHIFT, 1 + SHIFT),
}
SHOTS = 2**44
SEED = 2026120574
ERROR = sqrt(log(2 * 2 * len(CLOCK_ARMS) * 3 * 2 * 4 / 0.01) / (2 * SHOTS))


def loan(row, head):
    observer, _ = head
    peers, b = row(observer)
    require(b[22] == 1 and int(b[23]) in range(3), "No registered hand")
    peer = peers[int(b[23])]
    reverse, c = row(peer)
    k = reverse.index(observer)
    require(c[37 + k] != 255, "Missing independent facing receipt")
    return dict(
        owner=observer,
        signed_signal_seam=head,
        archive_hand_peer=peer,
        hand_outbound_and_corrected_pulses=list(unpack_from("<HH", b, 40)),
        signal_uses_same_enrolled_seam=(peer == head[1]),
        owner_row_sha256=sha256(b.tobytes()).hexdigest(),
    )


def level_one(archive):
    faces, edges, gram, near, held, _ = small.locate(archive)
    readers = (near, held)
    _, blank, _ = small.acquire(faces, edges, readers, {})
    emission, wave, _ = small.acquire(faces, edges, readers, dict(MARKS))
    require(emission == MARKS, "Small emitter changed the two marks")
    receipts = [emission]
    for r, signal, quiet in zip(readers, wave, blank, strict=True):
        impulse = small.independent_receipt(faces, gram, r)
        contrast = [s - q for s, q in zip(signal, quiet, strict=True)]
        require(
            contrast == small.force(emission, impulse),
            "Held Level 1 signal differs from forecast",
        )
        receipts.append(small.match(contrast, impulse))
    require(
        receipts == [MARKS, [(3, 1), (7, -1)], [(5, 1), (9, -1)]],
        "Small-sphere signal match changed",
    )
    return dict(
        manifest_sha256=small.MANIFEST,
        marked_seams=[small.sides(small.SOURCE)[0], near, held],
        detected_current_marks=receipts,
    )


def recurrence(faces, heads, emitted):
    # From the vector of active face amplitudes, predict raw signed seam reads
    # without using any reading at the held station.
    signs = [rim_word(f) for f in faces]
    incidence = defaultdict(list)
    for i, f in enumerate(signs):
        for seam, sign in f.items():
            incidence[seam].append((i, sign))
    gram = [defaultdict(int) for _ in signs]
    for entries in incidence.values():
        for i, v in entries:
            for j, s in entries:
                gram[i][j] += v * s

    previous = [Q(0)] * len(faces)
    now = previous.copy()
    values = []
    for n in range(WINDOW):
        write = emitted.get(n, 0)
        now[0] += write
        # The externally added field is common to C^T E and persists in
        # the first-order electric difference with B unchanged at launch.
        previous[0] += write
        bank = []
        for a, b in heads:
            direction = 1 if a < b else -1
            bank.append(
                direction
                * sum(now[i] * sign for i, sign in incidence[tuple(sorted((a, b)))])
            )
        values.append(tuple(bank))
        previous, now = (
            now,
            [
                2 * q - p - sum(Q(c, 9) * now[j] for j, c in r.items())
                for p, q, r in zip(previous, now, gram, strict=True)
            ],
        )
    return list(zip(*values, strict=True))


def level_202(archive, cut):
    row = mounted_rows(archive, cut)
    at = services(row)
    hands = [loan(row, e) for e in HEADS]
    in_chart = {r[0] for r in json.loads(CHART.read_text())}
    require(
        all(
            h["owner"] in in_chart and h["archive_hand_peer"] in in_chart for h in hands
        ),
        "Chart and calibrated hand placements differ",
    )

    incident = registry(row, at)
    pool = {FACE}
    for _ in range(WINDOW + 1):
        pool |= incident(set().union(*(rim_word(f) for f in pool)))
    faces = [FACE, *sorted(pool - {FACE})]
    require(
        all(incident([e]) & pool for e in HEADS),
        "Named readout head has no signal route",
    )
    edges = set().union(*(rim_word(f) for f in faces))
    contrast = recurrence(faces, HEADS, dict(MARKS))
    pilots = recurrence(faces, HEADS, {0: 1})
    seen = [small.match(s, p) for s, p in zip(contrast, pilots, strict=True)]
    require(
        seen == [MARKS, [(2, 1), (6, -1)], [(2, 1), (6, -1)]],
        "Unresolved or misidentified field mark",
    )

    # Check the held trace on the same two-birth, closed +8 guard switch,
    # with a true pilot/sham pair for every retained stock/collar branch.
    path = HERE.parent / "guard_reconstruction/sphere-transfer.json"
    info = json.loads(path.read_text())["level202"]
    roles = info["roles"]
    work, source_pairs = switch_source(
        info, at, booking(roles), neighbourhood(roles[2], at, 12)
    )
    (selected,) = [r for r in work["reservoirs"] if r["reservoir_degree"] == 2]
    require(selected["total_work"] == "8", "Different closed material comparison")
    baselines = set()

    def track(k, armed, gate):
        f = ElectricField(edges, {e: Q(z) for e, z in k[1] if e in edges}, faces=faces)
        result = []
        for appointment in range(WINDOW):
            if armed and appointment in gate:
                for a, b in around(FACE):
                    f._put(a, b, f.read(a, b) + gate[appointment])
            z = [Q(f.read(*e)) for e in HEADS]
            require(
                all(
                    value == -f.read(b, a)
                    for value, (a, b) in zip(z, HEADS, strict=True)
                ),
                "The facing signed records disagree",
            )
            result.append(z)
            f.step(Q(1, 3))
        return result

    gate = dict(MARKS)
    pairs = 0
    for ordinary, changed in source_pairs.values():
        for k in sorted(ordinary):
            keys = [j for j in changed if j[1:] == k[1:] and changed[j] == ordinary[k]]
            require(
                len(keys) == 1 and keys[0][0] != k[0],
                "Failed to pair fixed currents and switched stocks",
            )
            tracks = []
            for arm in (k, keys[0]):
                blank, launched = track(arm, False, gate), track(arm, True, gate)
                z = [
                    [x - y for x, y in zip(a, b, strict=True)]
                    for a, b in zip(launched, blank, strict=True)
                ]
                require(
                    list(zip(*z, strict=True)) == contrast,
                    "Withheld optical seam deviates from forecast",
                )
                tracks.append(launched)
                baselines.add(tuple(map(tuple, blank)))
            require(tracks[0] == tracks[1], "A named read responds to the stock switch")
            pairs += 1
    require(pairs == 64, "Incomplete paired source bank")
    delay = {MARKS[0][0]: 1, MARKS[1][0] + 1: -1}
    base = min(next(iter(source_pairs.values()))[0])
    p0, p1 = track(base, False, delay), track(base, True, delay)
    shifted = list(
        zip(
            *[
                [x - y for x, y in zip(a, b, strict=True)]
                for a, b in zip(p1, p0, strict=True)
            ],
            strict=True,
        )
    )
    require(recurrence(faces, HEADS, delay) == shifted, "Failed delayed-tag forecast")
    delayed = [small.match(s, p) for s, p in zip(shifted, pilots, strict=True)]
    require(
        delayed == [[(1, 1), (6, -1)], [(2, 1), (7, -1)], [(2, 1), (7, -1)]],
        "A deliberately delayed mark was missed",
    )

    return dict(
        archive_hand_bookings=hands,
        marked_seams=HEADS,
        emitted_rim=FACE,
        active_faces=len(faces),
        detected_current_marks=seen,
        simulated_signed_clear_trace=[[str(t) for t in r] for r in contrast],
        matched_closed_source_pairs=pairs,
        closed_preparation_work=selected["total_work"],
        controlled_emission_delay_marks=delayed,
        raw_sham_patterns=len(baselines),
    )


def clock_bank(panels):
    """Simulated counts on a fixed local port-zero phase standard."""
    h, preps = hand_chip()
    rng = np.random.default_rng(SEED)
    offsets = (0.117, 0.387, 0.243)
    gaps = np.asarray(GAPS)
    readings = {}
    for name, gains in CLOCK_ARMS.items():
        counts = []
        intervals = []
        for pair, offset, gain in zip(panels, offsets, gains, strict=True):
            start, stop = [n for n, _ in pair]
            observed = []
            for n in (start, stop):
                u = expm(-1j * (offset + n * CLOCK_STEP * float(gain)) * h)
                p = [abs((u @ v)[0]) ** 2 for v in preps]
                observed.append(rng.binomial(SHOTS, p).reshape(2, 2))
            counts.append(np.asarray(observed).tolist())
            x = np.asarray(observed) / SHOTS - 1 / 6
            phase = x[:, :, 0] + 1j * x[:, :, 1]
            require(
                np.all(abs(phase) > sqrt(2) * ERROR),
                "Unresolved local clock quadratures",
            )
            radius = sum(np.arcsin(sqrt(2) * ERROR / abs(phase)))
            measured = np.angle(phase[1] * np.conjugate(phase[0]))
            nominal = (stop - start) * CLOCK_STEP * gaps
            # Fixed, broad support for the programmed detector only. No
            # source metric, delay or selected alternate rate enters this lift.
            actual = measured + 2 * pi * np.round((nominal - measured) / (2 * pi))
            require(
                np.all(np.abs(actual - nominal) + radius < 0.3),
                "Ambiguous phase lift on the declared witness cadence",
            )
            interval = (max((actual - radius) / gaps), min((actual + radius) / gaps))
            known = (stop - start) * CLOCK_STEP * float(gain)
            require(
                interval[0] <= known <= interval[1], "Held clock-gain control missed"
            )
            intervals.append(interval)
        # The held reader is absent from the emitter/near comparison.
        a, b, c = intervals
        near = (b[0] / a[1], b[1] / a[0])
        held = (c[0] / a[1], c[1] / a[0])
        bins = [outward(x) for x in (near, held)]
        # Classify only with boxes around distinct gain predictions. A near
        # gain change could be confined to one hand or shared at the far reader.
        predicted = float(gains[1] / gains[0]), float(gains[2] / gains[0])
        require(
            all(
                p[0] <= v <= p[1] and p[1] - p[0] < float(SHIFT) / 2
                for p, v in zip(bins, predicted, strict=True)
            ),
            "Not enough local clock precision to resolve the target",
        )
        readings[name] = dict(
            raw_quadrature_counts=counts,
            near_over_sender=bins[0],
            held_over_sender=bins[1],
        )
    require(
        readings["one_receiver_only"]["near_over_sender"][0] > 1
        and readings["one_receiver_only"]["held_over_sender"][0]
        < 1
        < readings["one_receiver_only"]["held_over_sender"][1]
        and readings["both_receivers"]["held_over_sender"][0] > 1
        and readings["emitter_only"]["held_over_sender"][1] < 1,
        "Held receiver cannot distinguish the programmed alternatives",
    )
    for a, b in (
        ("one_receiver_only", "both_receivers"),
        ("one_receiver_slow", "emitter_only"),
    ):
        x, y = readings[a], readings[b]
        left, right = "near_over_sender", "held_over_sender"
        require(
            max(x[left][0], y[left][0]) < min(x[left][1], y[left][1])
            and (x[right][1] < y[right][0] or y[right][1] < x[right][0]),
            "The held reader did not break a near-clock ambiguity",
        )
    return readings


def outward(interval):
    return [floor(interval[0] * 10**10) / 10**10, ceil(interval[1] * 10**10) / 10**10]


def experiment(archive):
    small_sphere = level_one(archive)
    first = level_202(archive, 3000)
    second = level_202(archive, 7904)
    require(first == second, "Level 202 clock attachment differs between cuts")
    return dict(
        release=small.RELEASE,
        manifests=MANIFESTS,
        geometry_audit=compare_geometry(),
        level1=small_sphere,
        level202=first,
        nominal_material_exposure_per_programmed_update="pi/6",
        simulated_shots_per_quadrature=SHOTS,
        simulated_joint_coverage_lower=0.99,
        qualified_clock_gain_readers={
            "level1": clock_bank(small_sphere["detected_current_marks"]),
            "level202": clock_bank(first["detected_current_marks"]),
        },
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=DEFAULT)
    mode = cli.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    data = experiment(args.archive)
    receipt = HERE / "receipt.json"
    if args.write:
        receipt.write_text(json.dumps(data, indent=2) + "\n")
    else:
        require(matches(receipt, data), "Different paired-clocks receipt")
    for level in ("level1", "level202"):
        print(level, data[level]["detected_current_marks"])
        for tag, arm in data["qualified_clock_gain_readers"][level].items():
            print(tag, arm["near_over_sender"], arm["held_over_sender"])
