"""Compare opposite material-contact orders on one held source and a matched light return."""

import argparse
from copy import deepcopy
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import asin, atan2, ceil, floor, log, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...stress.strain import ranging, shared_range, spectroscopy as spec


HERE = Path(__file__).resolve().parent
STRAIN = spec.HERE
TAU = pi / 8  # Chosen by the separate clock, independent of source gap.
CLOCK_SHOTS, PARITY_SHOTS = 2**23, 2**17
CHANNELS = 512  # Upper bound across all three panels and orders.
SEED = 2026120747


def outward(value):
    return [floor(value[0] * 1e7) / 1e7, ceil(value[1] * 1e7) / 1e7]


def tilted_halfturn(v, d, j):
    axis = (-j, 0, d)
    norm = j * j + d * d
    dot = sum(x * y for x, y in zip(v, axis, strict=True))
    return tuple(2 * dot * x / norm - y for x, y in zip(axis, v, strict=True))


def source_read(settings, word, rng):
    # Each opening is conditioned on its measured parity and both outputs are retained.
    probabilities = []
    for parity in (1, -1):
        v = np.array([1, parity], dtype=complex) / sqrt(2)
        for name in word:
            d, j = settings[name]
            h = (float(d) * spec.Z - float(j) * spec.X) / 2
            v = expm(-1j * TAU * h) @ v
        probabilities.extend(np.abs(v) ** 2 / 2)
    c = sum(p * w for p, w in zip(probabilities, (1, -1, -1, 1), strict=True))
    assert abs(sum(probabilities) - 1) < 1e-13
    assert abs(probabilities[0] + probabilities[2] - 0.5) < 1e-12
    counts = rng.multinomial(PARITY_SHOTS, probabilities)
    observed = (counts[0] - counts[1] - counts[2] + counts[3]) / PARITY_SHOTS
    error = 2 * sqrt(log(2 * CHANNELS / 0.01) / (2 * PARITY_SHOTS))
    assert abs(observed - c) < error
    return dict(
        ordered_settings=word,
        parity_then_position_counts=counts.tolist(),
        expected_tagged_location=round(c, 12),
        expected_untagged_left_probability="1/2",
        measured_tagged_location=outward((observed - error, observed + error)),
    )


def clock_reads(rng, clock_pair):
    h, preps = spec.hand_chip()
    # The two port modes are obtained from the native twelve-port Hamiltonian.
    # The third clock is an independently held one-vacancy pair with unit gap.
    means = []
    for t in (0, TAU, 2 * TAU):
        mode = [
            [float(abs((expm(-1j * t * h) @ v)[0]) ** 2) for v in pair.T]
            for pair in preps
        ]
        reference = expm(1j * t * spec.X / 2) @ np.array([1, 0])
        z = float((reference.conj() @ spec.Z @ reference).real)
        y = float((reference.conj() @ spec.Y @ reference).real)
        means.append([*mode, [(1 + z) / 2, (1 + y) / 2]])
    counts = rng.binomial(CLOCK_SHOTS, means)
    gains = [spec.GAIN, spec.GAIN, 0.5]
    offsets = [1 / 6, 1 / 6, 0.5]
    frequencies = [*spec.GAPS, 1.0]
    error = sqrt(log(2 * CHANNELS / 0.01) / (2 * CLOCK_SHOTS))
    durations = []
    for start, end in zip(counts, counts[1:]):
        arms = []
        for j, (g, off, w) in enumerate(zip(gains, offsets, frequencies, strict=True)):

            def phase(pair):
                x, y = pair / CLOCK_SHOTS - off
                return atan2(y, x)

            angle = (phase(end[j]) - phase(start[j])) % (2 * pi)
            phase_error = 2 * asin(sqrt(2) * error / g)
            assert phase_error < angle < pi - phase_error
            arms.append(((angle - phase_error) / w, (angle + phase_error) / w))
        common = max(a for a, b in arms), min(b for a, b in arms)
        assert TAU - 0.008 < common[0] < TAU < common[1] < TAU + 0.008
        durations.append(
            dict(by_slow_fast_held=[outward(a) for a in arms], common=outward(common))
        )
    return dict(
        held_clock=clock_pair,
        frequencies=["(5−√5)/2", "(5+√5)/2", "1"],
        counts_at_start_switch_finish=counts.tolist(),
        elapsed_per_leg=durations,
    )


def light_record(panel, delay=0):
    taps, loops, faces = (
        panel["taps"],
        panel["outward_and_return_windings"],
        panel["signal_faces"],
    )
    circuits = panel["writing_circuits"]
    edges = {
        ranging.edge(a, b) for f in [*faces, *loops] for a, b in ranging.sides(tuple(f))
    }
    edges.update(ranging.edge(c["pilot_station"], c["charged_spare"]) for c in circuits)
    phases = ranging.hands(panel["clock_faces"], taps)
    results = []
    for sender in (0, 1):
        receiver = 1 - sender
        f = ranging.ElectricField(edges, faces=faces)
        shared_range.circuit_write(f, loops[sender], circuits[sender], 1)
        assert f.read(*taps[receiver]) == 0
        f.step()
        received = f.read(*taps[receiver])
        assert received
        for _ in range(delay):
            f.step()
        blank = deepcopy(f)
        shared_range.circuit_write(f, loops[receiver], circuits[receiver], -1)
        assert f.read(*taps[sender]) == blank.read(*taps[sender])
        f.step()
        blank.step()
        returned = f.read(*taps[sender]) - blank.read(*taps[sender])
        assert returned
        records = dict(
            first_at_receiver=str(received),
            reply_at_sender=str(returned),
            emission=phases[sender][0],
            receiver_mark=phases[receiver][1],
            receiver_reply=phases[receiver][1 + delay],
            return_mark=phases[sender][2 + delay],
        )

        def decode(owner, p):
            return ranging.phase_table((5, 7)[owner])[tuple(map(Q, p))]

        elapsed = decode(sender, records["return_mark"]) - decode(
            sender, records["emission"]
        )
        wait = decode(receiver, records["receiver_reply"]) - decode(
            receiver, records["receiver_mark"]
        )
        assert elapsed == 2 + delay and wait == delay
        results.append(
            dict(
                **records,
                raw_radar_range=str(Q(elapsed, 2)),
                corrected_radar_range=str(Q(elapsed - wait, 2)),
            )
        )
    return results


def run(archive):
    park = spec.pinned(STRAIN.parent / "park.json", spec.PARK_SHA)
    tr = spec.pinned(spec.INPUT / "sphere-transfer.json", spec.TRANSFER_SHA)
    paths = [
        STRAIN / name for name in ("ranging.json", "ruler.json", "spectroscopy.json")
    ]
    ranges, ruler, spectra = [json.loads(p.read_bytes()) for p in paths]
    assert (
        ranges["run_manifest_sha256"]
        == ruler["manifest_sha256"]
        == spectra["manifests"]
        == park["manifests"]
    )
    rng = np.random.default_rng(SEED)
    panels = {}
    for key in ("level2", "level202-r3000", "level202-r7904"):
        if key == "level2":
            row = spec.st.small_rows(archive, key)[1]
            source = next(
                s for s in tr["small_spheres"][key]["sources"] if s["roles"][2] == 304
            )
            parent = park["panels"][key]
            optics = ranges["panels"][key]
        else:
            cut = int(key.split("-r")[1])
            row = spec.st.mounted_rows(archive, cut)
            source = tr["level202"]
            parent = park["panels"]["level202-r3000"]
            optics = ranges["panels"]["3000"]
        at = spec.st.services(row)
        interventions, settings = spec.blocks(at, parent, source)
        assert (
            optics["dimer"]
            == spectra["panels"][key]["dimer"]
            == ruler["geometry"][key]["dimer"]
        )
        live_clock = ruler["geometry"][key]["independent_material_clock"]
        assert live_clock[1] in at(live_clock[0]) and len(at(live_clock[0])) == len(
            at(live_clock[1])
        )
        assert not set(live_clock) & {x for pair in interventions for x in pair}
        boundary = {
            ranging.edge(v, w) for v in live_clock for w in at(v) if w not in live_clock
        }
        assert boundary == {
            tuple(e) for e in ruler["geometry"][key]["clock_exterior_exchange_holds"]
        }
        assert not (
            {*live_clock, *(x for e in boundary for x in e)} & set(optics["dimer"])
        )
        left, right = settings["left"], settings["right"]
        v = (Q(1), Q(0), Q(0))
        lr = tilted_halfturn(tilted_halfturn(v, *left), *right)
        rl = tilted_halfturn(tilted_halfturn(v, *right), *left)
        assert lr == (Q(3713, 4225), 0, Q(2016, 4225)) and rl == (lr[0], 0, -lr[2])
        orders = {}
        for a, b in [
            ("left", "right"),
            ("right", "left"),
            ("intact", "symmetric"),
            ("symmetric", "intact"),
            ("left", "left"),
        ]:
            arms = source_read(settings, [a, b], rng)
            timer = clock_reads(rng, live_clock)
            if (a, b) == ("left", "right"):
                assert arms["measured_tagged_location"][0] > 0.45
            if (a, b) == ("right", "left"):
                assert arms["measured_tagged_location"][1] < -0.45
            if (a, b) in (("left", "right"), ("right", "left")):
                # Duhamel gives |change of an expectation| ≤ Ω |time error| on each leg.
                # Compare the measured individual dwell boxes against the exact half-turn.
                errors = [
                    max(abs(v - pi / sqrt(65)) for v in leg["common"])
                    for leg in timer["elapsed_per_leg"]
                ]
                margin = float(lr[2]) - sqrt(65) * sum(errors)
                assert margin > 0.29
                arms["minimum_signed_correlation_from_independent_clock_boxes"] = (
                    floor(margin * 10**5) / 10**5
                )
            # A quiet hold on each half is triggered by the same local optical landmarks,
            # with a material exposure per field step commissioned by the independent hands.
            orders[a + "_" + b] = dict(
                source=arms,
                material_clocks=timer,
                optical_emission_to_return=light_record(optics),
            )
        equal_order = orders["left_right"]["optical_emission_to_return"]
        assert all(
            v["optical_emission_to_return"] == equal_order for v in orders.values()
        )
        panels[key] = dict(
            owners=optics["dimer"],
            withdraw_left_then_right_contact=interventions,
            generator_detuning_and_exchange={
                k: list(map(str, v)) for k, v in settings.items()
            },
            matched_orders=orders,
            extra_field_turnaround_control=light_record(optics, 1),
        )
    return dict(
        release=park["release"],
        run_manifest_sha256=park["manifests"],
        input_sha256={p.name: sha256(p.read_bytes()).hexdigest() for p in paths},
        measured_preparation_sha256=spec.PARK_SHA,
        seed=SEED,
        shots_per_port_or_held_probability=CLOCK_SHOTS,
        shots_per_joint_parity_location=PARITY_SHOTS,
        simultaneous_coverage=0.99,
        declared_clock_dwell="π/8",
        exact_halfturn_dwell="π/√65",
        exact_halfturn_correlations_first_minus_reversed=["2016/4225", "-2016/4225"],
        panels=panels,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, default=spec.st.DEFAULT)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions for the joint comparison")
    data = json.dumps(run(args.archive), indent=2) + "\n"
    path = HERE / "readings.json"
    if args.write:
        path.write_text(data)
    elif path.read_text() != data:
        raise SystemExit("Clock and source readings differ")
    print(
        "Verified opposite material orders with matched local clocks and echoed signs."
    )
