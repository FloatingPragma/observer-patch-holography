"""Trigger and timestamp two marks by native field hands on the two source witnesses."""

import argparse
from fractions import Fraction as Q
from itertools import combinations, product
import json
from pathlib import Path

from ....electric import ElectricField, swap_term
from ..rim_capacity.acquire import ARCHIVE, require
from .two_clocks import HERE, acquire_source


def winding(field, config, j, sense):
    station, spare, _ = config["installations"][j]
    face = config["faces"][j]
    a = face.index(station)
    face = face[a:] + face[:a]
    if sense < 0:
        face = [station] + face[:0:-1]
    tour = list(zip(face, face[1:] + face[:1], strict=True))
    # Absolute pilot labels on the face may vary. The protected launch tests
    # cover all 528 primary stock exits; here each fresh sender uses its own
    # neutral and charged reserves and the actual incoming field eigenvalue.
    stocks = {s: 4 for s in face}
    stocks[spare] = 5
    prior = stocks.copy()

    def swap(a, b):
        t = swap_term(stocks[a], stocks[b], field.read(a, b))
        field.apply_term(a, b, t)
        stocks[a], stocks[b] = t.left, t.right

    for a, b in tour:
        swap(a, b)
    swap(station, spare)
    for a, b in reversed(tour):
        swap(b, a)
    swap(station, spare)
    require(stocks == prior, "Winding consumed a pilot stock")


def phase_table(eigenvalue):
    # The two six-sided faces share one oppositely oriented edge. The common
    # and differential circulation modes have face Gram eigenvalues 5 and 7.
    prev, now = Q(1), Q(1)
    out = {}
    for i in range(10):
        out[prev, now] = i
        prev, now = now, (2 - Q(eigenvalue, 9)) * now - prev
    require(len(out) == 10, "Ambiguous autonomous hand")
    return out


def read(config, currents, emitter, sign, trigger):
    edges = config["edges"]
    faces = config["faces"]
    taps = [inst[2] for inst in config["installations"]]
    base = dict(zip(edges, config["archived_field"], strict=True))
    recorded = (
        3,
        0,
    )  # Both local archived increments on the shared-owner facing heads.
    for bond, old, current in zip(
        config["birth_pairs"], recorded, currents, strict=True
    ):
        require(base[bond] == old, "Archived facing current differs")
        base[bond] += 3 * current - old
    fields = {}
    # Read a local hand and a signal on matched, sign-controlled replicas.
    # No independent hand exposure is supplied, and the second mark is
    # issued only when the local phase pair reaches the nominated landmark.
    for name in ("blank", "hand", "single", "train"):
        f = ElectricField(edges, base, faces=faces)
        if name != "blank":
            winding(f, config, 0, 1)
            winding(f, config, 1, sign)
        if name in ("single", "train"):
            winding(f, config, emitter, 1)
        fields[name] = f

    def measured(name, j):
        return fields[name].read(*taps[j])

    gains = [measured("hand", j) - measured("blank", j) for j in (0, 1)]
    require(all(abs(g) == 3 for g in gains), "Invisible native hand")
    eigen = 5 if sign == 1 else 7
    table = phase_table(eigen)
    first_phase = second_phase = launch_phase = None
    prev = [Q(1), Q(1)]
    target = 1 - emitter
    first_amplitude = second_amplitude = None
    for _ in range(9):
        now = [(measured("hand", j) - measured("blank", j)) / gains[j] for j in (0, 1)]
        pairs = list(zip(prev, now, strict=True))
        phase = [table[p] for p in pairs]
        if phase[emitter] == trigger:
            require(launch_phase is None, "Repeated local trigger")
            winding(fields["train"], config, emitter, -1)
            launch_phase = pairs[emitter]
        early = measured("single", target) - measured("hand", target)
        late = measured("train", target) - measured("single", target)
        if early and first_phase is None:
            first_phase = pairs[target]
            first_amplitude = early
        if late and second_phase is None:
            second_phase = pairs[target]
            second_amplitude = late
        prev = now
        for f in fields.values():
            f.step()
    sent = table[launch_phase] - table[Q(1), Q(1)]
    received = table[second_phase] - table[first_phase]
    require(
        received == sent == trigger
        and first_amplitude == -second_amplitude
        and abs(first_amplitude) == Q(1, 3),
        "Autonomous two-mark reading changed",
    )
    return dict(
        sent_phase=[str(v) for v in launch_phase],
        first_arrival_phase=[str(v) for v in first_phase],
        second_arrival_phase=[str(v) for v in second_phase],
        frequency_ratio=str(Q(sent, received)),
        emitted_spacing=sent,
        received_spacing=received,
        received_marks=[str(first_amplitude), str(second_amplitude)],
    )


def result(path):
    config, _ = acquire_source(path)
    records = []
    resolution = {}
    for sign, eigen in ((1, 5), (-1, 7)):
        table = phase_table(eigen)
        sep = min(
            max(abs(x - y) for x, y in zip(a, b, strict=True))
            for a, b in combinations(table, 2)
        )
        resolution[eigen] = str(sep)
        # Bound errors in both the current background subtraction and its
        # independently read initial amplitude, using native signed tap units.
        difference_error = Q(2, 1000)
        max_phase = max(abs(z) for pair in table for z in pair)
        phase_error = difference_error * (1 + max_phase) / (3 - difference_error)
        require(sep > 2 * phase_error, "Phase labels unresolved within tap precision")
        for sender, trigger in product((0, 1), (3, 4)):
            family = [
                read(config, src, sender, sign, trigger)
                for src in product((-1, 0, 1), repeat=2)
            ]
            require(
                all(r == family[0] for r in family),
                "Raw source writes change the isolated hand or signal",
            )
            records.append(
                dict(
                    mode=eigen,
                    sender=config["installations"][sender][0],
                    receiver=config["installations"][1 - sender][0],
                    trigger=trigger,
                    **family[0],
                )
            )
    return dict(
        manifests=json.loads((HERE / "readings.json").read_text())["manifests"],
        faces=config["faces"],
        birth_current_pairs=9,
        number_of_protocol_arms=72,
        min_pair_separation_by_mode=resolution,
        assumed_raw_tap_error_for_resolution="1/1000",
        arms=records,
        scope="Each local free-field hand is separated from its background by matched copies. The second mark is triggered by the sender's own field reading, and both arrivals are dated by the other witness's own field reading. The sensitivity bound is for this electric instrument. This does not establish an independent mechanic of proper time for matter.",
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    out = json.dumps(result(args.archive), indent=2) + "\n"
    if args.verify:
        require(
            out == (HERE / "autonomous.json").read_text(),
            "Changed autonomous hand readings",
        )
        print(
            "Verified two free-field hand modes, local phase triggers and all 72 source, direction and late-emission arms."
        )
    else:
        print(out, end="")
