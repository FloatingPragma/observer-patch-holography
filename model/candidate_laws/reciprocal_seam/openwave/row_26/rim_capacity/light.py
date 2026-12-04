"""Compare two named electrical marks, the side of arrival and the sender's own reply clock."""

import argparse
from dataclasses import replace
import json
from pathlib import Path

import numpy as np

from ....electric import ElectricField
from ...row_03.local_clock_fringe.observer_readout import sample_clock, decode_clock
from ...row_29.finite_pulse import STEP, edge, sides
from ...row_29.spatial_carrier import camera_charts, prepare_wave, source
from ..agreed_records.replay import (
    ARCHIVE,
    MANIFESTS,
    mounted_rows,
    enrolled_graph,
    require,
)
from .mobile import FACE_KEYS

HERE = Path(__file__).resolve().parent
LAST = 16


def trace(faces, edges, initial, body, mark, reflect, delayed):
    active = faces if reflect else faces[1:]
    field = ElectricField(edges, {e: initial.read(*e) for e in edges}, faces=active)
    if mark:
        for a, b in sides(faces[body]):
            field._put(a, b, field.read(a, b) + 3 * mark)
    history = []
    for i in range(LAST + 1):
        history.append(tuple(field.read(*e) for e in edges))
        if i != LAST and not (delayed and i == 1):
            field.step(STEP)
    return history


def interval(bank, idx):
    times, errors = decode_clock(bank)
    return (float(max(times[idx] - errors)), float(min(times[idx] + errors)))


def run(archive):
    row = mounted_rows(archive, 7904)
    enrolled = enrolled_graph(row)
    _, charts = camera_charts()
    full = charts["archived_enrollment"]
    chart = replace(full, faces={k: full.faces[k] for k in FACE_KEYS})
    faces = list(chart.faces.values())
    rims = [{edge(*e) for e in sides(f)} for f in faces]
    edges = sorted(set.union(*rims))
    require(
        all(b in enrolled(a).values() for a, b in edges), "Unenrolled directional tap"
    )
    centre_heads = [next(iter(rims[i] & rims[2])) for i in (1, 3)]
    sender = min(rims[4] - rims[3])
    receiver = min(rims[0] - rims[1])
    park, stocks, routes, _ = source(chart)
    fields = [
        prepare_wave(chart, park, stocks, routes, {FACE_KEYS[0]: n}) for n in range(3)
    ]

    def marked(w, side, sign=1, reflect=True, hold=False):
        sig = trace(faces, edges, w, side, sign, reflect, hold)
        bg = trace(faces, edges, w, side, 0, reflect, hold)
        return [
            [a - b for a, b in zip(v, u, strict=True)]
            for v, u in zip(sig, bg, strict=True)
        ]

    def first(records, head):
        return next(t for t, r in enumerate(records) if r[edges.index(head)])

    all_arms = []
    for w in fields:
        incoming = marked(w, 4)
        opposite = marked(w, 0)
        reverse = marked(w, 4, -1)
        parked = marked(w, 4, reflect=False)
        require(
            all(
                a == -b
                for v, u in zip(incoming, reverse, strict=True)
                for a, b in zip(v, u, strict=True)
            ),
            "Receivers lost the tag's signature",
        )
        reply = [
            [a - b for a, b in zip(v, u, strict=True)]
            for v, u in zip(incoming, parked, strict=True)
        ]
        hold = marked(w, 4, hold=True)
        hold_park = marked(w, 4, reflect=False, hold=True)
        hold_reply = [
            [a - b for a, b in zip(v, u, strict=True)]
            for v, u in zip(hold, hold_park, strict=True)
        ]
        all_arms.append((incoming, reply, opposite, hold_reply))
    require(
        all(x == all_arms[0] for x in all_arms), "A source changes the corrected tag"
    )
    incoming, reply, opposite, hold = all_arms[0]
    sides_read = [[first(arm, t) for t in centre_heads] for arm in (incoming, opposite)]
    arrive = first(incoming, receiver)
    echo = first(reply, sender)
    late = first(hold, sender)
    require(
        sides_read[0][0] > sides_read[0][1]
        and sides_read[1][0] < sides_read[1][1]
        and late == echo + 1
        and 0 < arrive < echo,
        "The side or return control failed",
    )
    # The second identified mark is launched by an opposite physical winding
    # five matched exposures later. Verify launch custody against prepare_wave,
    # then advance one continuous field and separate the marks at the receiver
    # using an otherwise identical single-launch copy.
    sep = 5
    for w, (first_trace, _, _, _) in zip(fields, all_arms, strict=True):
        direct = prepare_wave(chart, w, stocks, routes, {FACE_KEYS[4]: 1})
        reverse_launch = prepare_wave(chart, w, stocks, routes, {FACE_KEYS[4]: -1})
        signed_increment = [reverse_launch.read(*e) - w.read(*e) for e in edges]
        require(
            all(
                direct.read(*e) - w.read(*e)
                == first_trace[0][i]
                == -signed_increment[i]
                for i, e in enumerate(edges)
            ),
            "Different physical launch",
        )
        signal = ElectricField(edges, {e: direct.read(*e) for e in edges}, faces=faces)
        one = ElectricField(edges, {e: direct.read(*e) for e in edges}, faces=faces)
        residual = []
        for t in range(LAST + 1):
            if t == sep:
                for (a, b), increment in zip(edges, signed_increment, strict=True):
                    signal._put(a, b, signal.read(a, b) + increment)
            residual.append([signal.read(*e) - one.read(*e) for e in edges])
            signal.step(STEP)
            one.step(STEP)
        require(
            first(residual, receiver) == sep + arrive
            and all(
                v == [-k for k in first_trace[i]] for i, v in enumerate(residual[sep:])
            ),
            "Changed frequency or identity of the delayed second mark",
        )
    t = np.arange(LAST + 1, dtype=float) * 0.4
    rng = np.random.default_rng(2026120427)
    hands = {}
    energy_arms = [0, 27, 108]
    for energy in energy_arms:
        launch_bank = sample_clock(rng, t)
        # The receiver starts its own elapsed clock at the first arrival.
        arrival_bank = sample_clock(rng, t)
        out = interval(launch_bank, sep)
        inc = interval(arrival_bank, sep)
        normal = interval(launch_bank, echo)
        wait = interval(launch_bank, late)
        require(
            wait[0] > normal[1] and out[0] <= 2 <= out[1] and inc[0] <= 2 <= inc[1],
            "The independent clocks fail their reference or deliberate wait",
        )
        hands[energy] = dict(
            sender_mark_spacing_interval=out,
            receiver_mark_spacing_interval=inc,
            sender_return_interval=normal,
            sender_extra_wait_interval=wait,
            clock_hits_sender=launch_bank.tolist(),
            clock_hits_receiver=arrival_bank.tolist(),
        )
    blank = hands[0]["sender_return_interval"]
    for arm in hands.values():
        normal = arm["sender_return_interval"]
        contrast = (normal[0] - blank[1], normal[1] - blank[0])
        require(
            contrast[0] <= 0 <= contrast[1], "Return contrast resolves a source shift"
        )
        arm["sender_return_minus_blank_interval"] = contrast
    return dict(
        manifest_sha256=MANIFESTS["level202-r7904"],
        sender_tap=sender,
        receiver_tap=receiver,
        central_direction_taps=centre_heads,
        side_first_readings=sides_read,
        field_energy_arms=energy_arms,
        identified_arrivals=[arrive, arrive + sep],
        reply_first=echo,
        held_reply_first=late,
        raw_changes_compared_per_trace=len(edges) * (LAST + 1),
        source_corrected_traces_equal=True,
        clock_units_per_appointment=0.4,
        clock_readings_by_energy=hands,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path, default=ARCHIVE)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    out = json.dumps(run(args.archive), indent=2) + "\n"
    if args.verify:
        require(out == (HERE / "light.json").read_text(), "Optical experiment changed")
        print(
            "Verified the signed marks, two-end clocks, direction reversal and held reply control."
        )
    else:
        print(out, end="")
