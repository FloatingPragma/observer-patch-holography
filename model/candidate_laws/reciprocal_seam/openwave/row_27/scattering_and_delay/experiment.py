"""Recover original launch and scattering currents from two observers on the weighed aperture."""

import argparse
import json
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

from ....electric import ElectricField, swap_term
from ...gravity_submissions.receiver_ports import experiment as ports
from ..tagged_clock_survey.clocked_echo import experiment as echo
from .spectrum import compare
from .transfer import TAPS, certify, decode, first_coefficients, rational_transfer

HERE = Path(__file__).resolve().parent
LENGTH = 11
TAG = (53, 42, 0, 5)
CONTACT = (203, 200, 5, 1)
PILOT = (254, 242, 0, 1)


def trace(raw, faces, events, length=LENGTH):
    field = ElectricField(raw, raw, faces=faces)

    def act(a, b, left, right):
        field.apply_term(a, b, swap_term(left, right, field.read(a, b)))

    act(
        249, 251, 1, 4
    )  # Same neutral-hand installation as the archived two-clock experiment.
    result = []
    for mark in range(length):
        result.append(tuple(field.read(*tap) for tap in TAPS))
        for event in events.get(mark, ()):
            act(*event)
        field.step()
    return result


def restored(events, contact=False):
    # Launch, or control contact, followed by the inverse material exchange on the next mark.
    plan = {}
    for time, act in events:
        plan.setdefault(time, []).append(act)
        if act != CONTACT or contact:
            a, b, left, right = act
            plan.setdefault(time + 1, []).append((a, b, right, left))
    return plan


def difference(left, right):
    return [
        tuple(a - b for a, b in zip(p, q, strict=True))
        for p, q in zip(left, right, strict=True)
    ]


def paired_filter(data):
    def value(n, tap):
        return data[n][tap] if n >= 0 else Q(0)

    return [
        value(n - 1, 0) + 9 * value(n, 1) - 12 * value(n - 1, 1) + 9 * value(n - 2, 1)
        for n in range(len(data))
    ]


def run(archive):
    chart, nodes, edges, words, generator, _, selectors = ports.original.meter.chamber(
        archive
    )
    original = (ports.HERE / "three_incident_faces.json").read_bytes()
    readings = json.loads(original)
    if archive:
        assert (
            ports.acquire(archive / chart["release"] / "observations" / chart["run"])
            == readings
        )
    pieces, _, base = ports.bench(readings, chart)
    faces = chart["faces"] + [pieces[0]]
    assert chart["manifest_sha256"] == ports.PIN
    assert any((228, 248) in list(zip(f, f[1:] + f[:1])) for f in faces)
    matrix = rational_transfer(faces)
    certificate = certify(matrix)
    kernels = first_coefficients(matrix, LENGTH)
    inputs = list(echo.word_inputs(base, nodes, edges, words))
    assert len(inputs) == 30
    peak = None
    for raw in inputs:
        blank = trace(raw, faces, {})
        for delay, exchange in ((0, 0), (0, 1), (1, 0), (1, 1)):
            schedule = [(delay, TAG)] + ([(3, CONTACT)] if exchange else [])
            data = difference(trace(raw, faces, restored(schedule)), blank)
            recovered = decode(data, kernels)
            target = [
                (-3 * (i == delay) + 3 * (i == delay + 1), 4 * exchange * (i == 3))
                for i in range(len(recovered))
            ]
            assert recovered == target
            assert paired_filter(data) == [0] * LENGTH
            for i in range(LENGTH):
                predicted = tuple(
                    sum(
                        kernels[j, k][i - t] * v[k]
                        for t, v in enumerate(target[: i + 1])
                        for k in (0, 1)
                    )
                    for j in range(3)
                )
                assert predicted == data[i]
        side = difference(trace(raw, faces, restored([(0, PILOT)])), blank)
        assert paired_filter(side) == [0, 1] + [0] * (LENGTH - 2)
        # Mix one restored native event per copy (or no event). Signs below
        # are differences of two nonnegative booking lotteries of size 4096.
        polynomial = certificate["upstream_polynomial"]
        samples = [
            (4 * c, difference(trace(raw, faces, restored([(t, TAG)])), blank))
            for t, c in enumerate(polynomial)
        ]
        samples.append(
            (
                3,
                difference(
                    trace(raw, faces, restored([(2, CONTACT)], contact=True)), blank
                ),
            )
        )
        combined = [
            tuple(
                sum(Q(w, 4096) * sample[n][k] for w, sample in samples)
                for k in range(3)
            )
            for n in range(LENGTH)
        ]
        assert all(a == b == 0 for a, b, _ in combined)
        assert combined[2][2] == Q(3, 1024)  # First independent arrival on 228→248.
        peak = combined[2][2]
    parent_raw = (echo.HERE / "result.json").read_bytes()
    parent = json.loads(parent_raw)
    assert (
        parent["source_words"] == len(inputs) and parent["manifest_sha256"] == ports.PIN
    )
    contrasts = parent["charged_exchange_probability_contrast_action_120"]
    held, equal, energy, _, _ = echo.scatter.source_mixtures(generator, selectors)
    assert Q(energy) == Q(parent["weighed_energy_difference"])
    probabilities = []
    for raw in inputs:
        marked = echo.trace(raw, faces, True, False, None)[3][3]
        unmarked = echo.trace(raw, faces, False, False, None)[3][3]
        probabilities.append(
            (echo.scatter.prob(marked, 120), echo.scatter.prob(unmarked, 120))
        )
    spectra = {
        name: compare(arms, probabilities, matrix)
        for name, arms in (("weighed", held), ("equal_energy", equal))
    }
    for name, group in spectra.items():
        assert group["source_probability_contrast_tag_on"] == contrasts[name]

    return dict(
        release=chart["release"],
        run=chart["run"],
        manifest_sha256=ports.PIN,
        enrollment_sha256=sha256(original).hexdigest(),
        two_clock_receipt_sha256=sha256(parent_raw).hexdigest(),
        readers=TAPS,
        source_energy_contrast=float(Q(parent["weighed_energy_difference"])),
        incoming_signed_currents=["53 to 42", "203 to 200"],
        contact_action=120,
        spectra=spectra,
        admitted_source_words=len(inputs),
        source_and_delay_cases=4 * len(inputs),
        measured_reads_per_trace=LENGTH,
        reconstruction_latency_local_readings=2,
        first_extra_station_lottery_contrast=str(peak),
        lottery_signed_quotas=[4 * v for v in certificate["upstream_polynomial"]] + [3],
        copies_per_lottery=4096,
        side_pilot_filtered_trace=[0, 1] + [0] * (LENGTH - 2),
        **certificate,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--archive", type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Run the scientific checks with assertions enabled")
    result = json.dumps(run(args.archive), indent=2) + "\n"
    dest = HERE / "result.json"
    if args.write:
        dest.write_text(result)
    elif result != dest.read_text():
        raise SystemExit("Archived transfer certificate differs")
    else:
        print(
            "Verified exact transfer, both control lotteries and two-station recovery on 30 source words."
        )
