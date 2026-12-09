"""Recognize a marked round trip with two local material clocks on the weighed aperture."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations, product
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from .....electric import ElectricField, swap_term
from ....gravity_submissions.receiver_ports import experiment as ports
from .. import material_hands as hands
from ..material_scattering import experiment as scatter

HERE = Path(__file__).resolve().parent
HOME, FAR = (42, 53), ((251, 249), (254, 249))
CASES = ("higher", "reference", "turnaround_wait", "inbound_hold")


def trace(raw, faces, tag, exchange, reply, hold=None):
    field = ElectricField(raw, raw, faces=faces)

    def move(a, b, left, right):
        field.apply_term(a, b, swap_term(left, right, field.read(a, b)))

    move(249, 251, 1, 4)
    records = []
    for appointment in range(9):
        records.append(tuple(field.read(*edge) for edge in (*FAR, HOME, (203, 200))))
        if appointment == 0 and tag:
            move(53, 42, 0, 5)
        if appointment == 1 and tag:
            move(53, 42, 5, 0)
        if appointment == 3 and exchange:
            move(203, 200, 5, 1)
        if appointment == reply:
            move(249, 202, 4, 6)
        if reply is not None and appointment == reply + 1:
            move(249, 202, 6, 4)
        if appointment != hold:
            field.step()
    return records


def distance(x, y):
    return max(abs(a - b) for a, b in zip(x, y, strict=True))


def separation(books):
    return min(distance(a, b) for left, right in combinations(books, 2)
               for a in books[left] for b in books[right])


def word_inputs(base, nodes, edges, words):
    for _, values in words:
        raw = base.copy()
        for (u, v), value in zip(edges, values, strict=True):
            a, b = nodes[u], nodes[v]
            raw[min(a, b), max(a, b)] = value if a < b else -value
        yield raw


def detector(inputs, faces):
    labels = list(product((False, True), repeat=2))
    receive = {label: set() for label in labels}
    early = {False: set(), True: set()}
    returning = {label: set() for label in labels}
    for raw in inputs:
        for tag, exchange in labels:
            out = trace(raw, faces, tag, exchange, None)
            early[tag].add(tuple(x for row in out[:4] for x in row[:2]))
            receive[tag, exchange].add(out[4][:2])
        for exchanged, replied in labels:
            reflected = trace(raw, faces, True, exchanged, 4 if replied else None)
            returning[exchanged, replied].add(tuple(row[2] for row in reflected[5:8]))
    overlap = len(early[False] & early[True])
    assert overlap and separation(receive) == separation(returning) == Q(1, 243)
    return receive, returning, overlap


def run(archive=None):
    chart, nodes, edges, words, h, _, selectors = scatter.meter.chamber(archive)
    stored = json.loads((ports.HERE / "three_incident_faces.json").read_bytes())
    apparatus = json.loads((hands.HERE / "material-hands.json").read_bytes())["apparatus"]
    if archive is not None:
        folder = archive / chart["release"] / "observations" / chart["run"]
        assert ports.acquire(folder) == stored
        assert hands.acquire_apparatus(archive, chart) == apparatus
    faces, _, base = ports.bench(stored, chart)
    optics = chart["faces"] + [faces[0]]
    for owner, observed in ((249, (1, 1)), (251, (1, 0)), (254, (0, 0)), (202, (2, -3))):
        row = stored[str(owner)]
        assert (row["load"], row["electric"][6]) == observed
    # 249--251 and 249--254 belong to the active hexagons; the latter holds
    # a neutral single and a vacancy after the preparatory full exchange.
    hands.check_clock_actions([apparatus["mounts"][0], {"loads": [1, 0], "charges": [0, 0]}])
    for stock in (0, 4):
        launch = swap_term(stock, 6, 0)
        restore = swap_term(launch.left, launch.right, 17)
        assert launch.flux == -3 and (restore.left, restore.right, restore.flux) == (stock, 6, 20)
    inputs = list(word_inputs(base, nodes, edges, words))
    assert len(inputs) == 30
    receiver, home, overlap = detector(inputs, optics)
    far_classes = {point: lab for lab, group in receiver.items() for point in group}
    home_classes = {point: lab for lab, group in home.items() for point in group}
    before_or_without_reply = set()
    incident = {False: [], True: []}
    for raw in inputs:
        blank = trace(raw, optics, False, False, None)
        tagged = trace(raw, optics, True, False, None)
        for tag, tr in ((False, blank), (True, tagged)):
            incident[tag].append(tr[3][3])
        assert [b[:2] for b in blank[:3]] == [t[:2] for t in tagged[:3]]
        assert ports.difference(tagged[3][:2], blank[3][:2]) == (Q(1, 243), 0)
        for tag, exchange in product((False, True), repeat=2):
            out = trace(raw, optics, tag, exchange, None)
            received, seen_exchange = far_classes[out[4][:2]]
            assert (received, seen_exchange) == (tag, exchange)
            if not received:
                continue
            for reply, hold, return_at in ((4, None, 7), (5, 4, 8), (4, 5, 8)):
                actual = trace(raw, optics, tag, exchange, reply, hold)
                withheld = trace(raw, optics, tag, exchange, None, hold)
                assert all(actual[k][2] == withheld[k][2] for k in range(return_at))
                assert actual[return_at][2] - withheld[return_at][2] == -Q(1, 243)
                for record, bit in ((actual, True), (withheld, False)):
                    # Both controls use the same home decoder, with no hold flag.
                    history = tuple(row[2] for row in record[return_at - 2:return_at + 1])
                    assert home_classes[history] == (exchange, bit)
                    for k in (7, 8):
                        if not bit or k < return_at:
                            before_or_without_reply.add(tuple(row[2] for row in record[k - 2:k + 1]))
    yes = home[False, True] | home[True, True]
    assert min(distance(x, y) for x in yes for y in before_or_without_reply) == Q(1, 243)
    held, equal, energy, _, _ = scatter.source_mixtures(h, selectors)
    exchange_contrasts = {}
    for name, arms in (("weighed", held), ("equal_energy", equal)):
        contrast = arms[0] - arms[1]
        probs = [scatter.prob(f, 120) for f in incident[True]]
        prediction = sum(scatter.interval(w) * p for w, p in zip(contrast, probs, strict=True))
        exchange_contrasts[name] = scatter.enclosure(prediction)
    assert exchange_contrasts["weighed"][1] < 0 or exchange_contrasts["weighed"][0] > 0
    # Each listed stamp is acquired on its own fresh ensemble. One sender
    # clock advance is parked while its stock is away during emission.
    rng = np.random.default_rng(5324920261209)
    radius = sqrt(log(2 * 4 * len(CASES) / 0.01) / (2 * hands.SHOTS)) + 1e-12
    cases = {}
    for case in CASES:
        return_at = 7 if case in ("higher", "reference") else 8
        transmit_at = 5 if case == "turnaround_wait" else 4
        actions = [Q(2, 5), Q(2, 5) + Q(return_at - 1, 5),
                   Q(3, 10) + Q(4, 5), Q(3, 10) + Q(transmit_at, 5)]
        count_banks = [hands.phase_count(a, rng, radius) for a in actions]
        phases = [row[1] for row in count_banks]
        duration = hands.spacing(phases[:2])[0]
        turnaround = hands.spacing(phases[2:])[0]
        # Immediate recognition/reply is one event. Both destructive reads
        # in the illustration refer to copies halted at that same event.
        assert duration[0] < float(actions[1] - actions[0]) < duration[1]
        assert turnaround[0] <= float(actions[3] - actions[2]) <= turnaround[1]
        cases[case] = dict(counts=[n for n, _ in count_banks], phase_intervals=phases,
                           home_elapsed=duration, receiver_turnaround=turnaround,
                           returned_at=return_at, answered_at=transmit_at)
    assert cases["turnaround_wait"]["receiver_turnaround"][0] > cases["inbound_hold"]["receiver_turnaround"][1]
    return dict(
        release=chart["release"], run=chart["run"], manifest_sha256=ports.PIN,
        receiver_inputs_sha256=sha256((ports.HERE/"three_incident_faces.json").read_bytes()).hexdigest(),
        source_words=len(inputs), weighed_energy_difference=str(energy), tag_front=[3,"1/243","0"],
        shared_histories_through_front=overlap, tag_identified_at=4,
        far_and_home_class_gaps=["1/243","1/243"], first_reply_at_home=[7,"-1/243"],
        charged_exchange_probability_contrast_action_120=exchange_contrasts,
        shots_per_phase=hands.SHOTS, simultaneous_coverage=0.99,
        stamp_order=["53 emits","53 recognizes reply","249 recognizes tag","249 replies"], cases=cases)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Enable assertions for the instrument replay")
    receipt = run(args.archive)
    path = HERE / "result.json"
    if args.write:
        path.write_text(json.dumps(receipt, indent=2) + "\n")
    else:
        assert json.loads(path.read_bytes()) == receipt
        print("Verified all 30 open-source words, both optical decoders and both material clocks.")
