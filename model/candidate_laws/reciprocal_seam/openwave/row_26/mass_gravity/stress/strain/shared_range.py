"""Exchange four independently chosen signs without resetting the native field."""

from copy import deepcopy
from fractions import Fraction as Q
from hashlib import sha256
import json

from . import ranging as radar


def sign(value):
    return int(value > 0) - int(value < 0)


def circuit_write(field, loop, circuit, direction):
    """A completed native charged-pilot commutator on the current field."""
    anchor, spare = circuit["pilot_station"], circuit["charged_spare"]
    k = loop.index(anchor)
    ring = loop[k:] + loop[:k]
    if direction < 0:
        ring = [anchor, *ring[:0:-1]]
    tour = radar.sides(tuple(ring))
    stocks = {u: 4 for u in ring}
    stocks[spare] = 1
    prior = stocks.copy()

    def exchange(a, b):
        term = radar.swap_term(stocks[a], stocks[b], field.read(a, b))
        field.apply_term(a, b, term)
        stocks[a], stocks[b] = term.left, term.right

    for a, b in tour:
        exchange(a, b)
    exchange(anchor, spare)
    for a, b in reversed(tour):
        exchange(b, a)
    exchange(anchor, spare)
    assert stocks == prior


def record_panel(panel):
    taps = panel["taps"]
    loops = panel["outward_and_return_windings"]
    circuits = panel["writing_circuits"]
    faces = panel["signal_faces"]
    edges = {
        radar.edge(a, b)
        for ring in [*loops, *faces]
        for a, b in radar.sides(tuple(ring))
    }
    edges.update(radar.edge(x["pilot_station"], x["charged_spare"]) for x in circuits)
    initial = radar.ElectricField(edges, faces=faces)
    phases = radar.hands(panel["clock_faces"], taps)
    assert phases == panel["local_clock_pairs"]
    tables = [radar.phase_table(5), radar.phase_table(7)]

    def mark(owner, position):
        return tables[owner][tuple(map(Q, phases[owner][position]))]

    # Fresh unit pulses calibrate the sign of the private tap in each direction.
    gains = []
    for emitter in range(2):
        calibration = deepcopy(initial)
        circuit_write(calibration, loops[emitter], circuits[emitter], 1)
        assert calibration.read(*taps[1 - emitter]) == 0
        calibration.step()
        gains.append(calibration.read(*taps[1 - emitter]))
    assert min(map(abs, gains)) > Q(1, 20)

    def exchange(history, emitter, bit, start, *, wait=0, fault=None):
        receiver = 1 - emitter
        actual, sham = deepcopy(history), deepcopy(history)
        circuit_write(actual, loops[emitter], circuits[emitter], bit)
        assert actual.read(*taps[receiver]) == sham.read(*taps[receiver])
        actual.step()
        sham.step()
        raw = actual.read(*taps[receiver])
        quiet = sham.read(*taps[receiver])
        decoded = sign((raw - quiet) / gains[emitter])
        assert decoded == bit and raw - quiet == bit * gains[emitter]
        for _ in range(wait):
            actual.step()
        no_reply = deepcopy(actual)  # includes this very mark, plus all earlier replies
        if fault != "drop":
            # Opposite winding is the acknowledgment convention. A fault inverts it.
            circuit_write(
                actual,
                loops[receiver],
                circuits[receiver],
                decoded if fault == "flip" else -decoded,
            )
        assert actual.read(*taps[emitter]) == no_reply.read(*taps[emitter])
        actual.step()
        no_reply.step()
        back = actual.read(*taps[emitter])
        tail = no_reply.read(*taps[emitter])
        acknowledgement = -sign((back - tail) / gains[receiver])
        assert back - tail == -acknowledgement * gains[receiver]
        stamps = [
            mark(emitter, start),
            mark(receiver, start + 1),
            mark(receiver, start + 1 + wait),
            mark(emitter, start + 2 + wait),
        ]
        depart, arrive, turn, finish = stamps
        distance = (
            Q((finish - depart) - (turn - arrive), 2) if acknowledgement else None
        )
        return actual, dict(
            sender=panel["dimer"][emitter],
            input=bit,
            receiver_reading=str(raw),
            same_history_no_send=str(quiet),
            receiver_decoded=decoded,
            sender_return_reading=str(back),
            same_history_no_reply=str(tail),
            ack_decoded=acknowledgement,
            accepted=bool(acknowledgement == bit),
            local_landmarks=stamps,
            corrected_range=str(distance) if distance is not None else None,
        )

    # Branching changes just the newly chosen input. A child's generator starts
    # at the terminal field of its full parent history.
    frontier = [("", initial, "", "")]
    layers = []
    raw_errors = 0
    for depth in range(4):
        children = []
        edges_read = []
        owner = depth % 2
        for prefix, prior, log_a, log_b in frontier:
            for bit in (-1, 1):
                terminal, r = exchange(prior, owner, bit, 2 * depth)
                char = "+" if bit > 0 else "-"
                assert r["accepted"] and r["corrected_range"] == "1"
                recv_bit = "+" if r["receiver_decoded"] > 0 else "-"
                ack_bit = "+" if r["ack_decoded"] > 0 else "-"
                aa = log_a + (ack_bit if owner == 0 else recv_bit)
                bb = log_b + (recv_bit if owner == 0 else ack_bit)
                assert aa == bb == prefix + char
                new = prefix + char
                children.append((new, terminal, aa, bb))
                edges_read.append(dict(prefix=prefix, shared=new, **r))
                raw_errors += sign(Q(r["receiver_reading"]) / gains[owner]) != bit
                raw_errors += (
                    -sign(Q(r["sender_return_reading"]) / gains[1 - owner]) != bit
                )
        assert len({a for _, _, a, b in children if a == b}) == 2 ** (depth + 1)
        layers.append(edges_read)
        frontier = children
    assert raw_errors > 0
    prior, _ = exchange(initial, 0, 1, 0)
    controls = {}
    for fault in ("drop", "flip"):
        _, r = exchange(prior, 1, -1, 2, fault=fault)
        assert not r["accepted"] and r["ack_decoded"] == (0 if fault == "drop" else 1)
        controls[fault] = r
    _, r = exchange(prior, 1, -1, 2, wait=1)
    assert (
        r["accepted"]
        and r["local_landmarks"] == [2, 3, 4, 5]
        and r["corrected_range"] == "1"
    )
    controls["wait"] = r
    example = "+--+"
    checkpoints = []
    for k in (1, 2, 4):
        read = next(r for r in layers[k - 1] if r["shared"] == example[:k])
        checkpoints.append(
            dict(count=k, shared=read["shared"], range=read["corrected_range"])
        )
    return dict(
        owners=panel["dimer"],
        first_signed_tap_gains=list(map(str, gains)),
        compared_histories_including_empty=[1, *[len(layer) for layer in layers]],
        sample_word_and_echo_counts=checkpoints,
        local_phase_pairs=phases,
        edges_by_round=layers,
        controls=controls,
        decisions_disagreeing_with_unsubtracted_tap_out_of_60=raw_errors,
    )


def run():
    pin = radar.HERE / "ranging.json"
    raw = pin.read_bytes()
    ranging = json.loads(raw)
    assert ranging["panels"]["7904"] == {"matches": "3000"}
    return dict(
        release=ranging["release"],
        run_manifest_sha256=ranging["run_manifest_sha256"],
        ranging_receipt_sha256=sha256(raw).hexdigest(),
        panels={
            name: record_panel(ranging["panels"][name]) for name in ("level2", "3000")
        }
        | {"7904": {"same_native_apparatus_as": "3000"}},
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable exact checks for the phase replay.")
    data = json.dumps(run(), indent=2) + "\n"
    output = radar.HERE / "shared_range.json"
    if args.write:
        output.write_text(data)
    elif output.read_text() != data:
        raise SystemExit("Shared-range record differs")
    print("Verified all signed transcripts and acknowledged ranges on evolving fields.")
