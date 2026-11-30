"""Compare source-tag and separately addressed neutral socket transcripts."""

import argparse
from collections import defaultdict
import gzip
from itertools import product
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ...row_09.recapture import __main__ as recapture
from ..individual_outlet_aperture import __main__ as outlet
from ..original_daughter_carrier import __main__ as original
from ..selector_coherence import __main__ as selector

HERE = Path(__file__).parent
OUT = HERE / "records.json.gz"
VISITS = (0, 1, 0, 1)
EXPOSURES = (96, 192, 384, 768)
SEEDS = (250787, 250793)
STARTS = 2**23
LOW, MIDDLE, HIGH = recapture.LOW, recapture.MIDDLE, 0
EPS = 3e-10
PARKED_SECOND = -1

ARMS = {
    "one_socket": (MIDDLE, (0,), True),
    "original_middle": (MIDDLE, VISITS, True),
    "middle_reverse": (MIDDLE, VISITS[::-1], True),
    "upper": (HIGH, VISITS, True),
    "upper_reverse": (HIGH, VISITS[::-1], True),
    "upper_second_closed": (HIGH, (0, PARKED_SECOND, 0, PARKED_SECOND), True),
    "upper_original_grid": (HIGH, VISITS, False),
    "cold": (LOW, VISITS, True),
}


def record_graph(service, initial):
    """Enumerate accepted tag and socket records at any finite booking depth."""
    seen = {(initial, 0, 0)}
    pending = list(seen)
    edges = set()
    while pending:
        tag, a, b = before = pending.pop()
        slots = (a, b)
        for port, mode in enumerate(slots):
            for other, new in sorted(service.edges.get((tag, mode), ())):
                after = (other, new, b) if port == 0 else (other, a, new)
                edges.add((before, port, after))
                if after not in seen:
                    seen.add(after)
                    pending.append(after)
    reference = recapture.detector.energies(service.returns)[initial]
    for tag, a, b in seen:
        row_energy = recapture.detector.energies(service.returns)[tag]
        assert abs(row_energy + service.menu[a] + service.menu[b] - reference) < EPS
    return {"records": sorted(seen), "transitions": sorted(edges)}


def book(service, initial, stops, offers):
    """Keep the tag/mode receipt at each accepted visit and the first refusal."""
    histories = {((), initial, 0, 0, True): 1.0}
    for socket in offers:
        following = defaultdict(float)
        for (history, tag, a, b, live), mass in histories.items():
            if not live:
                following[history, tag, a, b, live] += mass
                continue
            if socket == PARKED_SECOND:
                tape = (*history, (1, "P", tag, b))
                following[tape, tag, a, b, live] += mass
                continue
            for (flag, new_tag, mode), p in service.outcomes(tag, (a, b)[socket], stops).items():
                if p <= 0:
                    continue
                tape = (*history, (socket, flag, new_tag, mode))
                na, nb = (mode, b) if socket == 0 else (a, mode)
                following[tape, new_tag, na, nb, flag == "K"] += mass * p
        histories = following
    assert abs(sum(histories.values()) - 1) < EPS
    return histories


def first_receipts(timings, mode):
    """A successful guide returns its socket label before adding any heat."""
    if mode == 0:
        return {((0,), 0, 0): 1.0}
    return {
        (trail, mode if all(trail) else 0, 0 if all(trail) else mode): p
        for trail, p in timings.items()
    }


def outcome_banks(bookings, rails, contacts):
    words = defaultdict(float)
    unopened = ((0,), 0, 0)
    for (history, tag, a, b, live), mass in bookings.items():
        if not live or tag != LOW:
            words[history, a, b, (0,) * 6, unopened, unopened] += mass
            continue
        reads = [first_receipts(rail, mode) for rail, mode in zip(rails, (a, b), strict=True)]
        for contact, near, far in product(contacts, *reads):
            assert near[1] + near[2] == a and far[1] + far[2] == b
            words[history, a, b, contact, near, far] += (
                mass * contacts[contact] * reads[0][near] * reads[1][far]
            )
    assert abs(sum(words.values()) - 1) < EPS
    return words


def sample(law, panel):
    words = sorted(law)
    p = np.array([law[k] for k in words])
    p /= p.sum()
    banks = [counts(np.random.default_rng([seed, *panel]), p, STARTS) for seed in SEEDS]
    readings = {
        "refused": lambda w: w[0][-1][1] == "R",
        "any_source_socket": lambda w: bool(w[1] or w[2]),
        "two_source_sockets": lambda w: bool(w[1] and w[2]),
        "near_only": lambda w: bool(w[4][1] and not w[5][1]),
        "far_only": lambda w: bool(w[5][1] and not w[4][1]),
        "two_guides": lambda w: bool(w[4][1] and w[5][1]),
        "selector_and_carrier_plus_one": lambda w: bool(
            w[3][1] and w[3][4] and bool(w[4][1]) != bool(w[5][1])
        ),
        "selector_and_carrier_plus_two": lambda w: bool(
            w[3][1] and w[3][4] and w[4][1] and w[5][1]
        ),
        "selector_link_nonzero": lambda w: w[3][2] != 0,
        "circular_link_nonzero": lambda w: w[3][5] != 0,
    }
    events = {}
    for key, decoder in readings.items():
        mask = [decoder(w) for w in words]
        expected = float(p[mask].sum())
        trials = [int(b[mask].sum()) for b in banks]
        assert all(abs(hits / STARTS - expected) <= radius(STARTS) for hits in trials)
        events[key] = [round(expected, 12), *trials]
    return {
        "words": words,
        "probability": np.round(p, 12).tolist(),
        "counts": [b.tolist() for b in banks],
        "events": events,
    }


def signed_standard(mark, axis, turn, panel):
    result = {}
    for direction in (1, -1):
        law = original.material_aperture(mark, axis, turn, direction, True, 1, mark)
        p = [sum(v for w, v in law.items() if w[-1] == q) for q in (-1, 0, 1)]
        np.testing.assert_allclose(
            p, [0.5, 0.5, 0.0] if direction < 0 else [0.0, 0.5, 0.5], atol=EPS
        )
        result[direction] = {
            "probability": np.round(p, 12).tolist(),
            "counts": [
                counts(np.random.default_rng([seed, *panel, direction + 1]), p, STARTS).tolist()
                for seed in SEEDS
            ],
        }
    return result


def acquire():
    parent = recapture.source.PRIOR
    refs = recapture.source.source_words(json.loads(parent.read_bytes()))
    frames = selector.selector_frames()
    circle, axis, _ = original.same_carrier(refs)
    mark, turns, tape = selector.booked_turns()
    rails, rail_tape, rail_sha = outlet.booked_guides()
    output = {}
    for chart in recapture.CHARTS:
        z = refs[chart]
        menus = {keep: recapture.detector.mode_menu(z, recapture.source.source.OMEGA, keep)[0]
                 for keep in (True, False)}
        services = {keep: recapture.Service(z, menu) for keep, menu in menus.items()}
        graphs = {tag: record_graph(services[True], tag) for tag in (LOW, MIDDLE, HIGH)}
        assert len(graphs[LOW]["records"]) == 1
        ((low, line),) = services[True].edges[MIDDLE, 0]
        assert low == LOW
        assert graphs[MIDDLE]["records"] == sorted(
            [(MIDDLE, 0, 0), (LOW, line, 0), (LOW, 0, line)]
        )
        assert any(a and b for _, a, b in graphs[HIGH]["records"])
        audits = {
            "standing_energies": np.round(recapture.detector.energies(z), 12).tolist(),
            "neutral_mode_energies": np.round(menus[True], 12).tolist(),
            "reachable_records": graphs,
            "unaugmented_grid": record_graph(services[False], HIGH),
        }
        assert len(audits["unaugmented_grid"]["records"]) == 1
        for appointment, ((selector_turn, carrier_turn), guides) in enumerate(
            zip(turns, rails, strict=True)
        ):
            frame = frames[chart]
            selected = selector.transport(frame[:, LOW, None], frame[:, HIGH], selector_turn, True)
            carrier = selector.transport(circle[:, None], axis, carrier_turn, True)
            contacts = selector.coupled(selected, carrier)
            timing = [outlet.wait_law(g, circle, axis) for g in guides]
            prefix = (int(chart[1:]), appointment)
            audits[f"signed_standard/{appointment}"] = signed_standard(
                mark, axis, selector_turn, prefix
            )
            for exposure, (arm_id, (name, (initial, orders, extended))) in product(
                EXPOSURES, enumerate(ARMS.items())
            ):
                histories = book(services[extended], initial, exposure, orders)
                law = outcome_banks(histories, timing, contacts)
                panel = sample(law, (*prefix, exposure, arm_id))
                stats = panel["events"]
                assert stats["selector_link_nonzero"] == [0, 0, 0]
                assert stats["circular_link_nonzero"] == [0, 0, 0]
                if name in ("upper", "upper_reverse"):
                    assert stats["selector_and_carrier_plus_two"][0] > 0
                else:
                    assert stats["two_source_sockets"] == [0, 0, 0]
                    assert stats["two_guides"] == [0, 0, 0]
                audits[f"{appointment}/{exposure}/{name}"] = panel
        output[chart] = audits
    return {
        "design_sha256": digest(HERE / "DESIGN.md"),
        "parent_sha256": digest(parent),
        "previous_count_receipt_sha256": digest(outlet.OUT),
        "paired_level202_capture_sha256": rail_sha,
        "source_tape": tape,
        "guide_tape": rail_tape,
        "guide_ports": outlet.ROUTES,
        "starts_per_bank": STARTS,
        "seeds": SEEDS,
        "stops": EXPOSURES,
        "arms": ARMS,
        "record_order": [
            "source_tag_and_socket_history", "socket_a", "socket_b",
            "selector_sign_arrival_link_and_carrier_sign_arrival_link",
            "near_waits_mode_residue", "far_waits_mode_residue",
        ],
        "charts": output,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    data = acquire()
    raw = (json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n").encode()
    if parser.parse_args().write:
        OUT.write_bytes(gzip.compress(raw, mtime=0))
    elif raw != gzip.decompress(OUT.read_bytes()):
        raise SystemExit("The two-socket receipt differs")
    print("Verified the two-socket cascade and the original parent's finite occupation budget.")


if __name__ == "__main__":
    main()
