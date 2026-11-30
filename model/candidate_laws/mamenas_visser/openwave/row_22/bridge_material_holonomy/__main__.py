"""Meter the retained triangle in two clock units and read its return phase."""

import argparse
from collections import defaultdict
import gzip
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..native_coherent_sector_bridge import __main__ as bridge

HERE = Path(__file__).resolve().parent
OUT = HERE / "records.json.gz"
LINK, ECHO, RANGE, HOLD = bridge.LINK, bridge.ECHO, bridge.RANGE, bridge.HOLD
STARTS = 2**62
SEEDS = (232101, 232103)
READY = (2, 4)
CONTROLS = {
    "marked_upper": (1, 1, -1),
    "marked_conjugate": (1, -1, 1),
    "marked_axial": (1, 0, 0),
    "clear_upper": (0, 1, -1),
}


def totals(lines):
    return tuple(sum(x % 3 for x in lines if x // 3 == sector) for sector in (1, 0))


def work_action(wave, pair, sign, turn):
    obtained = defaultdict(complex)
    i, j = pair
    for reading, z in wave.items():
        for exchange in (False, True):
            subs = list(reading[:3])
            if exchange:
                subs[i], subs[j] = subs[j], subs[i]
            before = totals(subs)
            for p in range(3 * (subs[i] // 3), 3 * (subs[i] // 3 + 1)):
                for q in range(3 * (subs[j] // 3), 3 * (subs[j] // 3 + 1)):
                    a = (
                        z
                        * (sign if exchange else 1)
                        * turn[p, subs[i]]
                        * turn[q, subs[j]]
                        / 2
                    )
                    out = subs.copy()
                    out[i], out[j] = p, q
                    after = totals(out)
                    marked, clear = [
                        c + x - y
                        for c, x, y in zip(reading[3:], before, after, strict=True)
                    ]
                    assert 0 <= marked <= 4 and 0 <= clear <= 8
                    obtained[(*out, marked, clear)] += a
    return obtained


def audit(chart, turns, initial, word, compiled):
    """Compare the explicit causal lift with the independent sector energy shell."""
    launch = np.einsum("a,b,c->abc", *(np.eye(6)[i] for i in initial))
    for contact, s, rotation in zip(bridge.APERTURE, word, turns, strict=True):
        launch = LINK.booking(launch, contact, s, rotation)
    origin = totals(initial)
    for line in np.ndindex(launch.shape):
        charge = totals(line)
        batteries = tuple(
            b + r - n for b, r, n in zip(READY, origin, charge, strict=True)
        )
        np.testing.assert_allclose(
            compiled.get((*line, *batteries), 0), launch[line], atol=ECHO.TOL
        )
    # Sector work spectators use the same calibrated chart as the operator.
    np.testing.assert_allclose(chart.conj().T @ chart, np.eye(6), atol=ECHO.TOL)


def panel_laws(role, settings, turns, chart):
    readings = []
    targets = []
    for i, code in enumerate(ECHO.INPUTS):
        origin = (3 * role + int(code[0]), *settings)
        target = (*origin, *READY)
        rows = []
        for word in bridge.WORDS:
            wave = {target: 1 + 0j}
            for contact, sign, turn in zip(bridge.APERTURE, word, turns, strict=True):
                wave = work_action(wave, contact, sign, turn)
            audit(chart, turns, origin, word, wave)
            rows.append(wave)
        readings.append(rows)
        targets.append(target)
    support = sorted(
        set(targets)
        | {
            k
            for group in readings
            for row in group
            for k, v in row.items()
            if abs(v) > 1e-15
        }
    )
    forward = np.array(
        [[[row.get(k, 0) for k in support] for row in item] for item in readings]
    ) / np.sqrt(2)
    parked = np.zeros_like(forward)
    anchors = [support.index(t) for t in targets]
    for i, location in enumerate(anchors):
        parked[i, :, location] = 1 / 4
    root = bridge.prior.composition_phase(1)
    laws = {
        "work": (abs(forward) ** 2)[None],
        "echo": ECHO.lamps(forward, parked, ECHO.ANALYZERS),
        "address_root": ECHO.lamps(root * forward, forward, ECHO.ANALYZERS),
    }
    if role:
        marker_chart = chart[3:, 3:]
        polar = np.array(
            [
                abs(bridge.analyzer((0, 2)).conj() @ marker_chart[:, k]) ** 2
                for k in range(3)
            ]
        )
        rotated = np.array(
            [polar[next(x % 3 for x in k[:3] if x // 3)] for k in support]
        )
        laws["paid_marker_polarimeter"] = (abs(forward) ** 2)[None, ..., None] * rotated
    np.testing.assert_allclose(
        laws["address_root"].sum(axis=1),
        np.broadcast_to(laws["work"], laws["address_root"].sum(axis=1).shape),
        atol=ECHO.TOL,
    )
    for p in laws.values():
        np.testing.assert_allclose(p.reshape(len(p), -1).sum(axis=1), 1, atol=ECHO.TOL)
    forecast = [
        [[float(row.get(k, 0).real), float(row.get(k, 0).imag)] for row in rows]
        for rows, k in zip(readings, targets, strict=True)
    ]
    return laws, support, anchors, forecast


def draw(rng, enroll, held, delivery, indices, detector):
    fills = [counts(rng, enroll, STARTS) for _ in range(2)]
    slots = [int(bank[5:].sum()) for bank in fills]
    joined = min(slots)
    n = int(rng.binomial(joined, 0.5))
    held_work = counts(rng, held, n)
    input_pair = counts(rng, delivery, int(held_work[-1]))
    accepted = sum(int(input_pair.ravel()[k]) for k in indices)
    # All accepted source and handoff sign histories deliver the same
    # two pure input lines up to independent global phases.
    counted = np.array([counts(rng, law, accepted) for law in detector])
    np.testing.assert_allclose(
        counted / accepted, detector, rtol=0, atol=radius(accepted)
    )
    return {
        "fills": [f.tolist() for f in fills],
        "unused": [k - joined for k in slots],
        "refused": joined - n,
        "held_work": held_work.tolist(),
        "paired_source_delivery_counts": input_pair.tolist(),
        "terminal": counted.tolist(),
    }


def setup(dial):
    references, _ = bridge.prior.source.references()
    clear, energy = references[0]
    chart = np.column_stack((clear, np.vstack((np.zeros((3, 3)), dial))))
    return chart, float(energy[1])


def run():
    stale, settings, frames, _, _ = LINK.route.booking_records()
    dial, mark_gap, gateway, meter, preparation = LINK.clock_and_bookings(
        stale, settings
    )
    _, _, herald = LINK.enrolled_link(preparation)
    pair = LINK.booking(
        np.outer(LINK.I3[0], LINK.I3[1]), (0, 1), -1, preparation[-1]
    ) / np.sqrt(herald)
    ECHO.WORK.transport.verify_herald(pair[..., None], gateway, meter)
    _, home, near, far, start, rslot = RANGE.enrolled_graph(stale)
    RANGE.certify_move((near[1], far[1]))
    archive = LINK.route.archive.RECEIPT
    owners = {
        int(row["owner"]): row
        for row in json.loads(gzip.decompress(archive.read_bytes()))["excerpts"]
    }
    edge = LINK.route.archive.law.LABELLING[rslot]
    mask = bytes.fromhex(owners[near[0]]["banks_hex"])[33 * (start - 1) + rslot]
    assert mask == 0 and set(edge) == {near[1], far[1]}
    gate = LINK.face.sim.rotation(*edge, 0)
    chart, clear_gap = setup(dial)
    axial, probes = bridge.prior.calibration()
    lines = {1: 2, -1: 0, 0: 1}
    deliveries = {
        o: bridge.prior.transported(x, law, gate) for o, (x, law) in probes.items()
    }
    deliveries[0] = bridge.axial_delivery(axial, gate)
    for orientation, pulse in ((1, probes[1][0]), (-1, probes[-1][0]), (0, axial)):
        np.testing.assert_allclose(
            abs(chart.conj().T @ pulse) ** 2,
            np.eye(6)[lines[orientation]],
            atol=ECHO.TOL,
        )
    home_word = ECHO.all_words(owners[home[0]], home[1], dial, start)[
        bridge.prior.contact.WAIT
    ]
    placements = {}
    for i, site in enumerate((near, far)):
        own = owners[site[0]]
        tri, stages = bridge.triangle(own, site[1], start)
        turns = [chart.conj().T @ rotation @ chart for _, rotation in stages]
        moved = ECHO.all_words(own, site[1], dial, start)[bridge.prior.contact.WAIT]
        held = bridge.prior.contact.thermal_hold((moved[0], home_word[0]))
        enroll = HOLD.prefix(
            stale, settings, frames, dial, 1 if i == 0 else 1 - 0.5**RANGE.CAP
        )
        results = {}
        for j, (name, (role, probe, standby)) in enumerate(CONTROLS.items()):
            d, e = deliveries[probe], deliveries[standby]
            delivery = np.outer(d[0], e[0])
            accepted = [m * delivery.shape[1] + n for m in d[2] for n in e[2]]
            np.testing.assert_allclose(
                delivery.ravel()[accepted].sum(), 1 / 16, atol=ECHO.TOL
            )
            laws, states, anchors, forecast = panel_laws(
                role, (lines[probe], lines[standby]), turns, chart
            )
            history = []
            for seed in SEEDS:
                rng = np.random.default_rng([seed, i, j])
                history.append(
                    {
                        "fresh_clocks": [
                            LINK.reset.clock(rng, mark_gap),
                            LINK.reset.clock(rng, clear_gap),
                        ],
                        "arms": {
                            arm: draw(rng, enroll, held, delivery, accepted, p)
                            for arm, p in laws.items()
                        },
                    }
                )
            results[name] = {
                "inputs": [
                    [3 * role + int(word[0]), lines[probe], lines[standby]]
                    for word in ECHO.INPUTS
                ],
                "source_labels": [d[1], e[1]],
                "accepted_pair_bins": accepted,
                "states": states,
                "return_indices": anchors,
                "return_amplitudes": forecast,
                "stations": history,
            }
        placements[str(i + 2)] = {
            "triangle": tri,
            "bookings": [row for row, _ in stages],
            "test": results,
        }
    return {
        "protocol_sha256": digest(HERE / "DESIGN.md"),
        "archive_sha256": digest(archive),
        "source_orientation_bridge_sha256": digest(bridge.OUT),
        "starts_per_fill": STARTS,
        "held_input_words": ECHO.INPUTS.tolist(),
        "held_terminal_words": ECHO.RUNGS.tolist(),
        "seed": SEEDS,
        "signed_words": bridge.WORDS,
        "bridge_ready_levels": READY,
        "clock_calibration_radians": [mark_gap, clear_gap],
        "marker_input_polarization": [
            (abs(bridge.analyzer((0, 2)).conj() @ dial[:, k]) ** 2).tolist()
            for k in range(3)
        ],
        "source_chart_axis": [
            "first port",
            "second port",
            "third port",
            "marked battery",
            "clear battery",
        ],
        "placements": placements,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    payload = (
        json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        OUT.write_bytes(gzip.compress(payload, compresslevel=9, mtime=0))
    elif gzip.decompress(OUT.read_bytes()) != payload:
        raise SystemExit(
            "Paid bridge work and return phase differ from the deposited record"
        )
    print(
        "Verified both bridge batteries, both logical limbs and independent root controls."
    )


if __name__ == "__main__":
    main()
