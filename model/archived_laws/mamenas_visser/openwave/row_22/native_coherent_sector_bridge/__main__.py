"""Compare the retained and posted triangular instruments after four work reads."""

import argparse
import gzip
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ..native_nonreal_material_contact import __main__ as prior

HERE = Path(__file__).resolve().parent
OUT = HERE / "records.json.gz"
LINK, ECHO, HOLD, RANGE = prior.LINK, prior.ECHO, prior.HOLD, prior.RANGE
SIGNS = (1, -1)
WORDS = tuple(product(SIGNS, repeat=3))
PLANES = tuple(combinations(range(3), 2))
APERTURE = ((0, 1), (1, 2), (0, 2))
SEEDS = (231013, 231017)
CONTROL = {
    "upper": (1, "retained"),
    "conjugate": (-1, "retained"),
    "axial": (0, "retained"),
    "copy_midpoint": (1, "copy"),
    "posted_product": (1, "product"),
    "park_middle": (1, "park"),
    "upper_cyclic_address": (1, "route"),
    "axial_cyclic_address": (0, "route"),
}


def triangle(row, endpoint, start):
    keys = LINK.route.archive.law.LABELLING
    index = {frozenset(e): i for i, e in enumerate(keys)}
    triplet = next(
        (endpoint, a, b)
        for a, b in combinations(range(12), 2)
        if endpoint not in (a, b)
        and all(frozenset(e) in index for e in ((endpoint, a), (a, b), (endpoint, b)))
    )
    tape = bytes.fromhex(row["banks_hex"])
    operations = []
    for delta, (a, b) in enumerate(APERTURE, 1):
        slot = index[frozenset((triplet[a], triplet[b]))]
        sweep = start + prior.contact.WAIT + delta
        mask = tape[33 * (sweep - 1) + slot]
        turn = LINK.face.sim.rotation(*keys[slot], mask.bit_count())
        np.testing.assert_allclose(turn.imag, 0, atol=ECHO.TOL)
        operations.append(([sweep, slot, keys[slot], mask], turn))
    return list(triplet), operations


def project(wave, port):
    slots = [slice(0, 3)] * 3
    slots[port] = slice(3, 6)
    out = np.zeros_like(wave)
    out[tuple(slots)] = wave[tuple(slots)]
    return out


def posted(parts, word, turns):
    pieces = [x.copy() for x in parts]
    p = 1.0
    for (i, j), s, turn in zip(APERTURE, word, turns, strict=True):
        p *= (1 + s * abs(np.vdot(pieces[i], pieces[j])) ** 2) / 2
        pieces[i], pieces[j] = turn @ pieces[i], turn @ pieces[j]
    return {3: np.sqrt(p) * np.einsum("i,j,k->ijk", *pieces)}


def advance(parts, word, turns, mode):
    if mode == "product":
        return posted(parts, word, turns)
    stock = np.einsum("i,j,k->ijk", *parts)
    for step in range(2):
        stock = LINK.booking(stock, APERTURE[step], word[step], turns[step])
    if mode == "copy":
        pupils = {address: project(stock, address) for address in range(3)}
    else:
        pupils = {3: stock}
    return {
        label: LINK.booking(part, APERTURE[-1], word[-1], turns[-1])
        for label, part in pupils.items()
    }


def analyzer(plane):
    result = np.eye(3, dtype=complex)
    i, j = plane
    k = 3 - i - j
    return np.array(
        [
            (result[i] + 1j * result[j]) / np.sqrt(2),
            (result[i] - 1j * result[j]) / np.sqrt(2),
            result[k],
        ]
    )


def read_marker(wave, location, axes):
    block = np.moveaxis(project(wave, location), location, 0)[3:].reshape(3, -1)
    return (abs(axes.conj() @ block) ** 2).sum(axis=1)


def waveform(dial, carrier, turns, mode):
    """Planes, logical limbs, contact signs, stored addresses, final port, bins."""
    work = np.zeros((3, 2, 8, 4, 3, 3))
    clear_standard = np.eye(6)[0]
    if mode == "park":
        turns = turns[0], np.eye(6), turns[2]
    for n, initial in enumerate(ECHO.INPUTS):
        data = np.r_[np.zeros(3), dial[:, initial[0]]] / np.sqrt(2)
        assert initial[0] != 1 or np.max(abs(data.imag)) < ECHO.TOL
        parts = data * np.sqrt(2), carrier, clear_standard
        for sign, word in enumerate(WORDS):
            for pointer, wave in advance(parts, word, turns, mode).items():
                for loc in range(3):
                    for q, plane in enumerate(PLANES):
                        work[q, n, sign, pointer, loc] = (
                            read_marker(wave, loc, analyzer(plane)) / 2
                        )
    np.testing.assert_allclose(work.reshape(3, -1).sum(axis=1), 1, atol=ECHO.TOL)
    return work


def route_lamps(law):
    phase = prior.composition_phase(1)
    lights = (
        abs(
            np.array([[(1 + s * q * phase) / 2 for s in SIGNS] for q in ECHO.ANALYZERS])
        )
        ** 2
    )
    joined = np.multiply.outer(lights, law[1])
    np.testing.assert_allclose(
        joined.sum(axis=1),
        np.broadcast_to(law[1], joined.sum(axis=1).shape),
        atol=ECHO.TOL,
    )
    return joined


def returning_histories(dial, pulse, turns):
    """Check the marked return using a separate expansion over swap choices."""
    rows = []
    target = np.r_[np.zeros(3), dial[:, 1]]
    for choices in product((False, True), repeat=3):
        address = 0
        lines = [target, pulse, np.eye(6)[0]]
        for swap, (i, j), t in zip(choices, APERTURE, turns, strict=True):
            if swap:
                a, b = lines[i], lines[j]
                lines[i], lines[j] = b, a
                if address in (i, j):
                    address = j if address == i else i
            lines[i], lines[j] = t @ lines[i], t @ lines[j]
        if address == 0:
            np.testing.assert_allclose(lines[0].imag, 0, atol=ECHO.TOL)
            rows.append((choices, lines))
    assert [k for k, _ in rows] == [
        (False, False, False),
        (False, True, False),
        (True, True, True),
    ]
    coeff = np.zeros((3, 8))
    for r, (u, v) in enumerate(PLANES):
        for t, word in enumerate(WORDS):
            for (left, x), (right, y) in combinations(rows, 2):
                factors = np.prod(
                    [s for s, f, g in zip(word, left, right, strict=True) if f != g]
                )
                neutral = np.vdot(y[1], x[1]) * np.vdot(y[2], x[2])
                det = (
                    x[0][u + 3].real * y[0][v + 3].real
                    - y[0][u + 3].real * x[0][v + 3].real
                )
                coeff[r, t] -= factors * det * neutral.imag / 64
    return coeff


def axial_delivery(pulse, gate):
    _, _, state, table = prior.source.actual_source("host")
    np.testing.assert_allclose(state, np.outer(pulse, pulse.conj()), atol=ECHO.TOL)
    labels = []
    law = []
    admitted = []
    launch = np.outer(pulse, np.eye(6)[3])
    for i, j, k in np.ndindex(table.shape):
        weight = table[i, j, k]
        if (j, k) != (1, 1):
            labels.append([i, j, k, "refused", None])
            law.append(weight)
            continue
        labels.append([i, j, k, "thinned", None])
        law.append(weight / 2)
        for sign in SIGNS:
            arrived = LINK.booking(launch, (0, 1), sign, gate)
            for moved in (False, True):
                seen = arrived[3:, :3] if moved else arrived[:3, 3:]
                if moved:
                    admitted.append(len(law))
                    np.testing.assert_allclose(
                        seen, sign * launch.T[3:, :3] / 2, atol=ECHO.TOL
                    )
                labels.append([i, j, k, sign, moved])
                law.append(weight * float(np.linalg.norm(seen) ** 2) / 2)
    np.testing.assert_allclose(
        [sum(law), sum(law[i] for i in admitted)], [1, 0.25], atol=ECHO.TOL
    )
    return law, labels, admitted


def draw(rng, enroll, held, emission, accepted, law):
    fills = [counts(rng, enroll, prior.STARTS) for _ in range(2)]
    slots = [int(x[5:].sum()) for x in fills]
    available = min(slots)
    prepared = int(rng.binomial(available, 0.5))
    work = counts(rng, held, prepared)
    upstream = counts(rng, emission, int(work[-1]))
    detectors = []
    for branch in accepted:
        size = int(upstream[branch])
        table = np.array([counts(rng, p, size) for p in law])
        if size:
            np.testing.assert_allclose(table / size, law, atol=radius(size), rtol=0)
        detectors.append(table.tolist())
    return {
        "fills": [x.tolist() for x in fills],
        "unused": [n - available for n in slots],
        "preparation_refusals": available - prepared,
        "held_debits": work.tolist(),
        "emission_delivery_counts": upstream.tolist(),
        "contact_by_delivery_category": detectors,
    }


def panel(site, row, dial, home, gate, probe_map, start, enroll, serial):
    tri, bookings = triangle(row, site[1], start)
    turns = tuple(t for _, t in bookings)
    anchors = ECHO.all_words(row, site[1], dial, start)[prior.contact.WAIT]
    held = prior.contact.thermal_hold((anchors[0], home[0]))
    entries = {}
    for n, (key, (ori, mode)) in enumerate(CONTROL.items()):
        pulse, emission = probe_map[ori]
        p, labels, ready = emission
        exposure = waveform(dial, pulse, turns, mode)
        real_rung = exposure[:, 1, :, :, 0].sum(axis=2)
        forecast = real_rung[:, :, 0] - real_rung[:, :, 1]
        if mode == "retained":
            np.testing.assert_allclose(
                forecast, returning_histories(dial, pulse, turns), atol=ECHO.TOL
            )
        if mode == "route":
            exposure = route_lamps(exposure)
        seeded = []
        for seed in SEEDS:
            rng = np.random.default_rng([seed, serial, n])
            seeded.append(draw(rng, enroll, held, p, ready, exposure))
        entries[key] = {
            "delivery_labels": labels,
            "admission_bins": ready,
            "source_return_signed_per_admitted": [row.tolist() for row in forecast],
            "stations": seeded,
        }
    return {
        "triangle": tri,
        "appointments": [x for x, _ in bookings],
        "held_words": [anchors[2], home[2]],
        "arms": entries,
    }


def run():
    context, settings, frames, _, _ = LINK.route.booking_records()
    dial, gap, gateway, meter, prep = LINK.clock_and_bookings(context, settings)
    _, _, prob = LINK.enrolled_link(prep)
    ray = LINK.booking(
        np.outer(LINK.I3[0], LINK.I3[1]), (0, 1), -1, prep[-1]
    ) / np.sqrt(prob)
    ECHO.WORK.transport.verify_herald(ray[..., None], gateway, meter)
    _, home, near, far, start, edgeidx = RANGE.enrolled_graph(context)
    RANGE.certify_move((near[1], far[1]))
    archive = LINK.route.archive.RECEIPT
    raw = json.loads(gzip.decompress(archive.read_bytes()))
    owners = {int(r["owner"]): r for r in raw["excerpts"]}
    mask = bytes.fromhex(owners[near[0]]["banks_hex"])[33 * (start - 1) + edgeidx]
    edge = LINK.route.archive.law.LABELLING[edgeidx]
    assert mask == 0 and set(edge) == {near[1], far[1]}
    gate = LINK.face.sim.rotation(*edge, 0)
    axial, modes = prior.calibration()
    probe_map = {
        ori: (vector, prior.transported(vector, table, gate))
        for ori, (vector, table) in modes.items()
    }
    probe_map[0] = (axial, axial_delivery(axial, gate))
    home_word = ECHO.all_words(owners[home[0]], home[1], dial, start)[
        prior.contact.WAIT
    ]
    placements = {}
    for i, site in enumerate((near, far)):
        enroll = HOLD.prefix(
            context, settings, frames, dial, 1 if i == 0 else 1 - 0.5**RANGE.CAP
        )
        placements[str(i + 2)] = panel(
            site, owners[site[0]], dial, home_word, gate, probe_map, start, enroll, i
        )
    return {
        "protocol_sha256": digest(HERE / "DESIGN.md"),
        "previous_nonreal_contact_sha256": digest(prior.OUT),
        "archive_sha256": digest(archive),
        "starts_per_fill": prior.STARTS,
        "seeds": SEEDS,
        "work_clock_gap": gap,
        "first_held_sweep": start,
        "held_sweeps": prior.contact.WAIT,
        "words": WORDS,
        "planes": PLANES,
        "source_rung_words": ECHO.INPUTS.tolist(),
        "terminal_rung_words": ECHO.RUNGS.tolist(),
        "axes": [
            "polarization plane",
            "limb",
            "contact signs",
            "midpoint pointer or unread",
            "marked address",
            "polarization",
        ],
        "route_axes": [
            "analyzer",
            "lamp",
            "limb",
            "contact signs",
            "midpoint pointer or unread",
            "marked address",
            "polarization",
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
        raise SystemExit("Native retained bridge replay differs from its receipt")
    print("Verified actual emission, triangular marked receipt and route comparisons.")


if __name__ == "__main__":
    main()
