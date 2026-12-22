"""Screen heterogeneous cold daughter channels against level-202 contact clocks."""

import argparse
from hashlib import file_digest, sha256
from itertools import combinations_with_replacement, product
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from model.experiments.mamenas_visser_formation.lss202_geometry.topology import Topology
from model.experiments.mamenas_visser_formation.lss202_records import RecordArchive
from model.experiments.mamenas_visser_formation.reference import Y, operators

from ....clock_readout import analyzers, angle_read, histogram, projector
from ....row_24.current_coincidence.coherent_arrival import locate, turn
from ...seam_search.measure import orientation, spectrum


HERE = Path(__file__).resolve().parent
CLASSES = ("identical", "nonneighbor", "neighbor", "antipodal")
POPCOUNT = np.array([i.bit_count() for i in range(256)], dtype=np.uint8)
BOOKING_CLASSES = tuple(product(range(3), range(1, 5)))
SEEDS = (404847, 404863)
RAMSEY_SHOTS = 2**36
REFINEMENT_SHOTS = 2**40
REFINEMENT_SEEDS = (404891, 404899)
FAMILY = 512
PATH_SHOTS = 2**22
PAIRS = ((0, 1), (1, 2))
SIGNS = tuple(product((1, -1), repeat=2))


def polynomial(clock, sector):
    """Coefficients of (40g/π)^2 in the basis (1, φ)."""
    kind, booked = clock
    if kind == 0:
        a, b = 16 * booked, 8 * booked
    else:
        a = booked * (8 + booked)
        b = booked * booked + (8 * booked if kind == 2 else 0)
    return (a + b, -b) if sector else (a, b)


def difference(a, b):
    return a[0] - b[0], a[1] - b[1]


def scale(a, n):
    return a[0] * n, a[1] * n


def multiply(a, b):
    return a[0] * b[0] + a[1] * b[1], a[0] * b[1] + a[1] * b[0] + a[1] * b[1]


def positive(a):
    twice_rational = 2 * a[0] + a[1]
    radical = a[1]
    if twice_rational >= 0 and radical >= 0:
        return a != (0, 0)
    if twice_rational <= 0 and radical <= 0:
        return False
    norm = twice_rational**2 - 5 * radical**2
    return (norm > 0) if twice_rational > 0 else (norm < 0)


def gap(clock, sector):
    a, b = polynomial(clock, sector)
    return pi * sqrt(a + b * (1 + sqrt(5)) / 2) / 40


def energy_options(menu):
    """Enumerate one fixed charged clock and two independent clear clocks."""
    for charged, highest in product(menu, (1, 2)):
        for left, right in combinations_with_replacement(menu, 2):
            for first, second in product((1, 2), repeat=2):
                c = scale(polynomial(charged, 1), highest**2)
                a = scale(polynomial(left, 0), first**2)
                b = scale(polynomial(right, 0), second**2)
                cross = difference(difference(c, a), b)
                square = multiply(cross, cross)
                target = scale(multiply(a, b), 4)
                resonant = positive(cross) and square == target
                affordable = positive(cross) and positive(difference(square, target))
                yield (
                    (charged, highest, left, first, right, second),
                    resonant,
                    affordable,
                )


def add_counts(counts, selected, signs):
    bank = np.minimum(POPCOUNT[signs], 4)
    counts[0] += np.bincount(bank.ravel(), minlength=5)
    counts[1] += np.bincount(bank[:, selected].ravel(), minlength=5)


def clock_census(top, archive):
    arrays = {name: archive.map_array(name) for name in archive.layouts}
    for name, array in arrays.items():
        assert (
            sha256(memoryview(array).cast("B")).hexdigest()
            == archive.metadata["records_sha256"][name]
        )
    owners = top.owners
    core = np.flatnonzero(top.distance <= archive.metadata["radius"])
    assert (
        len(core) == archive.owner_count
        and top.digest() == archive.metadata["topology_digest"]
    )
    assert all(
        owners[node] == int.from_bytes(row, "big")
        for node, row in zip(core, arrays["owner_bytes"], strict=True)
    )
    words = sim.source_words(202, owners, "native")
    np.testing.assert_array_equal(words[core], arrays["words"])
    banks = arrays["sign_banks"]
    counts = np.zeros((2, 4, 2, 5), dtype=np.int64)
    book_examples = {}
    for seam, (p, q) in enumerate(law.LABELLING):
        kind = CLASSES.index(orientation(p, q))
        opposite = (((words[core] >> p) ^ (words[core] >> q)) & 1).astype(bool)
        add_counts(counts[0, kind], opposite, banks[:, :, seam])
        book_examples.setdefault(kind, (p, q))

    core_row = np.full(len(words), -1, dtype=int)
    core_row[core] = np.arange(len(core))
    emitter, slot = np.nonzero(top.neighbors[core] >= 0)
    receiver = top.neighbors[core[emitter], slot]
    back = top.reverse_slots[core[emitter], slot]
    include = (receiver > core[emitter]) | (core_row[receiver] < 0)
    emitter, receiver, slot, back = (
        x[include] for x in (emitter, receiver, slot, back)
    )
    p = top.ports[core[emitter], slot]
    q = top.ports[receiver, back]
    sites = np.where(core[emitter] < receiver, 12 * p + q, 12 * q + p)
    opposites = (((words[core[emitter]] >> p) ^ (words[receiver] >> q)) & 1).astype(
        bool
    )
    reciprocal = core_row[receiver] >= 0
    np.testing.assert_array_equal(
        banks[:, emitter[reciprocal], 30 + slot[reciprocal]],
        banks[:, core_row[receiver[reciprocal]], 30 + back[reciprocal]],
    )
    for tag in np.unique(sites):
        p0, q0 = divmod(int(tag), 12)
        kind = CLASSES.index(orientation(p0, q0))
        subset = sites == tag
        add_counts(
            counts[1, kind],
            opposites[subset],
            banks[:, emitter[subset], 30 + slot[subset]],
        )
        book_examples.setdefault(kind, (p0, q0))
    assert np.all(top.neighbors[core] >= 0)
    assert int(counts[0, :, 0].sum()) == archive.sweeps * 30 * len(core)
    assert int(counts[1, :, 0].sum()) == archive.sweeps * len(emitter)
    return arrays, core, core_row, words, counts, book_examples


def calibrate(menu, examples, rng, shots=RAMSEY_SHOTS):
    rows = []
    intervals = {}
    for kind, booked in menu:
        p, q = examples[kind]
        for sector, (rays, actual) in enumerate(spectrum(p, q, booked)):
            np.testing.assert_allclose(
                actual, gap((kind, booked), sector), atol=2e-13, rtol=0
            )
            low, middle = rays[:, :2].T
            density = projector((low + middle) / np.sqrt(2))
            out = law.channel(operators(p, q, booked, 8), density)
            banks = {
                axis: histogram(
                    rng,
                    [law.probability(out, e) for e in analyzers(low, middle, axis)],
                    shots,
                )
                for axis in ("X", "Y")
            }
            lo, hi = angle_read(banks, FAMILY)
            assert -hi <= actual <= -lo
            intervals[(kind, booked), sector] = (-hi, -lo)
            rows.append(
                {
                    "clock": [kind, booked],
                    "ports": [p, q],
                    "sector": sector,
                    "quadratures": banks,
                    "gap_interval_99": [-hi, -lo],
                }
            )
    return intervals, rows


def difference_interval(option, intervals):
    charged, highest, left, first, right, second = option
    c0, c1 = intervals[charged, 1]
    l0, l1 = intervals[left, 0]
    r0, r1 = intervals[right, 0]
    return (
        highest * c0 - first * l1 - second * r1,
        highest * c1 - first * l0 - second * r0,
    )


def measured_screen(menu, labs):
    options = tuple(energy_options(menu))
    matched = [row[0] for row in options if row[1]]
    assert not matched
    results = []
    for intervals, _ in labs:
        margins = []
        for option, _, affordable in options:
            lo, hi = difference_interval(option, intervals)
            assert (lo > 0) if affordable else (hi < 0)
            margins.append((lo if affordable else -hi, option, [lo, hi]))
        minimum, choice, bounds = min(margins)
        results.append(
            {
                "smallest_nonzero_margin_99": minimum,
                "option": choice,
                "charged_drop_minus_neutral_sum_99": bounds,
            }
        )
    different = sum(row[0][2] != row[0][4] for row in options)
    return {
        "options": len(options),
        "distinct_collector_clocks": different,
        "affordable": sum(row[2] for row in options),
        "exact_resonances": len(matched),
        "stations": results,
    }


def resonant_sum(parent, daughter, products):
    """Compare radical energies by squaring only strictly positive sides."""
    first, second = products
    if daughter == (0, 0):
        daughter, second = second, daughter
    if second == (0, 0):
        residue = difference(difference(parent, daughter), first)
        if daughter == (0, 0):
            return residue == (0, 0)
        return positive(residue) and multiply(residue, residue) == scale(
            multiply(daughter, first), 4
        )
    residue = difference(difference(parent, first), difference(second, daughter))
    ab, cd = multiply(parent, daughter), multiply(first, second)
    inner = difference(
        difference(multiply(residue, residue), scale(ab, 4)), scale(cd, 4)
    )
    return (
        positive(difference(parent, daughter))
        and positive(residue)
        and positive(inner)
        and multiply(inner, inner) == scale(multiply(ab, cd), 64)
    )


def aligned_clock_screen(menu, labs):
    """Test distinct charged rulers with a declared common ground reference."""
    assert resonant_sum((9, 0), (1, 0), ((1, 0), (1, 0)))
    assert resonant_sum((4, 0), (1, 0), ((1, 0), (0, 0)))
    assert resonant_sum((4, 0), (0, 0), ((1, 0), (1, 0)))
    assert not resonant_sum((1, 0), (1, 0), ((1, 0), (1, 0)))
    charged, clear = (
        [
            (clock, rung, scale(polynomial(clock, sector), rung**2))
            for clock, rung in product(menu, (1, 2))
        ]
        for sector in (1, 0)
    )
    ground = (menu[0], 0, (0, 0))
    channels = [
        (parent, daughter)
        for parent, daughter in product(charged, [ground, *charged])
        if positive(difference(parent[2], daughter[2]))
    ]
    screens = []
    for neutrals in (
        [(entry, ground) for entry in clear],
        list(combinations_with_replacement(clear, 2)),
    ):
        exact = unresolved = 0
        least = float("inf")
        for (parent, daughter), (first, second) in product(channels, neutrals):
            exact += resonant_sum(parent[2], daughter[2], (first[2], second[2]))
            least = min(
                least,
                abs(
                    parent[1] * gap(parent[0], 1)
                    - daughter[1] * gap(daughter[0], 1)
                    - first[1] * gap(first[0], 0)
                    - second[1] * gap(second[0], 0)
                ),
            )
            for intervals, _ in labs:
                incoming, outgoing, left, right = (
                    intervals[e[0], sector]
                    for e, sector in (
                        (parent, 1),
                        (daughter, 1),
                        (first, 0),
                        (second, 0),
                    )
                )
                lo = (
                    parent[1] * incoming[0]
                    - daughter[1] * outgoing[1]
                    - first[1] * left[1]
                    - second[1] * right[1]
                )
                hi = (
                    parent[1] * incoming[1]
                    - daughter[1] * outgoing[0]
                    - first[1] * left[0]
                    - second[1] * right[0]
                )
                unresolved += lo <= 0 <= hi
        assert exact == 0
        screens.append(
            {
                "options": len(channels) * len(neutrals),
                "exact_resonances": exact,
                "minimum_analytic_difference_radians": least,
                "station_options_with_99_intervals_containing_zero": unresolved
                if labs
                else None,
            }
        )
    return {"one_product": screens[0], "two_products": screens[1]}


def gateway(top, node, slot):
    other = int(top.neighbors[node, slot])
    reverse = int(top.reverse_slots[node, slot])
    p, q = int(top.ports[node, slot]), int(top.ports[other, reverse])
    return other, q, (p, q) if node < other else (q, p)


def booked_cases(pair, masks):
    counts = np.minimum(POPCOUNT[masks], 4)
    positive = np.flatnonzero(counts)
    if not len(positive):
        return None
    least = int(counts[positive].min())
    most = int(counts.max())
    return (
        (*pair, least),
        (*pair, most),
        int(np.flatnonzero(counts == least)[0]),
        int(np.flatnonzero(counts == most)[0]),
    )


def trial_path(top, core, index, words, banks):
    """First singleton with a neighboring two-contact path that fits the budget."""
    for source in core[np.bitwise_count(words[core]) == 1]:
        port = int(words[source]).bit_length() - 1
        slots = np.flatnonzero(top.ports[source] == port)
        if not len(slots):
            continue
        slot = int(slots[0])
        other, back, gate = gateway(top, source, slot)
        if index[other] < 0 or (int(words[other]) >> back) & 1:
            continue
        cases = booked_cases(gate, banks[:, index[source], 30 + slot])
        if cases is None or orientation(*gate) == "antipodal":
            continue
        gate_low, gate_high, gate_read, gate_drive = cases
        for seam, pair in enumerate(law.LABELLING):
            if back not in pair:
                continue
            last = next(p for p in pair if p != back)
            if (int(words[other]) >> last) & 1:
                continue
            cases = booked_cases(pair, banks[:, index[other], seam])
            if cases is None:
                continue
            seam_low, seam_high, seam_read, seam_drive = cases
            left, marked, right = (
                spectrum(*gate_low)[0][1],
                spectrum(*gate_high)[1][1],
                spectrum(*seam_low)[0][1],
            )
            if gate_low != seam_low and left + right < 2 * marked:
                return (int(source), port, int(other), back, last), {
                    "reader_cases": [gate_low, seam_low, gate_high],
                    "drive_cases": [gate_high, seam_high],
                    "archive_last_sweep_zero_based": len(banks) - 1,
                    "selected_booking_sweeps_zero_based": [
                        gate_read,
                        seam_read,
                        gate_drive,
                        seam_drive,
                    ],
                }
    raise ValueError(
        "No admitted heterogeneous two-collector control in this record window"
    )


def donor(top, index, arrays, node, port):
    stock = Y.astype(complex)
    owner = top.owners[node]
    rng = sim.wide_draws(202)
    for tick, masks in enumerate(arrays["sign_banks"][:, index[node]]):
        order = range(30) if tick % 2 == 0 else range(29, -1, -1)
        for seam in order:
            p, q = law.LABELLING[seam]
            if port in (p, q):
                stock = sim.rotation(p, q, int(POPCOUNT[masks[seam]])) @ stock
        for slot, p in enumerate(top.ports[node]):
            if p == port:
                _, _, pair = gateway(top, node, slot)
                stock = sim.rotation(*pair, int(POPCOUNT[masks[30 + slot]])) @ stock
        thresholds = rng(tick, sim.READER, 0, (owner,), 24).reshape(2, 12)[:, port]
        detected = thresholds < np.clip(1 - abs(stock[3]) ** 2, 0, 1)
        np.testing.assert_array_equal(
            detected, (arrays["click_words"][tick, index[node]] >> port) & 1
        )
    np.testing.assert_allclose(np.linalg.norm(stock), 1, rtol=0, atol=2e-12)
    return stock


def path_instrument(reader_cases, drive_cases, parent, active):
    """Keep both signs, the final mark and each named collector rung."""
    first, last, charged = reader_cases
    marked = spectrum(*charged)[1][0]
    clear = [spectrum(*first)[0][0], spectrum(*first)[0][0], spectrum(*last)[0][0]]
    readers = [np.column_stack((rays, marked)) for rays in clear]
    drives = [sim.rotation(*case) for case in drive_cases]
    initial = np.einsum("a,b,c->abc", marked[:, parent], clear[1][:, 0], clear[2][:, 0])
    initial_basis = np.zeros((6, 6, 6), complex)
    initial_basis[parent + 3, 0, 0] = 1
    rungs = np.indices((6, 6, 6))
    shifts = np.stack(
        (
            sum(np.maximum(rung - 3, 0) for rung in rungs),
            sum(rung * (rung < 3) for rung in rungs[:2]),
            rungs[2] * (rungs[2] < 3),
        )
    )
    phase = np.exp(2j * pi * np.einsum("m,mijk->ijk", np.array([1, 2, 3]), shifts) / 11)
    tables = []
    for signs in SIGNS:
        wave = initial.copy()
        gauged = initial_basis.copy()
        for sites, sign, drive in zip(PAIRS, signs, drives, strict=True):
            current = drive if active and sign < 0 else np.eye(6)

            def instrument(value):
                return turn((value + sign * value.swapaxes(*sites)) / 2, sites, current)

            wave = instrument(wave)
            previous = phase * gauged
            for site, unitary in enumerate(readers):
                previous = np.moveaxis(
                    np.tensordot(unitary, previous, axes=(1, site)), 0, site
                )
            previous = instrument(previous)
            for site, unitary in enumerate(readers):
                previous = np.moveaxis(
                    np.tensordot(unitary.conj().T, previous, axes=(1, site)), 0, site
                )
            gauged = phase.conj() * previous
        for site, unitary in enumerate(readers):
            wave = np.moveaxis(
                np.tensordot(unitary.conj().T, wave, axes=(1, site)), 0, site
            )
        np.testing.assert_allclose(
            gauged,
            np.exp(2j * pi * parent / 11) * phase.conj() * wave,
            rtol=0,
            atol=2e-12,
        )
        table = np.stack(
            [abs(np.moveaxis(locate(wave, site), site, 0)) ** 2 for site in range(3)]
        )
        np.testing.assert_allclose(
            table.sum(), np.vdot(wave, wave).real, rtol=0, atol=2e-12
        )
        tables.append(table)
    bank = np.array(tables)
    np.testing.assert_allclose(bank.sum(), 1, rtol=0, atol=2e-12)
    return bank


def measure_path(top, core, index, words, arrays):
    (source, port, other, middle, last), conditions = trial_path(
        top, core, index, words, arrays["sign_banks"]
    )
    marked = donor(top, index, arrays, source, port)
    read = conditions["reader_cases"]
    charge_basis = spectrum(*read[2])[1][0]
    admission = abs(charge_basis.conj().T @ marked) ** 2
    clocks = [(CLASSES.index(orientation(*case[:2])), case[2]) for case in read]
    energy_options0 = {
        option: resonant for option, resonant, _ in energy_options(BOOKING_CLASSES)
    }
    stations = []
    totals = {
        arm: {
            "balanced_transfers": 0,
            "lower_and_two_new_neutral": 0,
            "no_work_candidate": 0,
            "net_work_supplied": 0,
            "net_work_returned": 0,
        }
        for arm in ("active", "parked")
    }
    for seed in SEEDS:
        rng = np.random.default_rng(np.random.SeedSequence([seed, 1]))
        station = []
        for parent in range(3):
            for active, arm in ((True, "active"), (False, "parked")):
                bank = path_instrument(read, conditions["drive_cases"], parent, active)
                measured = histogram(
                    rng,
                    np.r_[1 - admission[parent], admission[parent] * bank.ravel()],
                    PATH_SHOTS,
                )
                counts = np.array(measured["draws"][1:]).reshape(bank.shape)
                # The two neutral slots are the remaining sites in address order.
                totals[arm]["balanced_transfers"] += int(counts[:, 1:].sum())
                for site in (1, 2):
                    refs = [
                        clocks[int(neutral == 2)]
                        for neutral in range(3)
                        if neutral != site
                    ]
                    for lower in range(parent):
                        for first, second in product((1, 2), repeat=2):
                            found = int(counts[:, site, lower, first, second].sum())
                            totals[arm]["lower_and_two_new_neutral"] += found
                            ordered = sorted(
                                zip(refs, (first, second), strict=True),
                                key=lambda row: row[0],
                            )
                            option = (
                                clocks[2],
                                parent - lower,
                                *ordered[0],
                                *ordered[1],
                            )
                            work = (
                                first * gap(refs[0], 0)
                                + second * gap(refs[1], 0)
                                - (parent - lower) * gap(clocks[2], 1)
                            )
                            totals[arm]["no_work_candidate"] += (
                                found * energy_options0[option]
                            )
                            totals[arm]["net_work_supplied"] += found * (work > 0)
                            totals[arm]["net_work_returned"] += found * (work < 0)
                station.append(
                    {
                        "parent": parent,
                        "arm": arm,
                        "refused": measured["draws"][0],
                        "counts_by_signs_mark_site_marked_rung_clear_rung_clear_rung": counts.tolist(),
                    }
                )
        stations.append(station)
    assert totals["active"]["lower_and_two_new_neutral"] > 0
    assert all(row["no_work_candidate"] == 0 for row in totals.values())
    assert totals["parked"]["lower_and_two_new_neutral"] == 0
    owners = top.owners
    return {
        **conditions,
        "sites": [
            [str(owners[source]), port],
            [str(owners[other]), middle],
            [str(owners[other]), last],
        ],
        "reader_gap_radians_per_booked_tick": [
            gap(clock, int(i == 2)) for i, clock in enumerate(clocks)
        ],
        "original_start_count_per_bank": PATH_SHOTS,
        "public_sign_words": SIGNS,
        "detector_replay_bits": 2 * len(arrays["sign_banks"]),
        "stations": stations,
        "summary": totals,
    }


def digest(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def run(record, topology):
    top = Topology.load(topology)
    with record.open("rb") as stream:
        archive = RecordArchive(stream)
        arrays, core, core_index, words, counts, examples = clock_census(top, archive)
        menu = [
            entry for entry in BOOKING_CLASSES if counts[:, entry[0], 0, entry[1]].any()
        ]
        labs = [
            calibrate(menu, examples, np.random.default_rng(seed)) for seed in SEEDS
        ]
        summary = measured_screen(menu, labs)
        summary["realized_clocks"] = len(menu)
        summary["all_native_clock_envelope"] = (
            measured_screen(BOOKING_CLASSES, labs)
            if menu == list(BOOKING_CLASSES)
            else {
                "options": sum(1 for _ in energy_options(BOOKING_CLASSES)),
                "exact_resonances": sum(
                    row[1] for row in energy_options(BOOKING_CLASSES)
                ),
            }
        )
        summary["ground_aligned_charged_clocks"] = aligned_clock_screen(menu, labs)
        finer = [
            calibrate(menu, examples, np.random.default_rng(seed), REFINEMENT_SHOTS)
            for seed in REFINEMENT_SEEDS
        ]
        summary["ground_aligned_refinement"] = aligned_clock_screen(menu, finer)
        summary["ground_aligned_native_envelope"] = aligned_clock_screen(
            BOOKING_CLASSES, ()
        )
        summary["booked_banks"] = int(counts[:, :, 0].sum())
        summary["reporting_owners"] = len(core)
        summary["observed_singleton_donors"] = int(
            sum(int(word).bit_count() == 1 for word in arrays["words"])
        )
        path = measure_path(top, core, core_index, words, arrays)
        summary["path"] = path["summary"]
        metadata = archive.metadata
    return {
        "source": {
            "record_sha256": digest(record),
            "topology_sha256": digest(topology),
            "metadata": metadata,
        },
        "classes": CLASSES,
        "census_axes": [
            "internal/gateway",
            "class",
            "all/opposite",
            "booked_capped_at_four",
        ],
        "counts": counts.tolist(),
        "quadrature_shots": RAMSEY_SHOTS,
        "lab_seeds": SEEDS,
        "calibration": [rows for _, rows in labs],
        "refined_calibration": {
            "shots_per_quadrature": REFINEMENT_SHOTS,
            "lab_seeds": REFINEMENT_SEEDS,
            "readings": [rows for _, rows in finer],
        },
        "observed_path": path,
        "summary": summary,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("records", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.records, args.topology)
    payload = json.dumps(result, indent=2, allow_nan=False) + "\n"
    target = HERE / "records.json"
    if args.write:
        target.write_text(payload)
    elif json.loads(target.read_text()) != json.loads(payload):
        raise SystemExit("Heterogeneous daughter records differ")
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
