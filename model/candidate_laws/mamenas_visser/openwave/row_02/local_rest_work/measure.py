"""Measure locality and audit completeness of the same-source rest-work ledger."""

import argparse
from collections import deque
import gzip
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

from model.experiments.mamenas_visser_formation import reader

from ...observer_atlas.smart_batch.records import counts, digest, radius
from ...row_04.sphere_coincidence import extract
from ..released_energy_receiver import control_reset as reset
from ..rest_work_boundary import measure as shared
from ..singleton_removal import measure as singleton

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json.gz"
PROTOCOL = HERE / "formation-protocol.json"
LEVEL = 13
HORIZON = 16
STARTS = 2**23
SEEDS = (287309, 287311)
LOADS = shared.LOADS
SIGNS = shared.SIGNS
SHAPE = (2, 2, 6, 6, 6, 6)
MARKED = np.arange(6) >= 3
check = shared.check


def pick_sources(archive):
    enrolled = [row for row in singleton.sources(archive) if row[0].startswith("13/")]
    peers = [
        (a, b)
        for a, b in combinations(enrolled, 2)
        if a[1] == b[1] and a[0].rsplit("/", 1)[1] == b[0].rsplit("/", 1)[1]
    ]
    return min(
        peers,
        key=lambda pair: (
            int(pair[0][0].rsplit("/", 1)[1]),
            *(int(item[0].split("/")[1]) for item in pair),
        ),
    )


def topology(cfg, owners):
    def adjacent(owner):
        for slot in range(3):
            peer, back = reader.peer(cfg, LEVEL, owner, slot)
            assert reader.peer(cfg, LEVEL, peer, back) == (owner, slot)
            yield peer

    def search(start, target=None, depth=None):
        distances = {start: 0}
        pending = deque([start])
        while pending:
            current = pending.popleft()
            if current == target:
                return distances[current]
            if distances[current] == depth:
                continue
            for peer in adjacent(current):
                if peer not in distances:
                    distances[peer] = distances[current] + 1
                    pending.append(peer)
        assert target is None
        return distances

    a, b = owners
    distance = search(a, target=b)
    first, second = (search(start, depth=HORIZON) for start in owners)
    assert not first.keys() & second.keys()
    assert not any(peer in second for site in first for peer in adjacent(site))
    assert distance > 2 * HORIZON + 1
    return {
        "owner_hops": distance,
        "layer_horizon": HORIZON,
        "owners_in_source_cones": [len(first), len(second)],
        "largest_horizon_with_separate_adjacent_owner_terms": (distance - 2) // 2,
    }


def calibrated_seam(edge):
    rails, turns = singleton.instrument(edge, "native")
    basis = np.zeros((6, 6), complex)
    for sector, (vectors, _) in enumerate(rails):
        section = slice(3 * sector, 3 * sector + 3)
        basis[section, section] = vectors
    gaps = [g for _, g in rails]
    # Independently verify the turn and retained sign restrictions on all 36
    # lines of the active pair. Levels here are relative to each sector's floor.
    labels = np.array([0, gaps[0], 2 * gaps[0], 0, gaps[1], 2 * gaps[1]])
    diagonal = np.diag((labels[:, None] + labels[None, :]).ravel())
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    occupation = MARKED.astype(int)
    material_count = np.diag((occupation[:, None] + occupation[None, :]).ravel())
    for sign, turn in zip(SIGNS, turns, strict=True):
        read = basis.conj().T @ turn @ basis
        check(read, np.diag(read.diagonal()))
        registered = np.kron(read, read) @ (np.eye(36) + sign * swap) / 2
        check(registered @ diagonal, diagonal @ registered)
        check(registered @ material_count, material_count @ registered)
    return basis, gaps, labels, turns


def input_stock(item, use):
    _, _, mark, clear = item
    background = np.r_[clear, np.zeros(3)]
    return (np.r_[np.zeros(3), mark] if use else background, background)


def local_density(vector, sign, turn):
    return turn @ ((vector + sign * vector.T) / 2) @ turn.T


def detector_law(inputs, basis, turns, pair_phase=0):
    """Apply the two native contacts to the explicit four-port amplitudes."""
    first, second = (np.outer(*stocks) for stocks in inputs)
    product_input = np.multiply.outer(first, second)
    sector_count = np.indices((6,) * 4) >= 3
    total = sector_count.sum(axis=0)
    centre = np.exp(-1j * pair_phase * (total * (total - 1) // 2))
    laws = np.empty(SHAPE)
    for i, j in product(range(2), repeat=2):
        contact = (product_input + SIGNS[i] * product_input.swapaxes(0, 1)) / 2
        contact = (contact + SIGNS[j] * contact.swapaxes(2, 3)) / 2
        pulses = (turns[i], turns[i], turns[j], turns[j])
        for axis, pulse in enumerate(pulses):
            contact = shared.rotate_port(contact, axis, pulse)
        contact *= centre
        for axis in range(4):
            contact = shared.rotate_port(contact, axis, basis.conj().T)
        laws[i, j] = abs(contact) ** 2

    # Compare with a separate two-port calculation that has no other source.
    local = [
        np.array(
            [
                abs(basis.conj().T @ local_density(ar, sign, turn) @ basis.conj()) ** 2
                for sign, turn in zip(SIGNS, turns, strict=True)
            ]
        )
        for ar in (first, second)
    ]
    check(laws.sum(), 1)
    check(laws.sum(axis=(1, 4, 5)), local[0])
    check(laws.sum(axis=(0, 2, 3)), local[1])
    return laws, local


def stopped_law(inputs, basis):
    rays = [abs(basis.conj().T @ ray) ** 2 for pair in inputs for ray in pair]
    return np.einsum("a,b,c,d->abcd", *rays)


def compare_native_readers(rng, law, stopped, labels):
    terminal = counts(rng, law, STARTS)
    incoming = counts(rng, stopped, STARTS)
    estimates = {}
    for name, pair, final_axes, input_axes in (
        ("A", (0, 1), (0, 1, 4, 5), (2, 3)),
        ("B", (2, 3), (0, 1, 2, 3), (0, 1)),
    ):
        total = labels[:, None] + labels[None, :]
        outgoing = terminal.sum(axis=final_axes)
        launch = incoming.sum(axis=input_axes)
        p_final = law.sum(axis=final_axes)
        p_initial = stopped.sum(axis=input_axes)
        # Compare the full local energy distributions, including coincident
        # energy levels, before comparing the mean on independent stops.
        for q in np.unique(total):
            check(p_final[total == q].sum(), p_initial[total == q].sum())
        measure_before = float(np.sum(total * launch) / STARTS)
        measure_after = float(np.sum(total * outgoing) / STARTS)
        precision = radius(STARTS, float(total.max()))
        assert abs(measure_before - measure_after) <= 2 * precision
        assert abs(measure_after - float(np.sum(total * p_final))) <= precision
        # Retain the sector and level of every endpoint in these local marginals.
        estimates[name] = {
            "incoming": measure_before,
            "outgoing": measure_after,
            "counting_radius": precision,
            "slots": pair,
        }
    borrowed = [int(terminal[1].sum()), int(terminal[:, 1].sum())]
    return {
        "incoming_counts": [
            [int(i), int(n)] for i, n in enumerate(incoming.ravel()) if n
        ],
        "terminal_counts": [
            [int(i), int(n)] for i, n in enumerate(terminal.ravel()) if n
        ],
        "local_dial_means": estimates,
        "switch_rungs_borrowed_and_recovered": borrowed,
    }


def shared_receiver_audit(source):
    previous = json.loads(gzip.decompress(shared.RECEIPT.read_bytes()))
    result = []
    for i in range(len(previous["seeds"])):
        rates = {}
        for load, banks in previous["sources"][source]["cohorts"].items():
            # This marginal reads only the common port. There is no selection
            # on the other addresses or on successful source disappearance.
            outcomes = banks[i]["native"]
            excited = sum(
                n for code, n in outcomes if (code % 96 // 3) & 4 == 0 and code % 3
            )
            n = previous["starts_per_arm"]
            rates[load] = excited / n
        mixed = rates["11"] - rates["10"] - rates["01"] + rates["00"]
        width = 4 * radius(previous["starts_per_arm"])
        assert abs(mixed) > width
        result.append(
            {"by_load": rates, "mixed_interval": [mixed - width, mixed + width]}
        )
    return result


def work_report(readouts, gaps, calibration):
    local = {
        side: {load: row["local_dial_means"][side] for load, row in readouts.items()}
        for side in ("A", "B")
    }
    mixtures = {
        sample: sum(
            local[side]["11"][sample]
            - local[side]["10"][sample]
            - local[side]["01"][sample]
            + local[side]["00"][sample]
            for side in local
        )
        for sample in ("incoming", "outgoing")
    }
    width = sum(
        entry["counting_radius"]
        for values in local.values()
        for entry in values.values()
    )
    # Four load arms per station. A two-port dial contains at most four
    # total rungs across both sectors, so this propagates the common
    # calibration even when the occupied labels change between loads.
    calibration_radius = 0.0
    for side in local:
        largest = max(
            abs(value - gap)
            for sector, gap in zip(("clear", "marked"), gaps, strict=True)
            for value in calibration[f"{side}_{sector}"]["interval"]
        )
        calibration_radius += 16 * largest
    clock_and_count_width = width + calibration_radius
    for x in mixtures.values():
        assert abs(x) <= width
    single = [
        local[side][load]["outgoing"] - local[side]["00"]["outgoing"]
        for side, load in zip(local, ("10", "01"), strict=True)
    ]
    assert all(abs(x - (gaps[1] - gaps[0])) <= width for x in single)
    return {
        "single_load_local_dial_increments": single,
        "stopped_mixed_interval": [
            mixtures["incoming"] - width,
            mixtures["incoming"] + width,
        ],
        "final_mixed_interval": [
            mixtures["outgoing"] - width,
            mixtures["outgoing"] + width,
        ],
        "final_mixed_with_independent_clock_calibration": [
            mixtures["outgoing"] - clock_and_count_width,
            mixtures["outgoing"] + clock_and_count_width,
        ],
    }


def run():
    archive = json.loads(gzip.decompress(singleton.ARCHIVE.read_bytes()))
    assert digest(PROTOCOL) == archive["protocol_sha256"]
    cfg = json.loads(PROTOCOL.read_bytes())
    a, b = pick_sources(archive)
    owners = [int(row[0].split("/")[1]) for row in (a, b)]
    assert a[1] == b[1]
    geometry = topology(cfg, owners)
    basis, gaps, labels, turns = calibrated_seam(a[1])
    switch = reset.shuttle(reset.READY, 0)
    assert switch[2] == 1 and reset.shuttle(switch, 0) == reset.READY
    clocks = ("A_clear", "A_marked", "B_clear", "B_marked", "A_switch", "B_switch")
    stations = []
    largest_ambiguity_residual = 0
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        calibration = {
            key: reset.clock(rng, step)
            for key, step in zip(
                clocks, [*gaps, *gaps, reset.GAP, reset.GAP], strict=True
            )
        }
        cohorts = {}
        for label, specimen in (("archived_pair", b), ("matched_copy", a)):
            comparison = {}
            marginals = {}
            for load in LOADS:
                x, y = map(int, load)
                inputs = (input_stock(a, x), input_stock(specimen, y))
                baseline, marginals[load] = detector_law(inputs, basis, turns)
                other, _ = detector_law(inputs, basis, turns, pair_phase=0.73)
                check(baseline, other)
                largest_ambiguity_residual = max(
                    largest_ambiguity_residual, float(np.max(abs(baseline - other)))
                )
                stopped = stopped_law(inputs, basis)
                comparison[load] = compare_native_readers(
                    rng, baseline, stopped, labels
                )
            for side, first, second, third, fourth in (
                (0, "00", "01", "10", "11"),
                (1, "00", "10", "01", "11"),
            ):
                check(marginals[first][side], marginals[second][side])
                check(marginals[third][side], marginals[fourth][side])
            cohorts[label] = {
                "loads": comparison,
                "connected_work": work_report(comparison, gaps, calibration),
            }
        stations.append({"calibrations": calibration, "cohorts": cohorts})

    paths = (
        HERE / "DESIGN.md",
        Path(__file__),
        PROTOCOL,
        singleton.ARCHIVE,
        Path(singleton.__file__),
        Path(shared.__file__),
        shared.RECEIPT,
        Path(reset.__file__),
        Path(reader.__file__),
    )
    return {
        "schema": "oph.mamenas-visser.ow02.local-rest-work.v1",
        "sha256": {p.relative_to(HERE.parents[5]).as_posix(): digest(p) for p in paths},
        "sources": [a[0], b[0]],
        "seam": a[1],
        "local_work_owner_supports": {"A": [owners[0]], "B": [owners[1]]},
        "archived_marked_stock_squared_overlap": float(abs(np.vdot(a[2], b[2])) ** 2),
        "geometry": geometry,
        "starts_per_bank": STARTS,
        "seeds": SEEDS,
        "receiver_shapes": {"incoming": [6] * 4, "terminal": SHAPE},
        "terminal_sign_orders": SIGNS,
        "dial_clock_gaps": gaps,
        "switch_records_ready_minus_recovered": [reset.READY, switch, reset.READY],
        "station_records": stations,
        "shared_receiver_control": shared_receiver_audit(a[0]),
        "largest_total_number_phase_residual": largest_ambiguity_residual,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.archive is not None:
        retained = json.loads(gzip.decompress(singleton.ARCHIVE.read_bytes()))
        assert extract.extract(args.archive) == retained
        assert (args.archive / "protocol.json").read_bytes() == PROTOCOL.read_bytes()
    payload = (
        json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()
    if args.write:
        RECEIPT.write_bytes(gzip.compress(payload, mtime=0))
    elif payload != gzip.decompress(RECEIPT.read_bytes()):
        raise SystemExit("Separated local rest-work receipt differs")
    print(
        "Authenticated two source stations, local work supports and four-load count laws."
    )


if __name__ == "__main__":
    main()
