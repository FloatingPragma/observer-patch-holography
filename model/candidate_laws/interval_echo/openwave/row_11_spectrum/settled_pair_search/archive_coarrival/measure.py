"""Check a joint load read on a complete settled Interval Echo chamber."""

import argparse
from collections import Counter, defaultdict, deque
from fractions import Fraction
from functools import cache
from hashlib import sha256
from itertools import product
import json
from math import factorial
from pathlib import Path

import numpy as np
from scipy.optimize import linear_sum_assignment
from observer_zero_radar import ArchiveRadar, MANIFEST_SHA

from model.candidate_laws.interval_echo import candidate
from model.candidate_laws.interval_echo.openwave.photon_identity.native_emission.measure import four_h

HERE = Path(__file__).resolve().parent


def recorded_load(source, address):
    owner, port = divmod(address, 12)
    word = source.row(owner)
    return 1 if word[1 + port] else 2 * ((word[0] >> port) & 1)


def open_component(links, start, omitted=frozenset()):
    distances = {start: 0}
    queue = deque([start])
    while queue:
        address = queue.popleft()
        for other, tick in links(address):
            if tick or other in distances or frozenset((address, other)) == omitted:
                continue
            distances[other] = distances[address] + 1
            queue.append(other)
    return distances


def prepare(source):
    for owner in range(source.manifest["observers"]):
        addresses = range(12 * owner, 12 * owner + 12)
        reads = [recorded_load(source, address) for address in addresses]
        if reads.count(0) < 3 or reads.count(0) != reads.count(2) + 1:
            continue
        gateways = tuple(sorted(
            (address, other) for address in addresses
            for other, tick in source.links(address)
            if not tick and other // 12 != owner
        ))
        if len({other // 12 for _, other in gateways}) >= 2:
            return owner, gateways
    raise ValueError("The archive has no enrolled donor")


def chamber(source, owner):
    addresses = tuple(sorted(open_component(source.links, 12 * owner)))
    local = set(addresses)
    contacts = {}
    for address in addresses:
        for other, tick in source.links(address):
            if (address, tick) not in source.links(other):
                raise ValueError("The two observers disagree on a contact or its write round")
            if tick:
                a_owner, a_port = divmod(address, 12)
                b_owner, b_port = divmod(other, 12)
                a_sign = (source.row(a_owner)[0] >> a_port) & 1
                b_sign = (source.row(b_owner)[0] >> b_port) & 1
                assert a_sign != b_sign
                assert recorded_load(source, address) == recorded_load(source, other) == 1
            else:
                assert other in local
                assert {recorded_load(source, address), recorded_load(source, other)} != {0, 2}
            contacts[tuple(sorted((address, other)))] = tick
    return addresses, dict(sorted(contacts.items()))


def checked_shards(source, owner, contacts):
    per_shard = source.manifest["observers_per_shard"]
    # Enrollment reads the owner prefix. The chamber checks read every adjacent
    # endpoint, including the five peers across the written exterior cut.
    blocks = set(range(owner // per_shard + 1))
    blocks.update(address // 12 // per_shard for pair in contacts for address in pair)
    checked = []
    for block in sorted(blocks):
        shard = source.manifest["shards"][block]
        data = (source.root / shard["file"]).read_bytes()
        if len(data) != shard["bytes"] or sha256(data).hexdigest() != shard["sha256"]:
            raise ValueError(f"Observer shard differs from the archive manifest: {shard['file']}")
        checked.append(shard)
    return checked


def bit_positions(bits):
    while bits:
        low = bits & -bits
        yield low.bit_length() - 1
        bits ^= low


def load_masks(reads):
    return tuple(sum(1 << i for i, load in enumerate(reads) if load == sign) for sign in (0, 2))


def color_distance(distances, initial, terminal):
    left = list(bit_positions(initial & ~terminal))
    right = list(bit_positions(terminal & ~initial))
    assert len(left) == len(right)
    if not left:
        return 0
    matrix = distances[np.ix_(left, right)]
    rows, columns = linear_sum_assignment(matrix)
    return int(matrix[rows, columns].sum())


def lower_bound(distances, initial, terminal):
    # The unit positions are the complements of the two defect masks.
    # Complementing reverses the matching problem on a symmetric metric.
    left = (*initial, initial[0] | initial[1])
    right = (*terminal, terminal[0] | terminal[1])
    distances_by_load = [color_distance(distances, a, b) for a, b in zip(left, right)]
    # One exchange can advance either color by one step and two colors in total.
    return max(*distances_by_load, (sum(distances_by_load) + 1) // 2)


def target_read(distances, addresses, edges, initial, departures, receivers):
    candidates = [
        [(a, b) for edge in edges for a, b in (edge, edge[::-1])
         if addresses[a] // 12 == addresses[b] // 12 == owner and initial[a] == initial[b] == 1]
        for owner in receivers
    ]
    source_masks = load_masks(initial)
    options = []
    for pairs in product(*candidates):
        terminal = list(initial)
        for i in departures:
            terminal[i] = 1
        for vacancy, double in pairs:
            terminal[vacancy], terminal[double] = 0, 2
        options.append((lower_bound(distances, source_masks, load_masks(terminal)), pairs, terminal))
    _, pairs, terminal = min(options)
    return pairs, terminal, len(options)


def exchanges(masks, edge_bits):
    vacancies, doubles = masks
    for a, b in edge_bits:
        vac = bool(vacancies & a) != bool(vacancies & b)
        dou = bool(doubles & a) != bool(doubles & b)
        if vac or dou:
            yield vacancies ^ ((a | b) if vac else 0), doubles ^ ((a | b) if dou else 0)


def count_paths(edges, distances, initial, terminal, maximum=16):
    edge_bits = [(1 << a, 1 << b) for a, b in edges]

    @cache
    def remaining(masks):
        return lower_bound(distances, masks, terminal)

    layers = []
    for steps in range(remaining(initial), maximum + 1):
        visited = {initial}
        frontier = {initial: 1}
        counts = [1]
        for depth in range(1, steps + 1):
            next_frontier = defaultdict(int)
            for masks, paths in frontier.items():
                for other in exchanges(masks, edge_bits):
                    if other not in visited and remaining(other) <= steps - depth:
                        next_frontier[other] += paths
            frontier = next_frontier
            counts.append(len(frontier))
            visited.update(frontier)
            if not frontier:
                break
        paths = frontier.get(terminal, 0)
        layers.append({"budget": steps, "layers": counts, "terminal_paths": paths})
        if paths:
            return steps, paths, layers
    raise ValueError("No terminal read within the search budget")


def local_columns():
    kappa = int(candidate.KAPPA)
    law = candidate.native_law
    h4 = four_h(kappa)
    for i, loads in enumerate(law.SRC):
        blank_column = np.zeros(law.DIM, dtype=int)
        if loads[0] != loads[1]:
            blank_column[i] = 2 + 4 * kappa * (loads[0] - loads[1])**2
            blank_column[law.SRC.index(loads[::-1])] = -2
        np.testing.assert_array_equal(h4[:, i], blank_column)
        parked = np.zeros(law.DIM, dtype=int)
        for coin in (0, 1):
            parked[(1 + law.LABELS.index((coin, 0))) * law.N_SRC + i] = 1
        np.testing.assert_array_equal(h4 @ parked, 0)
    written = {
        (j + 1) * law.N_SRC + i
        for j, (_, sign) in enumerate(law.LABELS) if abs(sign) == 2
        for i in range(law.N_SRC)
    }
    for column in written:
        if any(row not in written or row % law.N_SRC != column % law.N_SRC
               for row in np.flatnonzero(h4[:, column])):
            raise ArithmeticError("A written magnitude-two contact changes an endpoint load")
    return {"blank": law.N_SRC, "parked": law.N_SRC, "written_magnitude_two": len(written)}


def measure(source):
    owner, gateways = prepare(source)
    addresses, contacts = chamber(source, owner)
    archive_shards = checked_shards(source, owner, contacts)
    indices = {address: i for i, address in enumerate(addresses)}
    edges = [(indices[a], indices[b]) for (a, b), tick in contacts.items() if not tick]
    distances = np.array([
        [row[other] for other in addresses]
        for row in (open_component(source.links, address) for address in addresses)
    ])
    initial = [recorded_load(source, address) for address in addresses]
    vacancies = [i for i, address in enumerate(addresses) if address // 12 == owner and initial[i] == 0]
    doubles = [i for i, address in enumerate(addresses) if address // 12 == owner and initial[i] == 2]
    assert len(vacancies) == 3 and len(doubles) == 2
    pairs, terminal, compared = target_read(
        distances, addresses, edges, initial, [*vacancies[1:], *doubles],
        [other // 12 for _, other in gateways[:2]],
    )

    masks_initial, masks_terminal = load_masks(initial), load_masks(terminal)
    checked_columns = local_columns()
    degree, paths, layers = count_paths(edges, distances, masks_initial, masks_terminal)
    reverse_degree, reverse_paths, _ = count_paths(edges, distances, masks_terminal, masks_initial)
    if (degree, paths) != (reverse_degree, reverse_paths):
        raise ArithmeticError("The forward and reverse exact path counts disagree")

    controls = []
    for a, b in gateways[:2]:
        isolated = open_component(source.links, b, frozenset((a, b)))
        assert a not in isolated
        before = Counter(initial[indices[address]] for address in isolated)
        after = Counter(terminal[indices[address]] for address in isolated)
        if before == after:
            raise ArithmeticError("Parking this gateway does not obstruct the target read")
        controls.append(dict(
            parked_gateway=[divmod(address, 12) for address in (a, b)],
            isolated_owners=sorted({address // 12 for address in isolated}),
            initial_load_counts=before,
            required_terminal_load_counts=after,
            joint_probability="0",
        ))

    coefficient = Fraction(paths, 2**degree * factorial(degree))
    return dict(
        archive_manifest_sha256=MANIFEST_SHA,
        archive_shards=archive_shards,
        settlement_round=source.manifest["settlement_round"],
        source=owner,
        donor_readouts_compared=owner + 1,
        joint_receiver_words_compared=compared,
        source_gateways=[[divmod(address, 12) for address in link] for link in gateways],
        retained_source_port=divmod(addresses[vacancies[0]], 12),
        receivers=[[divmod(addresses[i], 12) for i in pair] for pair in pairs],
        terminal_word=[[*divmod(address, 12), load] for address, load in zip(addresses, terminal)],
        initial_word=[[*divmod(address, 12), load] for address, load in zip(addresses, initial)],
        contact_records=[[divmod(a, 12), divmod(b, 12), tick] for (a, b), tick in contacts.items()],
        settled_load_counts=Counter(initial),
        open_contacts=len(edges),
        written_interior_contacts=sum(tick != 0 and b in indices and a in indices for (a, b), tick in contacts.items()),
        written_exterior_contacts=sum(a not in indices or b not in indices for a, b in contacts),
        native_columns_checked=checked_columns,
        amplitude_order=degree,
        shortest_exchange_sequences=paths,
        amplitude_leading_magnitude=str(coefficient),
        probability_order=2 * degree,
        probability_leading_coefficient=str(coefficient**2),
        search=layers,
        parked_controls=controls,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rendered = json.dumps(measure(ArchiveRadar(args.archive)), indent=2) + "\n"
    path = HERE / "results.json"
    if args.write:
        path.write_text(rendered)
    elif path.read_text() != rendered:
        raise SystemExit("The deposited archive co-arrival comparison differs")
    else:
        print("Verified the exact two-receiver archive comparison.")


if __name__ == "__main__":
    main()
