"""Search the complete charged and one-neutral-pair sectors of a settled L202 chamber."""

import argparse
from collections import deque
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
import json
from math import factorial, log, sqrt
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import shortest_path
from scipy.sparse.linalg import eigsh, expm_multiply

from model.candidate_laws.interval_echo import candidate
from model.experiments.material_inertia.dark_collar import label

HERE = Path(__file__).resolve().parent
RER = next(path for path in HERE.parents if (path / "code/cosmology").is_dir())
CLOCK = RER / "code/cosmology/screen_coherence/level202_gravimeter.json"
LEVEL, SEED = 202, 20261126
KAPPA = int(candidate.KAPPA)
SHOTS = 2**24
TIMES = (1 / 1024, 1 / 512)


def address(port):
    owner, slot = divmod(port, 12)
    return [str(owner), slot]


def settled(model):
    """Close the reachable component, keeping all incident write records."""
    pending = deque([0])
    records = {0: dict(model.links(0))}
    while pending:
        a = pending.popleft()
        for b, tick in records[a].items():
            if not tick and b not in records:
                records[b] = dict(model.links(b))
                pending.append(b)
    for a, row in records.items():
        for b, tick in row.items():
            remote = records[b] if b in records else dict(model.links(b))
            assert remote[a] == tick and (tick > 0 or b in records)
    return records


def chamber():
    from strict_history.wide_replay import SCHEME, WideReplay

    raw = CLOCK.read_bytes()
    archived = json.loads(raw)
    assert (archived["level"], archived["seed"], archived["archive_scheme"]) == (
        LEVEL,
        SEED,
        SCHEME,
    )
    records = settled(WideReplay(LEVEL, digits=110, seed=SEED))
    assert records == settled(WideReplay(LEVEL, digits=155, seed=SEED))
    pads = sorted(records)
    index = {port: i for i, port in enumerate(pads)}
    open_edges, written_edges = [], []
    exterior = np.zeros(len(pads), dtype=int)
    adj = np.zeros((len(pads), len(pads)), dtype=np.int8)
    for a, row in records.items():
        for b, tick in row.items():
            if b not in index:
                exterior[index[a]] += 1
            elif a < b:
                if tick:
                    written_edges.append((index[a], index[b]))
                else:
                    open_edges.append((index[a], index[b]))
                    adj[index[a], index[b]] = adj[index[b], index[a]] = 1
    degree = np.array([len(records[a]) for a in pads])
    labels = list(map(address, pads))
    assert labels == archived["terminal_labels"]
    np.testing.assert_array_equal(
        2 * shortest_path(adj, unweighted=True), archived["roundtrip_ticks"]
    )
    # Classify every physical material contact independently from its neighbor.
    assert np.all((degree == 5) | (degree == 6))
    result = dict(
        ports=len(pads),
        owners=len({a // 12 for a in pads}),
        live_edges=len(open_edges),
        internal_writes=len(written_edges),
        exterior_writes=int(exterior.sum()),
        last_incident_write=max(t for row in records.values() for t in row.values()),
        wide_replay_scheme=SCHEME,
        geometry_digits=[110, 155],
        independent_clock_receipt_sha256=sha256(raw).hexdigest(),
        labels=labels,
    )
    return result, adj, degree, written_edges, exterior


def collars():
    """Check the entire load block for each declared post-write analyzer arm."""
    law = candidate.native_law
    ex, contrast = law.local_term_parts()
    native = ex + KAPPA * contrast
    blank = native[: law.N_SRC, : law.N_SRC]
    assert np.max(abs(native[law.N_SRC :, : law.N_SRC])) < 1e-13
    assert np.max(abs(blank - law.seam_term(KAPPA))) < 1e-13
    # Independently construct the native zero/one/two inventory swap block.
    direct = np.zeros_like(blank)
    for i, (a, b) in enumerate(law.SRC):
        direct[i, i] = KAPPA * (a - b) ** 2 + (a != b) / 2
        if a != b:
            direct[law.SRC.index((b, a)), i] = -0.5
    np.testing.assert_allclose(blank, direct, atol=2e-14, rtol=0)
    levels = {}
    for arm, magnitude, parity, energy in (
        ("parked_zero_contrast", 0, 1, 0),
        ("conditioned_even", 2, 1, 32),
        ("conditioned_odd", 2, -1, 33),
    ):
        lift = np.kron(label(magnitude, parity)[:, None], np.eye(law.N_SRC))
        record = [energy if w != (1, 1) else 0 for w in law.SRC]
        np.testing.assert_allclose(native @ lift, lift * record, atol=3e-14, rtol=0)
        if magnitude:
            for word in ((0, 2), (2, 0)):
                assert (
                    abs(
                        abs(
                            lift[law.N_SRC :, law.SRC.index((1, 1))]
                            @ law.write()[:, law.SRC.index(word)]
                        )
                        ** 2
                        - 0.5
                    )
                    < 1e-14
                )
        levels[arm] = energy
    return levels


def local_inventory_certificate():
    law = candidate.native_law
    signatures = np.array(
        [tuple(pair.count(i) for i in range(3)) for pair in law.SRC] * (1 + law.N_LAB)
    )
    changing = np.any(signatures[:, None] != signatures[None, :], axis=2)
    result = {
        "local_columns": law.DIM,
        "inventory_changing_exchange_entries": 0,
        "inventory_changing_contrast_entries": 0,
    }
    for operator in law.local_term_parts():
        octuple = np.rint(operator * 8).astype(np.int64)
        np.testing.assert_allclose(octuple, operator * 8, atol=2e-14, rtol=0)
        assert np.count_nonzero(octuple[changing]) == 0
    return result


def make_matrices(adj, degree, written_edges, exterior, wall):
    n = len(degree)
    nb = [np.flatnonzero(row).tolist() for row in adj]
    opened = adj.sum(axis=1)
    parked = np.zeros_like(adj)
    for a, b in written_edges:
        parked[a, b] = parked[b, a] = 1
    marked = parked.sum(axis=1) + exterior
    private = 6 - degree
    assert np.array_equal(opened + marked, degree)
    vac = KAPPA * (opened - private) + wall * marked
    exc = KAPPA * (opened + 3 * private) + wall * marked
    # All entries are in integer half-units. The native filled-host level is zero.
    h_charge = sparse.diags(
        2 * vac + opened, format="csr", dtype=np.int64
    ) - sparse.csr_matrix(adj, dtype=np.int64)
    words = [(a, b) for a in range(n) for b in range(n) if a != b]
    idx = {w: i for i, w in enumerate(words)}
    rows, columns, entries = [], [], []
    for col, (a, b) in enumerate(words):
        moves = [(p, a if p == b else b) for p in nb[a]]
        moves += [(a, p) for p in nb[b] if p != a]
        assert len(moves) == len(set(moves)) == opened[a] + opened[b] - adj[a, b]
        energy = vac[a] + exc[b] + 2 * KAPPA * int(adj[a, b]) - wall * int(parked[a, b])
        rows.extend((col, *(idx[w] for w in moves)))
        columns.extend([col] * (1 + len(moves)))
        entries.extend((2 * energy + len(moves), *([-1] * len(moves))))
    h_pair = sparse.csr_matrix(
        (entries, (rows, columns)), shape=(len(words), len(words)), dtype=np.int64
    )
    assert (h_pair != h_pair.T).nnz == 0
    return h_charge, h_pair, words


def envelope(matrix):
    diagonal = matrix.diagonal()
    off = np.asarray(abs(matrix).sum(axis=1)).ravel() - abs(diagonal)
    return [int((diagonal - off).min()), int((diagonal + off).max())]


def audit_words(source, adj, degree, written, exterior, wall, charge, neutral, pairs):
    """Independently sum native local columns and search every compact seeded parent."""
    n = len(degree)
    law = candidate.native_law
    doubled_blank = np.rint(2 * law.seam_term(KAPPA)).astype(int)
    slots = {word: i for i, word in enumerate(law.SRC)}
    # Only the incident edges of changed loads can leave the reference column.
    live = [set(np.flatnonzero(row).tolist()) for row in adj]
    parked = [set() for _ in range(n)]
    for a, b in written:
        parked[a].add(b)
        parked[b].add(a)

    def direct(holes, excesses):
        changes = {**dict.fromkeys(holes, 0), **dict.fromkeys(excesses, 2)}
        cuts = {tuple(sorted((a, b))) for a in changes for b in live[a]}
        walls = {tuple(sorted((a, b))) for a in changes for b in parked[a]}
        result = sum(
            2 * KAPPA * (6 - int(degree[a])) * (q * q - 1) for a, q in changes.items()
        )
        result += 2 * wall * (len(walls) + sum(int(exterior[a]) for a in changes))
        moves = []
        for a, b in cuts:
            p, q = changes.get(a, 1), changes.get(b, 1)
            source_slot = slots[p, q]
            result += int(doubled_blank[source_slot, source_slot])
            if p != q:
                assert doubled_blank[slots[q, p], source_slot] == -1
                moves.append((a, b))
        return result, moves

    def swap_sites(sites, a, b):
        return tuple(sorted(b if p == a else a if p == b else p for p in sites))

    from_words = {word: i for i, word in enumerate(pairs)}
    for p in range(n):
        energy, moves = direct((p,), ())
        row = charge.getrow(p)
        assert dict(zip(row.indices, row.data, strict=True)) == {
            p: energy,
            **{swap_sites((p,), a, b)[0]: -1 for a, b in moves},
        }
    for col, (hole, excess) in enumerate(pairs):
        energy, moves = direct((hole,), (excess,))
        row = neutral.getrow(col)
        target = {
            from_words[(*swap_sites((hole,), a, b), *swap_sites((excess,), a, b))]: -1
            for a, b in moves
        }
        target[col] = energy
        assert dict(zip(row.indices, row.data, strict=True)) == target

    # Supply one pair in the sharp preparation. Enumerate every two-hole/one-
    # excess placement wholly within one owner. For a prepared sharp word p,
    # the off-diagonal row gives the exact spectral variance, not its line energy.
    groups = {}
    for port, (owner, _) in enumerate(source["labels"]):
        groups.setdefault(owner, []).append(port)
    outgoing = envelope(charge)[1] + envelope(neutral)[1]
    rows = []
    for group in groups.values():
        for a, b in combinations(group, 2):
            for c in group:
                if c in (a, b):
                    continue
                mean, moves = direct((a, b), (c,))
                rows.append((mean, len(moves), a, b, c))
    above = [row for row in rows if row[0] > outgoing]
    sharp = max(rows)
    lower_bound = (
        Fraction((sharp[0] - outgoing) ** 2, (sharp[0] - outgoing) ** 2 + sharp[1])
        if sharp[0] > outgoing
        else Fraction(0)
    )
    return dict(
        independently_reconstructed_charge_rows=n,
        independently_reconstructed_neutral_rows=len(pairs),
        compact_seeded_sharp_parents=len(rows),
        twice_compact_sharp_centroid_range=[min(rows)[0], sharp[0]],
        twice_outgoing_charge_plus_neutral_ceiling=outgoing,
        compact_centroids_above_outgoing_ceiling=len(above),
        hottest_compact_parent={
            "addresses": [source["labels"][i] for i in sharp[2:]],
            "twice_centroid": sharp[0],
            "variance_in_quarter_units": sharp[1],
            "spectral_weight_above_ceiling_lower": str(lower_bound),
        },
    )


def ramsey(matrix, site, rngs):
    """Compare an independently prepared filled-reference arm with the selected load word."""
    seed = np.zeros(matrix.shape[0])
    seed[site] = 1
    h = matrix / 2
    spectral_norm_bound = max(map(abs, envelope(matrix))) / 2
    column = seed.astype(np.int64)
    powers = []
    for exponent in range(1, 6):
        column = matrix @ column
        if exponent % 2:
            powers.append(int(column[site]))
    assert (2 * spectral_norm_bound) ** 5 < 2**63
    result = []
    for time in TIMES:
        amp = expm_multiply(
            (-1j * time) * h, seed, traceA=(-1j * time) * h.diagonal().sum()
        )[site]
        # In a coherent comparison, the Y detector reads -Im of the return amplitude.
        p = (1 - amp.imag) / 2
        t = Fraction(time)
        polynomial = sum(
            Fraction(sign * c, factorial(j)) * (t / 2) ** j
            for c, j, sign in zip(powers, (1, 3, 5), (1, -1, 1), strict=True)
        )
        numerical_error_bound = (spectral_norm_bound * time) ** 7 / factorial(7)
        assert abs(float(polynomial) + amp.imag) <= numerical_error_bound + 2e-14
        bins = [int(r.binomial(SHOTS, p)) for r in rngs]
        bias = spectral_norm_bound**3 * time**2 / 6
        confidence_margin = 2 * sqrt(log(2 * 36 / 0.01) / (2 * SHOTS)) / time + bias
        estimates = [(2 * b / SHOTS - 1) / time for b in bins]
        assert all(
            abs(e - matrix[site, site] / 2) <= confidence_margin for e in estimates
        )
        result.append(
            dict(
                time=time,
                y_plus_counts=bins,
                y_estimated_centroids=estimates,
                computed_phase_slope=round(float(-amp.imag / time), 8),
                maximum_finite_time_centroid_bias=bias,
                simultaneous_99_centroid_half_width=confidence_margin,
                amplitude_taylor_error_bound=numerical_error_bound,
            )
        )
    return result


def near_low_line(matrix, windows):
    h = matrix.astype(float) / 2
    values, vectors = eigsh(
        h, k=3, which="SA", v0=np.ones(h.shape[0]), tol=1e-10, maxiter=4000
    )
    order = np.argsort(values)
    records = []
    for j in order:
        value, vector = values[j], vectors[:, j]
        residual = float(np.linalg.norm(h @ vector - value * vector))
        assert residual < 1e-6
        site = int(np.argmax(abs(vector)))
        records.append(
            dict(
                energy_estimate=round(float(value), 8),
                residual_below=1e-6,
                largest_loaded_word=windows[site],
                largest_word_probability=round(float(abs(vector[site]) ** 2), 8),
            )
        )
    return records


def measure():
    source, adj, degree, written, walls = chamber()
    # The unchanged native local term preserves the load inventory on every column.
    inventory = local_inventory_certificate()
    rngs = [np.random.default_rng(v) for v in (2026120101, 2026120102)]
    response = {}
    for arm, energy in collars().items():
        h_charge, h_pair, pairs = make_matrices(adj, degree, written, walls, energy)
        c0, c1 = envelope(h_charge)
        n0, n1 = envelope(h_pair)
        assert n0 > 0
        d = h_charge.diagonal()
        cmin, cmax = int(np.argmin(d)), int(np.argmax(d))
        nmin = int(np.argmin(h_pair.diagonal()))
        pair_labels = [[source["labels"][p] for p in w] for w in pairs]
        spectrum = np.linalg.eigvalsh(h_charge.toarray() / 2)
        response[arm] = dict(
            written_contact_cost_if_either_load_changes=energy,
            vacancy_words=h_charge.shape[0],
            neutral_ordered_words=h_pair.shape[0],
            exact_twice_vacancy_envelope=[c0, c1],
            exact_twice_neutral_envelope=[n0, n1],
            exact_twice_neutral_cost_minus_maximum_vacancy_span=n0 - (c1 - c0),
            exact_twice_two_separated_neutrals_cost_minus_maximum_vacancy_span=2 * n0
            - (c1 - c0),
            numerical_vacancy_line_range=[
                round(float(spectrum[0]), 8),
                round(float(spectrum[-1]), 8),
            ],
            numerical_neutral_low_modes=near_low_line(h_pair, pair_labels),
            direct_source_search=audit_words(
                source, adj, degree, written, walls, energy, h_charge, h_pair, pairs
            ),
            ramsey=[
                dict(
                    preparation=name,
                    ports=ports,
                    exact_twice_centroid=int(matrix.diagonal()[site]),
                    shots_per_station_per_wait=SHOTS,
                    measured=ramsey(matrix, site, rngs),
                )
                for name, ports, matrix, site in (
                    ("lowest_sharp_vacancy", [source["labels"][cmin]], h_charge, cmin),
                    ("highest_sharp_vacancy", [source["labels"][cmax]], h_charge, cmax),
                    ("lowest_sharp_neutral_pair", pair_labels[nmin], h_pair, nmin),
                )
            ],
        )
    return dict(
        level=LEVEL,
        seed=SEED,
        source=source,
        local_inventory_certificate=inventory,
        arms=response,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    packet = measure()
    path = HERE / "results.json"
    if args.write:
        with path.open("x") as dst:
            json.dump(packet, dst, indent=2)
            dst.write("\n")
    else:
        previous = json.loads(path.read_bytes())
        assert previous == packet, "Settled-pair search receipt differs"
    for arm, row in packet["arms"].items():
        print(
            arm,
            "twice vacancy and pair envelopes:",
            row["exact_twice_vacancy_envelope"],
            row["exact_twice_neutral_envelope"],
            "twice minimum shortfall:",
            row["exact_twice_neutral_cost_minus_maximum_vacancy_span"],
        )


if __name__ == "__main__":
    main()
