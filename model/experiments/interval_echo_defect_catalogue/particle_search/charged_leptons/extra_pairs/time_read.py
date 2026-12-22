"""Two occupation appointments for a resolved charged three-defect word."""

import argparse
from hashlib import sha256
import json
from math import exp, factorial

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from .measure import HERE, SOURCE, binomial, car, outward, spectrum


TRIALS = 2**36
SITES = (0, 1, 2, 6, 7)
OTHER_SHIFTS = (0, 1, 2, 3, 5, 6, 7)


def first_read(stock, bank, g):
    sign = bank["sign"]
    pump = car.field(4, 4, 0, int(sign < 0), sign > 0) @ g["vector"]
    packet = np.zeros_like(pump)
    error = 0.0
    for line in bank["complete_dark_and_bright_lines"]:
        if line["exact_spin_selection_excludes_source"]:
            continue
        for k in line["momenta"]:
            block = spectrum(*stock, k)
            assert block.count(bank["upper_window_cut"]) == 1
            eig = block.low[0]
            v = eig["vector"]
            packet += np.exp(-149j * eig["energy"]) * v * np.vdot(v, pump)
            error += 3 * eig["error"] + g["error"] + 149 * eig["radius"] + 1e-12
    words = np.asarray(car.stock(*stock)[0])
    up = (words[:, None] >> np.arange(8)) & 1
    down = (words[:, None] >> (8 + np.arange(8))) & 1
    charge = up + down - 1
    shapes = []
    for y in SITES:
        pattern = np.zeros(8, dtype=int)
        pattern[[4, y]] = sign
        pattern[5] = -sign
        shapes.append(pattern)
    # Keep each classical first record in its own column throughout flight.
    masks = [
        np.column_stack([np.all(charge == np.roll(s, d), axis=1) for s in shapes])
        for d in range(8)
    ]
    assert np.all(np.sum(masks[0], axis=1) <= 1)
    return (
        packet[:, None] * masks[0],
        error,
        masks,
        up[:, 7] - down[:, 7],
        float(np.vdot(packet, packet).real),
    )


def flights(h, source):
    """Keep both fixed waits in a single flight with certified Taylor steps."""
    norm = np.linalg.norm(source)
    degree = 36
    rho_max = float(abs(h).sum(axis=1).max())
    width = int(np.diff(h.indptr).max())
    delta = 64 * (width + 2) * np.finfo(float).eps
    wave = source.copy()
    elapsed, cumulative_error = 0, 0.0
    for wait in (16, 149):
        while elapsed < wait:
            dt = min(2, wait - elapsed)
            rho = dt * rho_max
            # Operator remainder for a unitary exact step. Absolute row-sum
            # norm bounds the complex sparse products, including their sums.
            tail = rho ** (degree + 1) / factorial(degree + 1)
            rounding = (
                delta * (degree + 2) * exp((1 + delta) * rho) * (1 + delta) ** degree
            )
            cumulative_error += tail + rounding
            generator = -1j * dt * h
            term = wave
            result = wave.copy()
            for k in range(1, degree + 1):
                term = (generator @ term) / k
                result += term
            wave = result
            elapsed += dt
        err = norm * cumulative_error * exp(cumulative_error) + 1e-12
        check = expm_multiply(-1j * wait * h, source)
        assert np.linalg.norm(check - wave) < err < 1e-7
        yield wait, wave, err


def enclosure(p, err):
    # Each event projects a vector in the orthogonal sum of five first
    # records. Contractivity gives sqrt(p) an absolute error at most err.
    return [
        max(0.0, np.sqrt(max(p, 0.0)) - err) ** 2,
        (np.sqrt(max(p, 0.0)) + err) ** 2,
    ]


def ratio(num, den, err):
    n, d = enclosure(num, err), enclosure(den, err)
    assert d[0] > 0
    a, b = outward(n[0] / d[1], n[1] / d[0], 8)
    return [max(0.0, a), min(1.0, b)]


def independent_match(table, err):
    far = float(table.sum())
    row_p = [ratio(float(r), far, err) for r in table.sum(axis=1)]
    col_p = [ratio(float(c), far, err) for c in table.sum(axis=0)]
    return outward(
        sum(a[0] * b[0] for a, b in zip(row_p, col_p, strict=True)),
        sum(a[1] * b[1] for a, b in zip(row_p, col_p, strict=True)),
        8,
    )


def sampled_excess(table, matched, shuffled, rng):
    # Conditional on admission, randomly ordered rows are independent draws
    # from the conditional joint law. Nonoverlapping pairs compare natural
    # first/last positions to positions from two independently admitted runs.
    labels = rng.permutation(np.repeat(np.arange(25), table.ravel()))
    size = len(labels) // 2
    a, b = labels[: 2 * size : 2], labels[1 : 2 * size : 2]
    natural = int(sum(a // 5 == a % 5))
    crossed = int(sum(a // 5 == b % 5))
    lo, hi = binomial(natural, size)
    low_null, high_null = binomial(crossed, size)
    numeric = matched[1] - matched[0] + shuffled[1] - shuffled[0]
    box = outward(lo - high_null - numeric, hi - low_null + numeric, 7)
    return dict(
        independent_pairs=size,
        matches_within_run=natural,
        matches_across_runs=crossed,
        simultaneous_99_percent_excess=box,
    )


def replay_endpoint(initial, wave, masks, spin, pg, pg_err, terminal, err, parked, rng):
    weights = abs(wave) ** 2
    first = float(np.vdot(initial, initial).real)
    received = np.empty((5, 5, 2))
    for z in range(5):
        for col, direction in enumerate((1, -1)):
            received[:, z, col] = weights[masks[4][:, z] & (spin == direction)].sum(
                axis=0
            )
    table = received.sum(axis=2)
    same = float(np.trace(table))
    far = float(np.sum(table))
    source_weight = abs(initial) ** 2
    source_totals = source_weight.sum(axis=0)
    other_shifts = np.column_stack(
        [np.sum(weights * masks[d], axis=0) for d in OTHER_SHIFTS]
    )
    rest = source_totals - other_shifts.sum(axis=1) - table.sum(axis=1)
    scale = pg / 2
    early = [1 - pg, 3 * pg / 4, pg / 4 - scale * terminal, scale * (terminal - first)]
    outcomes = np.column_stack((rest, other_shifts, received.reshape(5, 10)))
    probs = np.concatenate((early, scale * outcomes.ravel()))
    assert min(probs) > -1e-12 and abs(np.sum(probs) - 1) < 1e-10
    probs = np.maximum(probs, 0)
    counts = rng.multinomial(TRIALS, probs / np.sum(probs))
    rows = counts[4:].reshape(5, 18)
    sampled_table = rows[:, 8:].reshape(5, 5, 2).sum(axis=2)

    def per_start(p):
        if parked and p == 0:
            return [0.0, 0.0]
        a, b = enclosure(p, err)
        return outward(a * (pg - pg_err) / 2, b * (pg + pg_err) / 2, 13)

    agreement = None
    if far:
        matched = ratio(same, far, err)
        shuffled = independent_match(table, err)
        spin_boxes = [independent_match(received[:, :, s], err) for s in range(2)]
        spin_weights = [
            ratio(float(received[:, :, s].sum()), far, err) for s in range(2)
        ]
        stratified = outward(
            sum(a[0] * b[0] for a, b in zip(spin_boxes, spin_weights, strict=True)),
            sum(a[1] * b[1] for a, b in zip(spin_boxes, spin_weights, strict=True)),
            8,
        )
        plus = ratio(float(np.trace(received[:, :, 0])), same, err)
        expected = (
            np.dot(sampled_table.sum(axis=0).astype(float), sampled_table.sum(axis=1))
            / sampled_table.sum()
        )
        agreement = dict(
            third_position_matches=matched,
            shuffled_first_labels=shuffled,
            model_excess=outward(matched[0] - shuffled[1], matched[1] - shuffled[0], 8),
            shuffled_within_spin_agreement=stratified,
            independent_count_comparison=sampled_excess(
                sampled_table, matched, shuffled, rng
            ),
            spin_bell_overlap=outward((3 * plus[0] - 1) / 2, (3 * plus[1] - 1) / 2, 7),
            simulated_far_aperture_count=int(sampled_table.sum()),
            simulated_translated_count=int(np.trace(sampled_table)),
            simulated_expected_matches_after_shuffling=round(float(expected), 3),
        )
    shifts = [ratio(float(np.sum(weights * m)), first, err) for m in masks]
    if parked:
        assert far == same == 0 and np.allclose(other_shifts[:, 0], source_totals)
        shifts = [[1.0, 1.0], *([[0.0, 0.0]] * 7)]
    assert sum(counts) == TRIALS
    return dict(
        first_word_per_start=per_start(first),
        conditional_full_word_shift=shifts,
        far_full_word_per_start=per_start(same),
        far_aperture_per_first=([0.0, 0.0] if parked else ratio(far, first, err)),
        far_comparison=agreement,
        early_counts=counts[:4].tolist(),
        second_counts_by_first_y=rows.tolist(),
    )


def run():
    original = json.loads(SOURCE.read_bytes())
    g = spectrum(4, 4, 4).low[0]
    neel = sum(1 << (i + 8 * (i % 2)) for i in range(8))
    pg = float(abs(g["vector"][car.stock(4, 4)[1][neel]]) ** 2)
    pg_err = 3 * g["error"] + 1e-12
    rng = np.random.default_rng(48354149)
    records = {}
    for bank in original["signed_branches"]:
        sign = bank["sign"]
        stock = (5, 4) if sign == 1 else (4, 3)
        initial, error, masks, spin, terminal = first_read(stock, bank, g)
        h = car.hamiltonian(*stock) / 16
        onsite = sparse.diags(h.diagonal(), dtype=float)
        # Parked contact is diagonal on every recorded word. Turning hopping
        # off can only multiply each retained branch by a scalar phase.
        for col in range(len(SITES)):
            assert len(set(h.diagonal()[masks[0][:, col]])) == 1

        def endpoint(wave, propagation_error, parked=False):
            return replay_endpoint(
                initial,
                wave,
                masks,
                spin,
                pg,
                pg_err,
                terminal,
                error + propagation_error + 1e-10,
                parked,
                rng,
            )

        settings = {"parked_or_hopping_off": endpoint(initial, 0.0, True)}
        for label, gen in (
            (
                "contact_on",
                h - (sum(stock) - 4) / 2 * sparse.eye(h.shape[0], format="csr"),
            ),
            ("contact_off", h - onsite),
        ):
            for wait, wave, prop_err in flights(gen, initial):
                settings[f"{label}_{wait}"] = endpoint(wave, prop_err)
        later = settings["contact_on_149"]["far_comparison"]
        assert later["third_position_matches"][0] > later["shuffled_first_labels"][1]
        assert later["spin_bell_overlap"][1] < 0.5
        records[str(sign)] = settings
    return dict(
        source_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        original_simulated_starts_per_setting=TRIALS,
        first_wait=149,
        first_like_site_order=list(SITES),
        second_like_site_order=[(y + 4) % 8 for y in SITES],
        early_bins=[
            "ground_refused",
            "pump_refused",
            "window_refused",
            "first_word_refused",
        ],
        second_bins=[
            "other",
            *[f"translated_by_{d}" for d in OTHER_SHIFTS],
            *[
                f"far_third_{(y + 4) % 8}_spin_{bit}"
                for y in SITES
                for bit in ("agree", "disagree")
            ],
        ],
        full_word_shift_order=list(range(8)),
        sign_banks=records,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    path = HERE / "time_read.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    else:
        assert json.loads(path.read_bytes()) == result
        print("Replayed the two-appointment marked-word flights and their controls.")
