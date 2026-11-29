"""Resolve extra charge pairs and their coherence alongside a received spin."""

import argparse
from hashlib import sha256
import json
from math import exp, factorial
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply
from scipy.special import betaincinv

from ..measure import SOURCE, car, outward, spectrum


HERE = Path(__file__).resolve().parent
SHOTS = 2**27
WAIT = 149


def flight(stock, initial):
    """Unit-step Taylor propagation with a uniform norm bound for both columns."""
    h = car.hamiltonian(*stock) / 16
    # A scalar shift changes only the phase of each whole charged sector.
    h = h - (sum(stock) - 4) / 2 * sparse.eye(h.shape[0], format="csr")
    rho = float(abs(h).sum(axis=1).max())
    length = 28
    width = int(np.diff(h.indptr).max())
    delta = 64 * (width + 2) * np.finfo(float).eps
    # A sparse complex dot, component addition and division by an integer
    # each have relative norm error bounded via the row sums of |h|. Sum the
    # absolute term norms, allowing rounding at every stage of the polynomial.
    rounding = delta * (length + 2) * exp((1 + delta) * rho) * (1 + delta) ** length
    tail = rho ** (length + 1) / factorial(length + 1)
    step_error = rounding + tail
    error = WAIT * step_error * exp(WAIT * step_error) + 1e-12
    assert error < 1e-7 and np.linalg.norm(initial, axis=0).max() < 1
    wave = initial
    generator = -1j * h
    for _ in range(WAIT):
        value = wave.copy()
        term = wave
        for order in range(1, length + 1):
            term = (generator @ term) / order
            value += term
        wave = value
    other = expm_multiply(WAIT * generator, initial)
    assert np.linalg.norm(other - wave, axis=0).max() < error
    return wave, error


def windows(stock, bank, ground, ground_error):
    sign = bank["sign"]
    local = car.field(4, 4, 0, int(sign < 0), sign > 0) @ ground
    filtered = np.zeros_like(local)
    full_pass = np.zeros_like(local)
    error = 0.0
    bright = {
        k
        for row in bank["complete_dark_and_bright_lines"]
        if not row["exact_spin_selection_excludes_source"]
        for k in row["momenta"]
    }
    for k in range(8):
        block = spectrum(*stock, k)
        rank = block.count(bank["upper_window_cut"])
        assert rank <= len(block.low)
        for level in block.low[:rank]:
            v = level["vector"]
            term = v * np.vdot(v, local)
            full_pass += term
            if k in bright:
                assert rank == 1 and level["error"] is not None
                filtered += term
                error += 3 * level["error"] + ground_error + 1e-12
    assert np.linalg.norm(full_pass - filtered) < 1e-10
    waves, evolution_error = flight(stock, np.column_stack((filtered, local)))
    return (waves[:, 0], error + evolution_error), (
        waves[:, 1],
        ground_error + evolution_error,
    )


def instruments(stock, sign):
    words = np.asarray(car.stock(*stock)[0])
    up = (words[:, None] >> np.arange(8)) & 1
    down = (words[:, None] >> (8 + np.arange(8))) & 1
    loads = up + down
    pairs = np.minimum(np.sum(loads == 0, axis=1), np.sum(loads == 2, axis=1))
    assert np.all(np.sum(loads - 1, axis=1) == sum(stock) - 8)
    spin = up[:, 3] - down[:, 3]
    gate = (loads[:, 4] == 1 + sign) & (spin != 0)
    # Local hopping bilinears on 6--7, restricted to creating/annihilating
    # an extra pair. In 16H a hop is minus the signed fermion matrix unit.
    h = car.hamiltonian(*stock).tocoo()
    i, j = h.row, h.col
    keep = (
        (loads[i, 6] != loads[j, 6])
        & (loads[i, 7] != loads[j, 7])
        & (abs(pairs[i] - pairs[j]) == 1)
    )
    k = sparse.csr_matrix((-h.data[keep], (i[keep], j[keep])), shape=h.shape)
    assert (k != k.T).nnz == 0 and (k @ k @ k != 4 * k).nnz == 0
    assert np.array_equal(gate[i[keep]], gate[j[keep]])
    # Pinching in the pair count kills k exactly; k^2 commutes with that count.
    u, v = (k @ k).nonzero()
    assert np.array_equal(pairs[u], pairs[v])
    return pairs, spin, gate, k / 2


def ratio_bounds(a, b, eps):
    assert b > eps
    vals = [(a + da) / (b + db) for da in (-eps, eps) for db in (-eps, eps)]
    return outward(min(vals), max(vals), 7)


def binomial(k, n):
    # At most nine intervals per cohort: the extra-pair frequency, three
    # axes per pair class, and the two bond arms. Six cohorts share 1%.
    tail = 0.01 / (2 * 54)
    lo = betaincinv(k, n - k + 1, tail) if k else 0.0
    hi = betaincinv(k + 1, n - k, 1 - tail) if k < n else 1.0
    return float(lo), float(hi)


def sampled_bounds(lo, hi, model):
    # The sampled binary law uses the numerical contraction. Its distance
    # from the exact law is at most the width of the model enclosure.
    err = model[1] - model[0]
    lower, upper = outward(lo - err, hi + err, 7)
    return [max(0.0, lower), min(1.0, upper)]


def draw(probs, rng):
    values = np.maximum(probs, 0)
    assert min(probs) > -1e-12 and abs(np.sum(values) - 1) < 1e-10
    return rng.multinomial(SHOTS, values / np.sum(values))


def report(stock, sign, wave, vec_error, ground_pass, pg_error, label, rng):
    pairs, spin, gate, bond = instruments(stock, sign)
    ground_only = label == "unpumped_host"
    scale = ground_pass if ground_only else ground_pass / 2
    weights = abs(wave) ** 2
    total = float(weights.sum())
    gate_weight = float(weights[gate].sum())
    no_pair_gate = gate & (pairs == 0)
    other = (spin != 0) & ~gate
    extra_gate = float(weights[gate & (pairs > 0)].sum())
    # Every reported Hermitian effect/moment is a contraction. With at most
    # 4,900 entries the allowance 1e-10 also covers dot products and masks.
    eps = (2 * np.sqrt(total) + vec_error) * vec_error + 1e-10

    def raw(x):
        err = scale * eps + pg_error * (abs(x) + eps) + 1e-12
        return outward(x * scale - err, x * scale + err, 9)

    def spin_record(mask):
        p = float(weights[mask].sum())
        if p == 0:
            return None
        m = 0.0 if ground_only else float(np.dot(weights[mask], spin[mask]))
        eta = ratio_bounds(m, p, eps)
        return dict(
            per_start=raw(p),
            eta=eta,
            bell_overlap=outward((1 + 3 * eta[0]) / 4, (1 + 3 * eta[1]) / 4, 7),
        )

    early = [1 - ground_pass, 0.0, 0.0]
    if not ground_only:
        early[1] = 3 * ground_pass / 4
        early[2] = (
            ground_pass / 4 - scale * total if label == "two_energy_pass" else 0.0
        )
    # Old charge gate and Pauli reports, with the pair count appended to
    # every receiver arrival. Y on the reference uses the Bell-frame sign.
    probs = []
    for m in range(int(pairs.max()) + 1):
        select = pairs == m
        row = [float(weights[select & (spin == 0)].sum())]
        for mask in (select & other, select & gate):
            p = float(weights[mask].sum())
            moment = 0.0 if ground_only else float(spin[mask] @ weights[mask])
            row += [(p + moment) / 2, (p - moment) / 2]
        probs.append(np.array(row) * scale)
    axis_counts = []
    for _ in "XYZ":
        counts = draw([*early, *np.asarray(probs).ravel()], rng)
        rows = counts[3:].reshape(-1, 5)
        axis_counts.append({"early": counts[:3].tolist(), "pairs": rows.tolist()})
    counts = np.asarray([x["pairs"] for x in axis_counts]).sum(axis=0)
    observed_extra = binomial(int(counts[1:, 3:].sum()), int(counts[:, 3:].sum()))
    # The pair count is withheld on the interference bank. The old gate and
    # the disjoint bond commute and can be read on the same arrival.
    selected = wave * gate
    changed = bond @ selected
    contrast = float(np.vdot(selected, changed).real)
    support = float(np.vdot(changed, changed).real)
    bond_counts = {}
    for name, m in (
        ("coherent", contrast),
        ("pair_count_recorded_then_forgotten", 0.0),
    ):
        plus, minus = (support + m) / 2, (support - m) / 2
        counts = draw(
            [
                *early,
                scale * (total - gate_weight),
                scale * (gate_weight - support),
                scale * plus,
                scale * minus,
            ],
            rng,
        )
        bond_counts[name] = counts.tolist()
    bond_sign = {}
    for name, bc in bond_counts.items():
        law = (
            ratio_bounds((support + contrast) / 2, support, eps)
            if name == "coherent"
            else [0.5, 0.5]
        )
        bond_sign[name] = sampled_bounds(*binomial(bc[-2], sum(bc[-2:])), law)
    no_pair = spin_record(no_pair_gate)
    has_pair = spin_record(gate & (pairs > 0))
    sampled_spin = {}
    for name, indices, model in (
        ("no_extra", slice(0, 1), no_pair),
        ("at_least_one_extra", slice(1, None), has_pair),
    ):
        if model is None:
            sampled_spin[name] = None
            continue
        bounds = []
        for axis in axis_counts:
            agree, disagree = np.asarray(axis["pairs"])[indices, 3:].sum(axis=0)
            bounds.append(binomial(agree, agree + disagree))
        sampled_spin[name] = sampled_bounds(
            (sum(lo for lo, _ in bounds) - 1) / 2,
            (sum(hi for _, hi in bounds) - 1) / 2,
            model["bell_overlap"],
        )
    pair_probability = (
        [1.0, 1.0] if ground_only else ratio_bounds(extra_gate, gate_weight, eps)
    )
    result = dict(
        terminal_reached_per_start=raw(total),
        gate_per_start=raw(gate_weight),
        extra_pair_given_terminal=ratio_bounds(
            float(weights[pairs > 0].sum()), total, eps
        ),
        extra_pair_given_gate=pair_probability,
        gate_and_extra_pair_per_start=raw(extra_gate),
        spin_on_gate=spin_record(gate),
        spin_on_gate_with_zero_extra_pairs=no_pair,
        spin_on_gate_with_extra_pair=has_pair,
        spin_on_single_with_other_charge=spin_record(other),
        pauli_counts=axis_counts,
        sampled_extra_pair_given_gate=sampled_bounds(*observed_extra, pair_probability),
        sampled_bell_overlap=sampled_spin,
        bond_signed_expectation_given_gate=ratio_bounds(contrast, gate_weight, eps),
        bond_signed_expectation_per_start=raw(contrast),
        pair_count_rival_signed_expectation=0,
        bond_counts=bond_counts,
        sampled_bond_plus_given_nonzero=bond_sign,
    )
    if ground_only:
        assert no_pair is None and np.all(pairs[gate] > 0)
    else:
        assert min(no_pair["bell_overlap"][0], has_pair["bell_overlap"][0]) > 0.5
    return result


def run():
    source = json.loads(SOURCE.read_bytes())
    ground = spectrum(4, 4, 4).low[0]
    words, where = car.stock(4, 4)
    neel = sum(1 << (x + 8 * (x % 2)) for x in range(8))
    pg = float(abs(ground["vector"][where[neel]]) ** 2)
    pg_err = 3 * ground["error"] + 1e-12
    assert (
        len(words) == 4900
        and source["ground"]["preparation_weight"][0]
        <= pg
        <= source["ground"]["preparation_weight"][1]
    )
    rng = np.random.default_rng(832467149)
    results = {}
    for bank in source["signed_branches"]:
        sign = bank["sign"]
        stock = (5, 4) if sign == 1 else (4, 3)
        bright, all_energies = windows(stock, bank, ground["vector"], ground["error"])
        results[str(sign)] = {}
        for label, counts, pair in (
            ("two_energy_pass", stock, bright),
            ("no_energy_filter", stock, all_energies),
            ("unpumped_host", (4, 4), (ground["vector"], ground["error"])),
        ):
            results[str(sign)][label] = report(
                counts, sign, *pair, pg, pg_err, label, rng
            )
        low = results[str(sign)]["two_energy_pass"]
        assert (
            low["spin_on_gate"]["eta"][0]
            > low["spin_on_single_with_other_charge"]["eta"][1]
        )
        assert low["bond_signed_expectation_given_gate"][0] > 0.17
    return dict(
        source_sha256=sha256(SOURCE.read_bytes()).hexdigest(),
        wait=WAIT,
        simulated_starts_per_bank=SHOTS,
        source_off_with_pump_success_required=0,
        early_bin_order=["ground_refused", "pump_refused", "window_refused"],
        pauli_bins_per_extra_pair_count=[
            "spin_site_not_single",
            "other_charge_agree",
            "other_charge_disagree",
            "gate_agree",
            "gate_disagree",
        ],
        bond_bin_order=[
            "ground_refused",
            "pump_refused",
            "window_refused",
            "gate_refused",
            "bond_zero",
            "bond_plus",
            "bond_minus",
        ],
        sign_banks=results,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    content = run()
    destination = HERE / "results.json"
    if options.write:
        destination.write_text(json.dumps(content, indent=2, allow_nan=False) + "\n")
    else:
        assert json.loads(destination.read_bytes()) == content
        print(
            "Replayed the charge-pair census, spin records, unfiltered controls and bond interference."
        )
