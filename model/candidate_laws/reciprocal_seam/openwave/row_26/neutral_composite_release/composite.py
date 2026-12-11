"""Release the eight-owner filtered singlet into two vacant material ports."""

import argparse
import json
from functools import cache
from hashlib import sha256
from itertools import combinations, permutations
from math import asin, ceil, floor, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import eigh
from scipy.sparse import coo_matrix, diags, eye, kron
from scipy.sparse.linalg import expm_multiply
from scipy.stats import beta

from ....electric import CHARGE_THIRDS
from ...row_14.neutral_singlet_profile import measure as filter_meter


HERE = Path(__file__).resolve().parent
RIM = filter_meter.rings.TARGET
PATH = (RIM[-1], *RIM[:-1])
WIDTH = len(PATH)
INPUT = (1, 1, 2, 2, 3, 3)
SHOTS = 2**29
HAND_SHOTS = 2**32
# Enough for both tails of every occupied bin in every reported meter.
TAIL = 0.01 / (2 * 65536)


@cache
def release_basis():
    """Keep all five correlated colour amplitudes on every material placement."""
    _, flux, _, _, weak_pairs, lift, _, exchange = filter_meter.make_registers()
    filtered_h = exchange / 2 + diags((flux**2).sum(axis=1) / 18)
    eig, v = eigh((lift.T @ filtered_h @ lift).toarray())
    assert eig[0] < 2 < eig[1]
    target = v[:, 0].reshape(len(weak_pairs), 5)
    colour_basis = lift[:90, :5].toarray()
    colours = np.array(sorted(set(permutations(INPUT))))
    colour_index = {tuple(c): i for i, c in enumerate(colours)}
    differences = []
    for j in range(5):
        swapped = colours.copy()
        swapped[:, [j, j + 1]] = swapped[:, [j + 1, j]]
        indices = [colour_index[tuple(c)] for c in swapped]
        restricted = colour_basis.T @ colour_basis[indices]
        assert np.allclose(colour_basis @ restricted, colour_basis[indices])
        differences.append((np.eye(5) - restricted) / 2)

    # 1 stands for a colour at this position. The five amplitudes retain the
    # actual colour ordering. Zeros are empty ports, fives are weak lowers.
    words = []
    for empty in combinations(range(WIDTH), 2):
        full = sorted(set(range(WIDTH)) - set(empty))
        for lower in combinations(full, 2):
            words.append(tuple(0 if i in empty else 5 if i in lower else 1 for i in range(WIDTH)))
    index = {word: i for i, word in enumerate(words)}
    initial = np.zeros((len(words), 5))
    for weak, amplitude in zip(weak_pairs, target):
        prepared = (0, *(5 if j in weak else 1 for j in range(8)), 0)
        initial[index[prepared]] = amplitude
    assert abs(np.linalg.norm(initial) - 1) < 1e-12

    labels = np.array(words)
    charge = np.array(CHARGE_THIRDS)[labels]
    assert not np.any(charge.sum(axis=1))
    prefix = charge.cumsum(axis=1)[:, :-1]
    occupied = (labels != 0).astype(int)
    load_work = 8 * np.square(np.diff(occupied, axis=1)).sum(axis=1)
    count = len(words)
    base = kron(diags(load_work, dtype=float), eye(5), format="csr")
    for j in range(WIDTH - 1):
        moved = labels.copy()
        moved[:, [j, j + 1]] = moved[:, [j + 1, j]]
        dest = np.array([index[tuple(w)] for w in moved])
        assert np.array_equal(prefix[dest, j], prefix[:, j] - charge[:, j] + charge[:, j + 1])
        assert np.array_equal(np.delete(prefix[dest], j, axis=1), np.delete(prefix, j, axis=1))
        swap = coo_matrix((np.ones(count), (dest, np.arange(count))), shape=(count, count))
        base += kron((eye(count) - swap) / 2, eye(5), format="csr")
        # Two colours exchange their positions within the six-stock singlet.
        pair = (labels[:, j] == 1) & (labels[:, j + 1] == 1)
        ranks = (labels[:, :j] == 1).sum(axis=1)
        for k, action in enumerate(differences):
            base += kron(diags((pair & (ranks == k)).astype(float)), action, format="csr")
    return labels, prefix, base, initial.ravel()


def release_hamiltonian(prefix, base, winding, electric_gain):
    """The parked exterior fixes the offset from each word's prefix charges."""
    electric = electric_gain * np.sum((prefix + winding) ** 2, axis=1) / 18
    internal = base.shape[0] // len(prefix)
    return base + diags(np.repeat(electric, internal))


def evolved_amplitudes(prefix, base, initial, winding, electric_gain, dwell):
    h = release_hamiltonian(prefix, base, winding, electric_gain)
    internal = len(initial) // len(prefix)
    return expm_multiply((-1j * dwell) * h, initial).reshape(len(prefix), internal)


def probabilities(amplitudes):
    p = (np.abs(amplitudes) ** 2).sum(axis=1)
    if abs(p.sum() - 1) > 2e-12:
        raise ArithmeticError("Released material probabilities do not sum to one")
    return p / p.sum()


def translated_lines(labels, initial):
    """Give each translated support its own copy of the input internal line.

    After the support projection the inverse source circuit clears the blank
    field b without reading the internal word, making the filter see F-b.
    Dressed exchange on each block acts on its five colour columns exactly as
    on the input. The unique row-14 line below two is therefore this vector.
    """
    index = {tuple(w): i for i, w in enumerate(labels)}
    original = initial.reshape(len(labels), 5)
    translated = []
    for offset in (-1, 0, 1):
        order = [index[tuple(w)] for w in np.roll(labels, offset, axis=1)]
        line = np.zeros_like(original)
        line[order] = original
        translated.append(line)
    flat = np.array(translated).reshape(3, -1)
    assert np.allclose(flat @ flat.T, np.eye(3))
    return translated


def filter_readout(amplitudes, pd, labels, lines, tag):
    # First distinguish the support with vacancy projectors only. A complete
    # stock read before the internal filter would destroy its colour coherence.
    outcomes = []
    contiguous = np.zeros(len(labels), dtype=bool)
    for start, line in enumerate(lines):
        block = (labels[:, start:start + 8] != 0).all(axis=1)
        contiguous |= block
        accepted = abs(np.vdot(line, amplitudes)) ** 2
        rejected = pd[block].sum() - accepted
        if rejected < -2e-13:
            raise ArithmeticError("Internal-line projector exceeds its support")
        outcomes.extend((float(accepted), max(float(rejected), 0)))
    outcomes.append(float(pd[~contiguous].sum()))
    weights = np.array(outcomes)
    if abs(weights.sum() - 1) > 2e-12:
        raise ArithmeticError("The support and its three internal-line filters do not exhaust the release")
    counts = draw(weights, "internal-line/" + tag, SHOTS)
    return {
        "counts": counts.tolist(),
        "translated_line": meter(np.array([1, 0, 0, 0, 1, 0, 0]), counts, weights),
        "signed_translated_line": meter(np.array([-1, 0, 0, 0, 1, 0, 0]), counts, weights),
        "same_home_line": meter(np.array([0, 0, 1, 0, 0, 0, 0]), counts, weights),
    }


def material_readers(labels):
    occupied = (labels != 0).astype(int)
    address = np.arange(WIDTH)
    span = np.array([np.ptp(np.nonzero(w)[0]) for w in occupied])
    total = occupied @ address - 36
    return {
        "occupied_sum_minus_launch": total,
        "left_pickup": occupied[:, 0],
        "right_pickup": occupied[:, -1],
        "right_minus_left_occupancy": occupied[:, -1] - occupied[:, 0],
        "lower_right_minus_left": (labels[:, -1] == 5).astype(int) - (labels[:, 0] == 5),
        "charge_dipole_thirds": np.array(CHARGE_THIRDS)[labels] @ address,
        "eight_owners_contiguous": (span == 7).astype(int),
        "contiguous_translated": ((span == 7) & (total != 0)).astype(int),
        "contiguous_signed_translation": (span == 7) * np.sign(total),
    }


def point_basis():
    # One upper stock on an otherwise empty open path. It starts as an equal
    # classical mixture of the two central addresses; partners exchange results.
    labels = 4 * np.eye(WIDTH, dtype=int)
    gradient = np.diff(np.eye(WIDTH), axis=0)
    base = diags(8 * abs(gradient).sum(axis=0)) + coo_matrix(gradient.T @ gradient / 2)
    return labels, np.zeros((WIDTH, WIDTH - 1), dtype=int), base


def draw(pd, label, shots):
    seed = int.from_bytes(sha256(label.encode("ascii")).digest()[:16], "big")
    return np.random.default_rng(seed).multinomial(shots, pd / pd.sum())


def check_record(expected, actual, path):
    """Report the first differing field, including the case and array index."""
    if path.endswith("/mean_interval_trillionths"):
        # Inverse-beta bounds can straddle the last printed division across builds.
        for endpoints in (expected, actual):
            if (not isinstance(endpoints, list) or len(endpoints) != 2
                    or any(type(n) is not int for n in endpoints) or endpoints[0] > endpoints[1]):
                raise ValueError(f"{path}: invalid interval endpoints")
        if any(abs(a - b) > 1 for a, b in zip(expected, actual, strict=True)):
            raise ValueError(f"{path}: interval differs by more than one trillionth")
    elif isinstance(expected, dict) and isinstance(actual, dict) and expected.keys() == actual.keys():
        for key in expected:
            check_record(expected[key], actual[key], f"{path}/{key}")
    elif isinstance(expected, list) and isinstance(actual, list) and len(expected) == len(actual):
        for index, (left, right) in enumerate(zip(expected, actual)):
            check_record(left, right, f"{path}/{index}")
    elif type(expected) is not type(actual) or expected != actual:
        if isinstance(expected, (dict, list)) or isinstance(actual, (dict, list)):
            raise ValueError(f"{path}: different record shape or keys")
        raise ValueError(f"{path}: deposited {expected!r}, regenerated {actual!r}")


def bin_bounds(hits, n):
    a = beta.ppf(TAIL, hits, n - hits + 1)
    b = beta.isf(TAIL, hits + 1, n - hits)
    return np.where(hits == 0, 0, a), np.where(hits == n, 1, b)


def meter(values, counts, pd):
    bins, index = np.unique(values, return_inverse=True)
    sums = np.zeros(len(bins), dtype=np.int64)
    np.add.at(sums, index, counts)
    # Subtract the modal bin before interval arithmetic. The exact probabilities
    # sum to one, so this avoids counting the modal bin's error twice.
    anchor = bins[np.argmax(sums)]
    delta = bins - anchor
    a, b = bin_bounds(sums, int(counts.sum()))
    lo = anchor + np.minimum(delta * a, delta * b).sum()
    hi = anchor + np.maximum(delta * a, delta * b).sum()
    mean = float(values @ pd)
    if min(values) < 0 and abs(mean) < 1e-13:
        mean = 0.0
    return {
        "forecast_mean": float(f"{mean:.9g}"),
        "count_sum": int(values @ counts),
        "mean_interval_trillionths": [floor(1e12 * lo), ceil(1e12 * hi)],
    }


def stock_record(counts, pd, readers, vacancy_bin):
    pairs = np.zeros(WIDTH * (WIDTH - 1) // 2, dtype=np.int64)
    np.add.at(pairs, vacancy_bin, counts)
    return {
        "vacancy_pair_counts": pairs.tolist(),
        "meters": {name: meter(x, counts, pd) for name, x in readers.items()},
    }


def stock_counts(values, categories):
    """Validate a deposited integer count before conversion to machine integers."""
    if (not isinstance(values, list) or len(values) != categories
            or any(type(n) is not int or not 0 <= n <= SHOTS for n in values)
            or sum(values) != SHOTS):
        raise ValueError("Invalid stock-count inventory")
    return np.array(values, dtype=np.int64)


def sampled_stock_record(pd, tag, readers, vacancy_bin):
    counts = draw(pd, "body/" + tag, SHOTS)
    if tag != "t2/one_edge/g1/f-1":
        return stock_record(counts, pd, readers, vacancy_bin)

    # This bank encounters the binomial rejection rule corrected since NumPy
    # 2.3.5. Both complete acquisitions are retained, conditional on the same
    # dressed-word probabilities and PCG64 seed. All integer outputs stay exact.
    archive = json.loads((HERE / "sampler-acquisitions.json").read_bytes())
    check_record(archive["label"], "body/" + tag, tag + "/label")
    # One grid step is under 0.008 expected counts at this exposure. The
    # grid identifies the input; the sampler still receives the full Born law.
    scaled = pd * 2**36
    if np.min(abs(scaled % 1 - 0.5)) / 2**36 < 1e-15:
        raise ValueError(f"{tag}: insufficient margin to identify the rounded Born law")
    ticket = np.rint(scaled).astype("<i8")
    check_record(archive["probabilities_rounded_to_units_of_2^-36_sha256"],
                 sha256(ticket.tobytes()).hexdigest(), tag + "/Born law")
    original = stock_counts(archive["numpy_2.5.1_counts"], len(pd))
    older = stock_counts(archive["numpy_2.3.5_counts"], len(pd))
    raw = np.array([original, older], dtype="<i8").tobytes()
    check_record("8154fc122fe21f26d3235bef6f57dffa007f794021330b3ceb285510488854fc",
                 sha256(raw).hexdigest(), tag + "/complete acquisitions")
    check_record(archive["numpy_2.3.5_readouts"], stock_record(older, pd, readers, vacancy_bin),
                 tag + "/NumPy 2.3.5 readouts")
    if np.__version__ == "2.3.5":
        check_record(older.tolist(), counts.tolist(), tag + "/NumPy 2.3.5 draw")
    elif np.__version__ in ("2.5.1", "2.5.3") or not np.array_equal(counts, older):
        check_record(original.tolist(), counts.tolist(), tag + "/original draw")
    return stock_record(original, pd, readers, vacancy_bin)


def hand():
    p = sin(0.5) ** 2
    hits = int(draw(np.array([1 - p, p]), "width-release/unit-hand", HAND_SHOTS)[1])
    lo, hi = bin_bounds(hits, HAND_SHOTS)
    return {
        "owners": filter_meter.rings.REFERENCE[:2],
        "incident": HAND_SHOTS,
        "transferred": hits,
        "first_branch_action_billionths": [
            floor(2e9 * asin(sqrt(lo))), ceil(2e9 * asin(sqrt(hi)))
        ],
    }


def source_settings():
    source = json.loads((HERE / "source.json").read_bytes())
    assert tuple(source["target_path"]) == PATH
    assert source["manifest_sha256"] == filter_meter.rings.MANIFEST
    for template, circuit, gains, strengths in (
        ("rim", "rim", (1,), (0, 1, -1, 2, -2)),
        ("rim", "rim", (0.5,), (0, 1, -1)),
        ("rim", "rim", (0,), (0, 2, -2)),
        ("one_edge", "hexagon", (1, 0), (1, -1)),
        ("reference", "reference", (1,), (1, -1)),
    ):
        for gain in gains:
            for f in strengths:
                readings = source["panels"][f"{circuit}/{f}"]["target_oriented_thirds"]
                yield f"{template}/g{gain}/f{f:+d}", gain, np.array(readings[:-1])


def timing_envelopes(h, psi, dt, centre, lines):
    """Transport a measured first-branch hand interval to the two held pointers.

    On |s| <= 1 expand exp(-i H dt s) at the nominal release. The integral
    Taylor remainder has norm at most ||H dt||^6/6!, since H is self-adjoint.
    The probability polynomial is evaluated in powers of s, whose nonconstant
    coefficient moduli bound its variation throughout the clock interval.
    """
    vector = psi.ravel()
    terms = [vector]
    for k in range(1, 6):
        terms.append((-1j * dt / k) * (h @ terms[-1]))
    norm_bound = float(np.asarray(abs(h).sum(axis=1)).max())
    remainder = (norm_bound * dt) ** 6 / 720
    coefficients = np.array(terms)
    line_coordinates = coefficients @ np.array([lines[0].ravel(), lines[2].ravel()]).T
    results = {}
    for name, basis, values in (
        ("occupied_sum_minus_launch", coefficients, np.repeat(centre, 5)),
        ("translated_line", line_coordinates, np.ones(2)),
    ):
        gram = (basis.conj() * values) @ basis.T
        const = float(gram[0, 0].real)
        errors = [
            abs(sum(gram[k, j - k] for k in range(max(0, j - 5), min(5, j) + 1)).real)
            for j in range(1, 11)
        ]
        radius = sum(errors) + max(abs(values)) * remainder * (2 + remainder) + 2e-12
        results[name] = [
            floor(1e12 * max(min(values) if name != "translated_line" else 0, const - radius)),
            ceil(1e12 * min(max(values), const + radius)),
        ]
    return results


def acquire():
    filter_meter.enrol(None)
    labels, prefix, base, initial = release_basis()
    readers = material_readers(labels)
    lines = translated_lines(labels, initial)
    pairs = list(combinations(range(WIDTH), 2))
    vacancy_bin = np.array([pairs.index(tuple(np.flatnonzero(w == 0))) for w in labels])
    results = {}
    point, fields, h = point_basis()
    point_results = {}
    subset = filter_meter.HERE / "readings.json"
    prior = json.loads(subset.read_bytes())
    clock = hand()
    unit_dt = max(abs(x / 1e9 - 1) for x in clock["first_branch_action_billionths"])
    for dwell in (1, 2, len(filter_meter.SOURCE)):
        for setting, gain, field in source_settings():
            tag = f"t{dwell}/{setting}"
            amplitudes = evolved_amplitudes(prefix, base, initial, field, gain, dwell)
            pd = probabilities(amplitudes)
            results[tag] = {
                **sampled_stock_record(pd, tag, readers, vacancy_bin),
                "coherent_reread": filter_readout(amplitudes, pd, labels, lines, tag),
                "forecast_over_hand_interval_trillionths": timing_envelopes(
                    release_hamiltonian(prefix, base, field, gain), amplitudes, unit_dt * dwell,
                    readers["occupied_sum_minus_launch"], lines,
                ),
            }
            if gain:
                pp = sum(probabilities(evolved_amplitudes(fields, h, v, field, gain, dwell))
                         for v in np.eye(WIDTH)[4:6]) / 2
                upper = draw(pp, "upper/" + tag, SHOTS)
                point_results[tag] = {
                    "address_counts": upper.tolist(),
                    "occupied_address": meter(np.arange(WIDTH), upper, pp),
                }
    return {
        "run_manifest_sha256": filter_meter.rings.MANIFEST,
        "blank_source_receipt_lf_sha256": sha256((HERE / "source.json").read_text(
            encoding="utf-8").encode("utf-8")).hexdigest(),
        "material_path_owners_left_to_right": PATH,
        "one_booking_hand": clock,
        "original_filter_receipt_sha256": sha256(subset.read_bytes()).hexdigest(),
        "original_filter_incident": prior["shots_per_meter"],
        "original_filter_rejected_accepted": prior["electric_singlet"]["filter_acceptance"]["counts"],
        "colour_words_per_placement": 90,
        "singlet_dimension_per_placement": 5,
        "number_of_material_placements": len(labels),
        "shots_per_histogram": SHOTS,
        "coherent_reread_order": ["left_line", "left_other", "home_line", "home_other",
                                  "right_line", "right_other", "noncontiguous"],
        "vacancy_pair_order": pairs,
        "filtered_composite": results,
        "neutral_upper": point_results,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--write", action="store_true")
    group.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    encoded = json.dumps(acquire(), indent=2) + "\n"
    receipt = HERE / "composite.json"
    if args.write:
        receipt.write_text(encoded, encoding="utf-8", newline="\n")
    else:
        check_record(json.loads(receipt.read_bytes()), json.loads(encoded), "composite")


if __name__ == "__main__":
    main()
