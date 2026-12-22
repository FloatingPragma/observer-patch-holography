"""Calculate all first refusals, terminal separations and interferometer outcomes."""
import argparse
import hashlib
import json
from collections import deque
from itertools import combinations
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.executable_model import carrier
from ..row_30.retained_cycle.__main__ import cycle, mode, schedule
from .fragments import comparison

HERE = Path(__file__).resolve().parent
TRIALS = 2**20
SEEDS = (172231, 172259)


def federation_cycle():
    board = carrier.federation(0)
    start, end = board.external[0]
    parents = {start: None}
    pending = deque([start])
    while end not in parents:
        site = pending.popleft()
        for other in board.neighbours[site]:
            if (site, other) != (start, end) and other not in parents:
                parents[other] = site
                pending.append(other)
    path = []
    site = end
    while site is not None:
        path.append(site)
        site = parents[site]
    path.reverse()
    while len(path) < 24:
        for j, a in enumerate(path):
            b = path[(j + 1) % len(path)]
            choices = set(board.neighbours[a]).intersection(board.neighbours[b]).difference(path)
            if choices:
                path.insert(j + 1, min(choices))
                break
        else:
            raise ValueError("the geometric bypass did not extend to 24 sites")
    return path


def check_bookings(path, board):
    generators = law.generators(*law.port_vectors())
    for a, b in zip(path, path[1:] + path[:1], strict=True):
        if b not in board.neighbours[a]:
            raise ValueError("route contains a non-native seam")
        terms = law.seam_terms(generators[a % 12], generators[b % 12])
        keep, refuse = law.kraus(law.seam_unitary(terms, 0))
        if not np.array_equal(keep[:, :3], np.eye(6)[:, :3]) or np.any(refuse[:, :3]):
            raise ValueError("the zero booking disturbs the enrolled colours")
    if any(np.clip(aa + bb - 2, 0, 2) != 0 for aa in (-1, 1) for bb in (-1, 1)):
        raise ValueError("a positive cross sign activated the booking")


def two_colour_basis(n, winding=None):
    # An unordered pair denotes the normalized symmetric colour assignment
    # (red at a, blue at b) + (blue at a, red at b) on those two sites.
    pairs = list(combinations(range(n), 2))
    index = {pair: j for j, pair in enumerate(pairs)}
    dimer_count = n // 2
    if winding is None:
        winding = dimer_count // 2
    alternating = 2 * winding == dimer_count
    columns, labels = [], []
    for gap in range(dimer_count // 2 + 1):
        if 2 * gap == dimer_count and winding % 2:
            continue
        wave = np.zeros(len(pairs), dtype=float if alternating else complex)
        for j in range(dimer_count):
            phase = (-1)**j if alternating else np.exp(2j*np.pi*j*winding/dimer_count)
            if gap == 0:
                wave[index[2*j, 2*j + 1]] += phase
            else:
                k = (j + gap) % dimer_count
                for a in (2*j, 2*j + 1):
                    for b in (2*k, 2*k + 1):
                        wave[index[tuple(sorted((a, b)))]] += phase / 2
        norm = np.linalg.norm(wave)
        if norm:
            columns.append(wave / norm)
            labels.append(gap)
    return pairs, np.column_stack(columns), labels


def pair_itinerary(path, pairs):
    index = {pair: j for j, pair in enumerate(pairs)}
    itinerary = []
    for a, b in schedule(path, 1):
        exchanged = list(range(len(path)))
        exchanged[a], exchanged[b] = b, a
        itinerary.append([index[tuple(sorted((exchanged[i], exchanged[j])))] for i, j in pairs])
    return itinerary


def propagate(incoming, itinerary, odd_amplitude=0, periods=1):
    """Return the surviving amplitude and the unconditional first-minus probabilities."""
    wave = incoming.copy()
    first_minus = []
    for _ in range(periods):
        for permutation in itinerary:
            swapped = wave[permutation]
            odd = (wave - swapped) / 2
            first_minus.append((1 - abs(odd_amplitude)**2) * np.sum(abs(odd)**2, axis=0))
            wave = (wave + swapped) / 2 + odd_amplitude * odd
    return wave, np.asarray(first_minus)


def one_mark_factors(path):
    n = len(path)
    dimers = n // 2
    single = []
    for winding in range(dimers):
        source = mode(n, winding)
        wave = source.copy()
        for a, b in schedule(path, 1):
            wave[a] = wave[b] = (wave[a] + wave[b]) / 2
        amplitude = np.vdot(source, wave)
        if np.linalg.norm(wave - amplitude * source) > 1e-12 or abs(amplitude.imag) > 1e-12:
            raise ValueError("single-colour release left its measured spatial mode")
        single.append(amplitude.real)
    return single


def numbers(values):
    rounded = np.round(np.asarray(values, dtype=float), 12)
    return np.where(rounded == 0, 0.0, rounded).tolist()


def detector(weights, random_sources):
    probabilities = np.asarray(weights, dtype=float)
    if probabilities.min() < -1e-12 or abs(probabilities.sum() - 1) > 1e-12:
        raise ValueError("incomplete detector")
    probabilities = np.maximum(probabilities, 0)
    probabilities /= probabilities.sum()
    return {"probabilities": numbers(probabilities),
            "draws": [rng.multinomial(TRIALS, probabilities).tolist() for rng in random_sources]}


def terminal_banks(source, wave, first_minus, pairs, n, random_sources):
    dimer_count = n // 2
    gap = np.array([min((b//2 - a//2) % dimer_count, (a//2 - b//2) % dimer_count)
                    for a, b in pairs])
    distances = np.bincount(gap, weights=abs(wave)**2, minlength=dimer_count // 2 + 1)
    banks = {"dimer_distance": detector([*distances, *first_minus], random_sources)}
    lookup = {pair: i for i, pair in enumerate(pairs)}
    translated = [lookup[tuple(sorted(((a + 2) % n, (b + 2) % n)))] for a, b in pairs]
    visibility = np.vdot(wave, wave[translated]).real
    norm = np.vdot(wave, wave).real
    banks["translation"] = detector([(norm + visibility)/2, (norm - visibility)/2, *first_minus],
                                    random_sources)
    overlap = np.vdot(source, wave)
    for axis, phase in (("X", 1), ("Y", -1j)):
        clicks = [abs(1 + sign * phase * overlap)**2 / 4 for sign in (1, -1)]
        orthogonal = (norm - abs(overlap)**2) / 2
        banks[axis] = detector([*clicks, orthogonal, *(first_minus / 2)], random_sources)
    return banks


def exit_bank(source, pairs, itinerary, random_sources):
    wave = source
    outside = np.array([min((b//2 - a//2) % 6, (a//2 - b//2) % 6) >= 2 for a, b in pairs])
    weights = []
    for _ in range(4):
        wave, refused = propagate(wave, itinerary)
        weights.extend(refused)
        weights.append(np.vdot(wave[outside], wave[outside]).real)
        wave[outside] = 0
    weights.append(np.vdot(wave, wave).real)
    return detector(weights, random_sources)


def fresh_stock_bank(source, pairs, itinerary, random_sources):
    # A terminal position read covers the delivered pair. Only independent
    # copies of the two endpoint marginals participate in the sharp comparison.
    n = len(itinerary)
    probability_mark = np.zeros(n)
    for (a, b), weight in zip(pairs, abs(source)**2, strict=True):
        probability_mark[[a, b]] += weight
    local = np.column_stack((1-probability_mark, probability_mark/2, probability_mark/2))
    survival = 1.
    first_minus = []
    for a, b in schedule(tuple(range(n)), 1):
        positive = (1 + np.dot(local[a], local[b])) / 2
        first_minus.append(survival * (1-positive))
        survival *= positive
    # On every surviving sign the untouched delivered input has zero booking.
    distance = abs(np.array([a//2 - b//2 for a, b in pairs]))
    bins = np.bincount(np.minimum(distance, n//2-distance), weights=survival*abs(source)**2)
    return detector([*bins, *first_minus], random_sources)


def ring_result(path, board, random_sources, draw_banks):
    n = len(path)
    check_bookings(path, board)
    pairs, basis, gaps = two_colour_basis(n)
    itinerary = pair_itinerary(path, pairs)
    advanced, _ = propagate(basis, itinerary)
    matrix = basis.T @ advanced
    if np.linalg.norm(advanced - basis @ matrix) > 1e-12:
        raise ValueError("relative-mode basis missed an output")
    eigenvalues, modes = np.linalg.eigh(matrix)
    single = one_mark_factors(path)
    dimers = len(single)
    fragments = [single[k] * single[(dimers//2-k) % dimers] for k in range(dimers)]
    # All eigenvectors above the independent-fragment threshold are included.
    above = eigenvalues > max(fragments) + 1e-12
    projector = modes[:, above] @ modes[:, above].T
    packet = {
        "port_cycle": list(path), "relative_dimer_basis": gaps,
        "transfer": numbers(matrix), "amplitude_eigenvalues": numbers(eigenvalues),
        "separate_fragment_products": numbers(fragments),
        "above_fragment_projection_by_input": numbers(np.diag(projector)),
    }
    # Select the leading bound response to the *same separated input* on both
    # sizes. The spectral projection is stable under a change of degenerate basis.
    leading = abs(eigenvalues - eigenvalues[-1]) < 1e-11
    component = modes[:, leading] @ modes[gaps.index(2), leading]
    component /= np.linalg.norm(component)
    packet["leading_relative_distribution_from_gap_two"] = numbers(abs(component)**2)
    packet["all_total_windings"] = []
    for k in range(dimers):
        _, waves, _ = two_colour_basis(n, k)
        propagated, _ = propagate(waves, itinerary)
        block = waves.conj().T @ propagated
        if np.linalg.norm(propagated - waves @ block) > 1e-12:
            raise ValueError("a total-winding read lost part of the return")
        spectrum = np.linalg.eigvalsh(block)
        ceiling = max(single[j] * single[(k-j) % dimers] for j in range(dimers))
        packet["all_total_windings"].append({
            "winding": k, "amplitudes": numbers(spectrum), "fragment_ceiling": round(ceiling, 12),
        })
    if draw_banks:
        packet["banks"] = {}
        for label, odd in (("sharp", 0), ("changed", 0.5j)):
            for i, gap in enumerate(gaps):
                for time in ((0, 1, 2, 4) if label == "sharp" else (1,)):
                    result, refusals = propagate(basis[:, i], itinerary, odd, time)
                    key = f"{label}/gap{gap}/cycles{time}"
                    packet["banks"][key] = terminal_banks(
                        basis[:, i], result, refusals, pairs, n, random_sources)
        packet["first_exterior_read"] = exit_bank(basis[:, 0], pairs, itinerary, random_sources)
        packet["fresh_stocks_separated_input"] = fresh_stock_bank(
            basis[:, gaps.index(2)], pairs, itinerary, random_sources)
    return packet


def acquire():
    random_sources = [np.random.default_rng(seed) for seed in SEEDS]
    paths = [list(cycle()), federation_cycle()]
    return {
        "law_sha256": hashlib.sha256(Path(law.__file__).read_bytes()).hexdigest(),
        "source": "One red, one blue, symmetric colour assignment in the first triplet",
        "seeds": list(SEEDS), "draws_per_station_and_bank": TRIALS,
        "category_order": {
            "dimer_distance": "gap 0 to half the dimer count, then first negative in seam order",
            "translation": "positive and negative translation fringe, then first negative in seam order",
            "X/Y": "positive, negative, other accepted, then first negative in seam order; balanced vacuum arm",
            "first_exterior_read": "four cycles of 12 first-minus bins and one exterior-hit bin, then surviving core",
        },
        "cell": ring_result(paths[0], carrier.cell(), random_sources, True),
        "federation": ring_result(paths[1], carrier.federation(0), random_sources, False),
        "inventory_on_cell": comparison(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    record = HERE / "results.json"
    output = json.dumps(acquire(), indent=1, ensure_ascii=False) + "\n"
    if args.check:
        if record.read_text() != output:
            raise SystemExit("pair records differ from the replay")
        print("pair records reproduce on both native cycles")
    else:
        record.write_text(output)


if __name__ == "__main__":
    main()
