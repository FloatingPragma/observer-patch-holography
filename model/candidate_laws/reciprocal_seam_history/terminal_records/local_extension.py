"""Classical response laws on the booked Reciprocal Seam terminal menu."""

import argparse
from collections import Counter
import ctypes
from itertools import product
import json
from math import isclose, sqrt
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


AXES = ("X", "Y", "Z")
CARDS = range(8)
BIN_ORDER = ((-1, -1), (-1, 1), (1, -1), (1, 1))


def _sign(word, axis):
    return 2 * ((word >> axis) & 1) - 1


def cartesian_counts(pair_words):
    """Keep all four outcomes for each independent pair of axis choices."""
    pairs = tuple(pair_words)
    if not pairs or any(type(c) is not int or c not in CARDS for pair in pairs for c in pair):
        raise ValueError("A nonempty bank of three-bit endpoint pairs is required")
    tables = {}
    for a, first in enumerate(AXES):
        for b, second in enumerate(AXES):
            counts = Counter((_sign(left, a), _sign(right, b)) for left, right in pairs)
            tables[first + second] = [counts[outcome] for outcome in BIN_ORDER]
    return tables


def lookup_counts(mask):
    """Keep Z and X at the left. Read the indicated lookup table on the right's card."""
    if type(mask) is not int or mask not in range(256):
        raise ValueError("A local binary response on all eight words is required")
    tables = []
    for axis in (2, 0):
        bins = Counter((_sign(c, axis), _sign(mask, c ^ 7)) for c in CARDS)
        tables.append([bins[outcome] for outcome in BIN_ORDER])
    return tables


def tilted_distance():
    """Best local lookup approximation to the four complete tilted-setting sign laws."""
    # For B0 and B1 along -(Z+X) and -(Z-X), the singlet correlations
    # in Z,X order are (+,+) and (+,-), each of magnitude 1/sqrt(2).
    tables = [lookup_counts(mask) for mask in range(256)]
    errors = []
    for signs in [(1, 1), (1, -1)]:
        target = [[(1 + a * b * s / sqrt(2)) / 4 for a, b in BIN_ORDER] for s in signs]
        errors.append([max(sum(abs(n / 8 - p) for n, p in zip(counts, law, strict=True)) / 2
                           for counts, law in zip(candidate, target, strict=True))
                       for candidate in tables])
    # Each setting has its own local response function. Search the full product.
    worst = [max(first, second) for first, second in product(*errors)]
    best = min(worst)
    lower_bound = (2 * sqrt(2) - 2) / 8
    if not isclose(best, lower_bound, abs_tol=1e-14, rel_tol=0):
        raise ArithmeticError("The lookup search does not attain the Bell distance bound")
    masks = []
    for orientation in (1, -1):
        mask = 0
        for r in CARDS:
            z, x, y = (-_sign(r, axis) for axis in (2, 0, 1))
            answer = z if z == orientation * x else y
            mask |= int(answer > 0) << r
        masks.append(mask)
    if not isclose(max(errors[b][mask] for b, mask in enumerate(masks)), best, abs_tol=1e-14, rel_tol=0):
        raise ArithmeticError("The local tie-breaking reader misses the optimum")
    return {"right_lookup_pairs": len(worst), "minimum_worst_setting_tv": best,
            "optimal_pairs": sum(isclose(value, best, abs_tol=1e-14, rel_tol=0) for value in worst),
            "attaining_right_masks": masks, "counts_in_B_then_A_order": [tables[m] for m in masks]}


def prediction():
    cards = cartesian_counts((c, c ^ 7) for c in CARDS)
    independent = cartesian_counts(product(CARDS, repeat=2))
    wrong_sign = cartesian_counts((c, c) for c in CARDS)
    extreme_banks = {}
    for parity in (0, 1):
        bank = [c for c in CARDS if c.bit_count() % 2 == parity]
        tables = cartesian_counts((c, c ^ 7) for c in bank)
        if any([2 * n for n in tables[axes]] != counts for axes, counts in cards.items()):
            raise ArithmeticError("The four-word control disagrees with a Cartesian joint reading")
        extreme_banks[str(parity)] = bank
    for axes, counts in cards.items():
        expected = [0, 4, 4, 0] if axes[0] == axes[1] else [2] * 4
        if counts != expected or independent[axes] != [16] * 4:
            raise ArithmeticError("The card or independent-partner law changed")
        if axes[0] == axes[1] and wrong_sign[axes] != [4, 0, 0, 4]:
            raise ArithmeticError("A same-sign partner escaped the matched-axis comparison")
    # Condition on any common pre-choice history, card, and local randomness.
    # Each endpoint has a definite answer for each of its two settings.
    vertices = Counter(a0 * (b0 + b1) + a1 * (b0 - b1)
                       for a0, a1, b0, b1 in product((-1, 1), repeat=4))
    if vertices != {-2: 8, 2: 8}:
        raise ArithmeticError("Wrong set of deterministic Bell scores")
    return {"sign_bin_order": BIN_ORDER, "instructions": cards,
            "independent_partners": independent, "same_sign_partners": wrong_sign,
            "four_word_cartesian_extensions": extreme_banks,
            "deterministic_bell_scores": dict(vertices), "tilted_local_search": tilted_distance()}


def _read_material(level, word):
    # Terminal columns 15 (axis readings) and 16 (sector); weak is sector 2.
    if level in (4, 5):
        return (word, 2)
    return (255, (0, 1, 1, 1, 2, 2, 3)[level])


def _load(level):
    return (0, 1, 1, 1, 1, 1, 2)[level]


def _mix(value):
    """SplitMix64 permutation used by the deposited source."""
    mask = 2**64 - 1
    value = (value + 0x9E3779B97F4A7C15) & mask
    value = ((value ^ (value >> 30)) * 0xBF58476D1CE4E5B9) & mask
    value = ((value ^ (value >> 27)) * 0x94D049BB133111EB) & mask
    return value ^ (value >> 31)


def _check_booking(probe, seed, left, right, phase):
    observed = (ctypes.c_uint8 * 12)()
    probe(seed, left[0] + 8 * left[1], right[0] + 8 * right[1], phase, observed)
    loads = (_load(left[0]), _load(right[0]))
    status = 2 if phase == 2 else int(set(loads) == {0, 2})
    # The receipt is high on the lower address after strict service or refusal.
    receipts = [loads[0] + 4 * status + 16 * (status != 0),
                loads[1] + 4 * status + 16 * (status == 0)]
    if list(observed[:2]) != receipts:
        raise ArithmeticError("The local completion receipts differ")
    if status == 1:
        # Owner zero and its local gateway slot zero on this fixture. The
        # repeat has its own sampling key. No detector byte selects the word.
        tag = 16 + 3 * int(phase != 0)
        card = _mix(seed ^ _mix(0) ^ _mix(tag)) & 7
        output = ((4, card), (4, card ^ 7))
    else:
        card = None
        output = (left, right)
    before = [value for stock in output for value in _read_material(*stock)]
    after = [value for stock in reversed(output) for value in _read_material(*stock)]
    flight = [_load(stock[0]) for stock in reversed(output)]
    if list(observed[2:]) != before + flight + after:
        raise ArithmeticError("A service, supplied stock exchange or terminal reading differs")
    return status, card


def native_probe():
    """Exercise the original C++ operations on each conditional local input."""
    # Spins on levels other than weak never reach a terminal axis reader.
    # Enumerate both weak producers' tags, including prepared or written stock.
    stocks = [(level, c) for level in range(7) for c in (CARDS if level in (4, 5) else (0,))]
    counts = Counter()
    strict_words = {}
    with TemporaryDirectory() as work:
        source = Path(__file__).with_name("probe_contact.cpp")
        binary = Path(work) / "contact.so"
        subprocess.run(["c++", "-std=c++17", "-O2", "-fPIC", "-shared", source, "-o", binary], check=True)
        probe = ctypes.CDLL(str(binary)).probe_contact
        probe.argtypes = [ctypes.c_uint64, ctypes.c_uint8, ctypes.c_uint8, ctypes.c_uint,
                          ctypes.POINTER(ctypes.c_uint8)]
        probe.restype = None
        for phase, left, right in product(range(3), stocks, stocks):
            active = phase != 2 and {_load(left[0]), _load(right[0])} == {0, 2}
            words = set()
            for seed in range(64 if active else 1):
                status, card = _check_booking(probe, seed, left, right, phase)
                counts[("quiet", "strict", "refused")[status]] += 1
                if card is not None:
                    words.add(card)
            if active:
                if words != set(CARDS):
                    raise ArithmeticError("Source seeds missed a native three-bit word")
                strict_words[f"{('primary', 'repeat')[phase]}/{left[0]}-{right[0]}"] = sorted(words)
    return {"conditional_bookings": dict(counts), "strict_words_by_phase_and_order": strict_words}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--native", action="store_true", help="exercise the POSIX C++17 release kernel")
    result = prediction()
    if cli.parse_args().native:
        result["released_kernel"] = native_probe()
    print(json.dumps(result, indent=2))
