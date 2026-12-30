"""Direct readings for the test with an unselected source and fresh exteriors."""

import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np


HERE = Path(__file__).resolve().parent
whole = run_path(str(HERE / "whole.py"))
routes = whole["runs"]
test = whole["proof"]["test"]
ARCHIVE = HERE / "blind.json.gz"
SEEDS = (71107, 71108, 71109)
SOURCE = 7133
# Chosen from the interval check on original bookings. Exclude the source.
FRAME = (
    2568, 2570, 2572, 2575, 2594, 2596, 2600, 2602, 2604, 2607, 2608, 2610,
    2612, 2615, 2617, 2619, 2621, 2622, 2640, 2644, 2647, 2657, 2659, 2661,
    2662, 2665, 2667, 2669, 2670, 2677, 2680, 2682, 2684, 2687, 2692, 2698,
    2704, 2706, 2708, 2711, 2715, 2717, 2718, 2752, 2754, 2756, 2759, 2760,
    2762, 2764, 2767, 2768, 2770, 2772, 2775, 2777, 2779, 2781, 2782, 2789,
    2790, 2795, 2798, 2801, 2803, 2805, 2806, 2808, 2810, 2812, 2815, 2945,
    2947, 2950, 2955, 2957, 2958, 2961, 2963, 2965, 2966, 2968, 2970, 2972,
    2975, 3002, 3017, 3019, 3021, 3022, 3032, 3034, 3040, 3044, 3050, 3052,
    3055, 3056, 3058, 3060, 3063, 3067, 3069, 3070, 6665, 6667, 6669, 6670,
    6673, 6675, 6677, 6678, 6680, 6682, 6684, 6687, 6689, 6693, 6705, 6707,
    6709, 6710, 6714, 6716, 6721, 6725, 6726, 6729, 6731, 6733, 6734, 6744,
    6746, 6748, 6752, 6754, 6756, 6759, 6764, 6768, 6770, 6772, 6775, 6777,
    6779, 6781, 6782, 6854, 6915, 6921, 6923, 6925, 6926, 6933, 6934, 6936,
    6938, 6940, 6943, 6945, 6947, 6949, 6950, 6953, 6955, 6957, 6958, 6963,
    6965, 6966, 6968, 6970, 6972, 6975, 6997, 7008, 7010, 7012, 7015, 7016,
    7018, 7020, 7023, 7026, 7028, 7033, 7035, 7037, 7038, 7040, 7104, 7106,
    7108, 7111, 7114, 7116, 7120, 7122, 7124, 7129, 7131, 7134,
)


def opening(seed):
    a = whole["complete"](6, seed)
    reference = routes["runs"]["window"](False)
    assert len(set(FRAME)) == len(FRAME) == 202 and SOURCE not in FRAME
    assert a.active[list(FRAME)].all()
    a.hand[list(FRAME)] = reference.hand[list(FRAME)]
    return a


def capture(a, reverse):
    bank = whole["Settlement"](a).advance(reverse=reverse)
    assert bank.settled
    starts = bytes(next(int(w) for w in bank.words(u)[:4] if w & 7 < 3) for u in FRAME)
    evidence = {str(u): bank.words(u)[:900].tobytes().hex() for u in routes["sites"](a)}
    return bank.fingerprint(), len(bank.tape), starts.hex(), evidence


def acquire():
    for seed in SEEDS:
        a = opening(seed)
        sample = capture(a, False)
        assert capture(a, True) == sample
        print(seed, sample[1], flush=True)
        yield seed, sample


def compare(raw):
    results = {}
    reference = routes["runs"]["window"](False)
    key = {"2": 1, "33": 0, "32": 2}
    for (seed, (digest, size, starts, words)), expected in zip(json.loads(raw), SEEDS, strict=True):
        assert seed == expected and len(bytes.fromhex(digest)) == 32
        assert 0 < size <= 1_000_000_000
        # The second lane can receive before making its first payment.
        assert [x & 7 for x in bytes.fromhex(starts)] == list(reference.hand[list(FRAME)])
        books = {int(u): bytes.fromhex(b) for u, b in words.items()}
        assert sorted(books) == routes["sites"](reference)
        assert all(len(b) == 900 for b in books.values())
        digits = [test["local"](books[u], c)
                  for u, c in zip(routes["PATH"], routes["CREDITS"], strict=True)]
        forecasts = [key[code] for code in digits]
        actual = next(x & 7 for x in books[SOURCE] if x & 7 < 3)
        assert forecasts == [actual] * 6
        results[seed] = digits[0], actual
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--read"]):
        raise SystemExit("Use assertions and --read, no arguments to replay or --record once.")
    if "--read" not in sys.argv:
        raw = json.dumps(list(acquire()), separators=(",", ":")).encode()
        if "--record" in sys.argv:
            with ARCHIVE.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(ARCHIVE.read_bytes()) == raw
    raw = gzip.decompress(ARCHIVE.read_bytes())
    print(sha256(raw).hexdigest(), compare(raw))
