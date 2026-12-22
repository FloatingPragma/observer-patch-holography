"""Acquire two sector-blind orbital spectra on uniformly released twelve-port cells."""

import argparse
from functools import cache
import gzip
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law


HERE = Path(__file__).resolve().parent
EDGES = tuple(sorted(law.LABELLING))
STARTS = 2**17
CALIBRATION = 2**14
SEEDS = (440871, 440872)
ARMS = ("native", "quarter_exchange", "sector_loss", "equalized_reader")
WEIGHT = np.array([w.bit_count() for w in range(4096)])
TAG = np.array([w.bit_length() - 1 if w.bit_count() == 1 else -1 for w in range(4096)])


def matching(ports):
    if not ports:
        return ()
    a = min(ports)
    for x, b in EDGES:
        if x == a and b in ports:
            rest = matching(ports - {a, b})
            if rest is not None:
                return ((a, b),) + rest
    return None


MATCH = matching(set(range(12)))


@cache
def spectrum(edge):
    """Pump and measurement use the same orbital coordinates on both triplets."""
    k0, k1 = law.seam_kraus(edge, np.sqrt(2.0))
    idle = sum(law.seam_kraus(edge, 0.0))
    u, v = k0[:3, :3].real, k1[3:, 3:].real
    assert np.allclose(idle, np.eye(6), atol=2e-14, rtol=0)
    for op in (k0, k1):
        assert np.allclose(op[:3, 3:], 0, atol=2e-14, rtol=0)
        assert np.allclose(op[3:, :3], 0, atol=2e-14, rtol=0)
        assert np.max(abs(op.imag)) < 2e-14
    cosines = []
    for n in (1, 2, 3):
        first = np.linalg.matrix_power(u, n)
        second = np.linalg.matrix_power(v, n)
        rel = first.T @ second
        cosines.append(float((np.trace(rel) - 1) / 2))
    c = cosines[-1]
    assert -1 < c < 0
    # Eigenvector sign is arbitrary. Fix its sign and a transverse direction.
    axis = np.array(
        [rel[2, 1] - rel[1, 2], rel[0, 2] - rel[2, 0], rel[1, 0] - rel[0, 1]]
    )
    axis /= np.linalg.norm(axis)
    axis *= np.sign(axis[np.argmax(abs(axis))])
    ref = np.eye(3)[np.argmin(abs(axis))]
    perp = np.cross(axis, ref)
    perp /= np.linalg.norm(perp)
    initial = np.sqrt(-c / (1 - c)) * axis + np.sqrt(1 / (1 - c)) * perp
    zero, one = first @ initial, second @ initial
    assert abs(zero @ one) < 2e-13
    tilted = np.cos(np.pi / 60) * one + np.sin(np.pi / 60) * zero

    def prob(meter, ray):
        return float(np.clip(abs(meter @ ray) ** 2, 0.0, 1.0))

    return {
        "cosines": cosines,
        "initial": initial.tolist(),
        "analyzer": one.tolist(),
        "native": [prob(one, zero), prob(one, one)],
        "tilted": [prob(tilted, zero), prob(tilted, one)],
        "equalized_reader": [prob(one, zero), prob(one, zero)],
    }


def calibration(rng, spec):
    return {
        arm: [int(rng.binomial(CALIBRATION, p)) for p in spec[arm]]
        for arm in ("native", "tilted", "equalized_reader")
    }


def masks(rng):
    signs = rng.binomial(16, 0.5, size=(len(MATCH), STARTS))
    known = np.zeros(STARTS, dtype=np.int32)
    for (a, b), count in zip(MATCH, signs, strict=True):
        known |= (count >= 3).astype(np.int32) * ((1 << a) + (1 << b))
    return known, np.bincount(signs.ravel(), minlength=17).tolist()


def receiver(rng, words, known, reverse, arm):
    out = np.zeros(STARTS, dtype=np.int32)
    for a, b in MATCH:
        response = spectrum((b, a) if reverse else (a, b))[arm]
        for port in (a, b):
            sector = (words >> port) & 1
            probs = np.where(sector, response[1], response[0])
            out |= (rng.random(STARTS) < probs).astype(np.int32) << port
    return out & known


def flight(rng, initial, duration):
    exchanged, lost = initial.copy(), initial.copy()
    pair = np.array(EDGES, dtype=np.int32)
    for _ in range(duration):
        a, b = pair[rng.integers(len(EDGES), size=STARTS)].T
        both = (1 << a) | (1 << b)
        different = ((exchanged >> a) ^ (exchanged >> b)) & 1
        exchanged ^= both * (different & (rng.random(STARTS) < 0.25))
        mixed = ((lost >> a) ^ (lost >> b)) & 1
        lost &= ~(both * mixed)
    return {
        "native": initial,
        "quarter_exchange": exchanged,
        "sector_loss": lost,
        "equalized_reader": initial,
    }


def counts(a, b, size_a, size_b):
    return (
        np.bincount(a * size_b + b, minlength=size_a * size_b)
        .reshape(size_a, size_b)
        .tolist()
    )


def acquisition(rng, stop):
    initial = rng.integers(4096, size=STARTS, dtype=np.int32)
    stocks = flight(rng, initial, stop)
    ka, ha = masks(rng)
    kb, hb = masks(rng)
    accepted = (ka == 4095) & (kb == 4095)
    both_known = ka & kb
    single = WEIGHT[initial] == 1
    table = {}
    for name, word in stocks.items():
        instrument = "equalized_reader" if name == "equalized_reader" else "native"
        x, y = (
            receiver(rng, word, ka, False, instrument),
            receiver(rng, word, kb, True, instrument),
        )
        missing = ~accepted
        # Twelve ports then blank, unresolved, and multiple or discordant returns.
        code = np.where(
            (x == y) & (TAG[x] >= 0), TAG[x], np.where((x == 0) & (y == 0), 12, 14)
        )
        code[missing] = 13
        table[name] = {
            "weight_transition": counts(WEIGHT[initial], WEIGHT[word], 13, 13),
            "joint_panel_weight": counts(
                WEIGHT[x[accepted]], WEIGHT[y[accepted]], 13, 13
            ),
            "single_before_after": counts(
                TAG[initial[single]],
                np.where(TAG[word[single]] >= 0, TAG[word[single]], 12),
                12,
                13,
            ),
            "single_observer_verdict": counts(
                TAG[initial[single]], code[single], 12, 15
            ),
            "local_disagreements_on_jointly_read_sites": int(
                WEIGHT[(x ^ y) & both_known].sum()
            ),
            "one_sided_and_partial_records": counts(
                WEIGHT[ka] // 2, WEIGHT[kb] // 2, 7, 7
            ),
        }
    return {
        "all_original_words": np.bincount(initial, minlength=4096).tolist(),
        "active_sign_histograms": [ha, hb],
        "arms": table,
    }


def acquire():
    oriented = [(i, j) for a, b in EDGES for i, j in ((a, b), (b, a))]
    labs = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        labs.append(
            {
                "seed": seed,
                "calibration": [calibration(rng, spectrum(e)) for e in oriented],
                "stops": {str(n): acquisition(rng, n) for n in (0, 12, 150)},
            }
        )
    return {
        "shots": STARTS,
        "calibration_shots": CALIBRATION,
        "edges": oriented,
        "matching": MATCH,
        "coordinates": law.port_vectors()[0].tolist(),
        "spectra": [spectrum(e) for e in oriented],
        "labs": labs,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()

    # Numerical interchange rounds only floating calibration values; counts remain integers.
    def rounded(x):
        if isinstance(x, float):
            return round(x, 12)
        if isinstance(x, dict):
            return {k: rounded(v) for k, v in x.items()}
        if isinstance(x, (tuple, list)):
            return [rounded(v) for v in x]
        return x

    data = (
        json.dumps(rounded(acquire()), sort_keys=True, separators=(",", ":")) + "\n"
    ).encode()
    dest = HERE / "records.json.gz"
    if args.write:
        dest.write_bytes(gzip.compress(data, mtime=0))
    elif gzip.decompress(dest.read_bytes()) != data:
        raise SystemExit("Acquisition differs from the recorded counts")
    print(
        "Verified 60 orientations and two complete suites of independent released cells."
    )


if __name__ == "__main__":
    main()
