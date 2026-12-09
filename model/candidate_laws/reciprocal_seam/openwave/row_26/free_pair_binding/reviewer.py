"""Rebuild local operators on all 512 binary stock words before selecting two vacancies."""
from pathlib import Path
import json
import numpy as np
from scipy.linalg import eigh

HERE = Path(__file__).resolve().parent


def review():
    receipt = json.loads((HERE / "result.json").read_bytes())
    n = len(receipt["ring"])
    all_words = np.arange(1 << n)
    universe = np.eye(1 << n, dtype=int)
    twice = np.zeros_like(universe)
    for i in range(n):
        j = (i + 1) % n
        disagree = ((all_words >> i) ^ (all_words >> j)) & 1
        permuted = all_words ^ (disagree * ((1 << i) | (1 << j)))
        twice += np.diag(16 * disagree) + universe - universe[permuted]
    selected = [x for x in all_words.tolist() if x.bit_count() == 2]
    h = twice[np.ix_(selected, selected)] / 2
    pos = [tuple(i for i in range(n) if x & (1 << i)) for x in selected]
    d = np.array([min(b - a, n + a - b) for a, b in pos])
    frequencies, basis = eigh(h)
    assert sum((frequencies >= 16) & (frequencies <= 18)) == 9
    assert sum((frequencies >= 32) & (frequencies <= 36)) == 27
    p = abs(basis @ (np.exp(-1j * frequencies * np.pi/2) * basis[pos.index((0, 1))])) ** 2
    assert abs(sum(p[d == 1]) - receipt["first_half_transfer"]["native"]["adjacent"]) < 1e-11
    for name, contact, gain in [
        ("native", True, 0), ("native_plus_attractive", True, 1),
        ("native_plus_repulsive", True, -1), ("no_contact", False, 0),
        ("planted_attractive", False, 1), ("planted_repulsive", False, -1),
    ]:
        k = h - np.diag(gain / d) + (0 if contact else np.diag(17 * (d == 1)))
        energies, vectors = eigh(k)
        evolution = (vectors * np.exp(-1j * energies / 64)) @ vectors.T
        for r, expected in zip((1, 2, 3), receipt["signed_range_scores"][name]["first_pulse"]):
            arms = []
            for sign in (-1, 1):
                psi = (evolution[:, pos.index((0, r))] + sign * evolution[:, pos.index((0, r + 1))]) / np.sqrt(2)
                arms.append(d @ abs(psi)**2)
            assert abs((arms[0] - arms[1]) / (2 * np.sin(1/128)**2) - expected) < 2e-9
    print("PASS: full nine-site stock tensor, both spectral bands and all 18 finite pulse comparisons")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    review()
