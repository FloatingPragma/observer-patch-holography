"""Packet flux and the entropy of reversal counts on up to three cells.

Each preparation below executes the official settlement and eight exact
exchanges. The reader uses received words. The launch register and reversal
log are held back for validation.
"""

from collections import Counter
from fractions import Fraction
from math import log

import numpy as np

from . import law
from .reversal_readout import eligible_links, incident_counts
from .screen import Screen


def receipts(screen, opening, rounds=8):
    """Return delivered integer words only. Object integers avoid overflow."""
    signs, _, q = law.settle(screen, opening)
    words = law.start(screen, q).astype(object)
    pages = []
    for _ in range(rounds):
        words = law.step(screen, signs, words)
        pages.append(words)
    return np.asarray(pages)


def audit(screen, pages):
    """Recover launch power from outward deliveries, then audit every local flux.

    Index t-1 contains arrivals of exchange t. A side's outbound current is
    the value recorded by the facing receiver in its reciprocal slot.
    """
    incoming = np.asarray(pages, dtype=object) ** 2
    outgoing = incoming[:, screen.across, screen.back]
    if len(incoming) < 4 or not np.array_equal(
        outgoing[1:].sum(axis=2), 9 * incoming[:-1].sum(axis=2)
    ):
        raise ValueError("Failed local balance")
    flux = outgoing - incoming
    assert np.all(flux + flux[:, screen.across, screen.back] == 0)
    # E(t) plus the total net export through t, in units of 1/9^t.
    debt = np.zeros(screen.n_homes, dtype=object)
    launched = outgoing[0].sum(axis=1)
    for t, (received, current) in enumerate(zip(incoming, flux), start=1):
        debt = 9 * debt + current.sum(axis=1)
        if not np.array_equal(received.sum(axis=1) + debt, 9 ** (t - 1) * launched):
            raise ValueError("Failed integrated balance")
    assert np.all(launched % 9 == 0)
    energy = (launched // 9).astype(np.int64)
    d = incident_counts(np.asarray(pages[3, :, 0], dtype=np.int64), 4)
    if not np.array_equal(energy, 3 * (3 + d.astype(np.int64)) ** 2):
        raise ValueError("Fourth word disagrees with the outward meter")
    return energy, d


def openings():
    """One representative of every reversal mask on a common settled background."""
    s = Screen(0)
    base, _, _ = law.settle(s, law.opening(s, 321))
    links = [tuple(sorted(map(int, e))) for e in eligible_links(s)]
    slots = [(i, int(np.flatnonzero(s.across[i] == j)[0])) for i, j in links]
    for mask in range(1 << len(links)):
        selected = frozenset(e for r, e in enumerate(links) if mask & (1 << r))
        start = base.copy()
        for e, (h, k) in zip(links, slots):
            if e in selected:
                start[h, k] *= -1
                start[s.across[h, k], s.back[h, k]] *= -1
        yield s, selected, start


def panel():
    """x and z are outer preparation bits. y is the 0–1 bit."""
    for s, selected, opening in openings():
        pages = receipts(s, opening)
        power, d = audit(s, pages)
        x, y, z = [int(e in selected) for e in [(0, 2), (0, 1), (1, 3)]]
        assert (d[0], d[1]) == (x + y, y + z)
        assert np.array_equal(
            d, incident_counts(np.asarray(pages[7, :, 1], dtype=np.int64), 8)
        )
        yield selected, (x, y, z), power, d, pages.astype(np.int64)


def parity(selected):
    """Product of the four preparation signs on the path 4–2–0–1–3."""
    return (-1) ** sum(e in selected for e in [(2, 4), (0, 2), (0, 1), (1, 3)])


def cost_at_cell_zero(first, second, screen):
    """The first two local triplets suffice. Both outer senders must be identified."""
    (side,) = np.flatnonzero(screen.across[0] == 2)
    (other,) = np.flatnonzero(screen.across[0] == 1)
    return 4 - int(first[side] % 2 == first[other] % 2 == second[side] % 2 == 0)


def regional_cost(counts):
    """Three contiguous cells. Only their three decoded reversal counts enter."""
    u, v, w = (int(d) - 1 for d in counts)
    if max(abs(u), abs(v), abs(w)) > 1:
        raise ValueError("Expected zero, one or two reversals per cell")
    four_q = 3 * u * u + 4 * v * v + 3 * w * w - 4 * u * v - 4 * v * w + 2 * u * w
    boundary = (2 * u * u - 1) * (2 * w * w - 1)
    return Fraction(25 + 2 * four_q - boundary, 8)


def compare(data, region, tilt, sign):
    """Integer multiplicities on actual releases. No virtual packet paths."""
    ref, changed = Counter(), Counter()
    delta_e = delta_q = 0
    for selected, (x, y, z), power, d, _ in data:
        contrast = {
            "incident": (-1) ** (x + y),
            "outer": (-1) ** (x + z),
            "parity": parity(selected),
        }
        offset = sign * contrast[tilt]
        record = tuple(int(d[i]) for i in region)
        ref[record] += 8
        changed[record] += 8 + offset
        delta_e += offset * sum(int(power[i]) for i in region)
        delta_q += offset * sum(record)
    n = sum(ref.values())
    assert n == sum(changed.values())
    # K=-log2(reference); the measured bins have dyadic probabilities.
    k = {}
    for key, count in ref.items():
        bits = n.bit_length() - count.bit_length()
        assert count * 2**bits == n
        k[key] = bits
    diff = sum(k[a] * (changed[a] - ref[a]) for a in ref)
    ds = sum(
        ref[a] / n * log(ref[a] / n) - changed[a] / n * log(changed[a] / n) for a in ref
    )
    kl = sum(changed[a] / n * log(changed[a] / ref[a]) for a in ref)
    bound = sum((changed[a] - ref[a]) ** 2 / (ref[a] * n) for a in ref)
    assert abs(ds - (log(2) * diff / n - kl)) < 1e-14 and 0 <= kl <= bound
    return Fraction(delta_e, n), Fraction(delta_q, n), Fraction(diff, n), ds, kl


def main():
    data = list(panel())
    for tilt in ("incident", "outer", "parity"):
        for region in ([0], [1], [0, 1], [2, 0, 1]):
            for sign in (1, -1):
                e, q, k, ds, kl = compare(data, region, tilt, sign)
                print(
                    tilt, region, sign, "E", e, "q", q, "K(bits)", k, "dS", ds, "D", kl
                )


if __name__ == "__main__":
    main()
