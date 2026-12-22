"""Use first arrivals and remote second arrivals to predict the inward response."""

import gzip
from hashlib import sha256
import json

import numpy as np
from scipy.stats import beta

from . import run

SHA = "3a2ee36f73081b32c6da05141e0c6c8d8787aaebdc65845888fb4a8a35e0c1ac"
TAIL = 0.01 / 2000
ADJ = np.asarray(run.run.layout()[0])
PRICES = np.arange(33)
RATES = np.exp((np.sqrt(5) - 3) / 32 - PRICES / 64)


def records():
    raw = gzip.decompress(run.ARCHIVE.read_bytes())
    if sha256(raw).hexdigest() != SHA:
        raise ValueError("Check replay")
    return json.loads(raw)


def bounds(hits, n=run.SHOTS, tail=TAIL):
    k = np.asarray(hits)
    if np.any((k < 0) | (k > n)):
        raise ValueError("Bad counts")
    lo = np.where(k, beta.ppf(tail, k, n - k + 1), 0)
    hi = np.where(k < n, beta.isf(tail, k + 1, n - k), 1)
    return lo, hi


def distance(site):
    dist = np.full(20, 20)
    dist[site] = 0
    for _ in range(5):
        dist = np.minimum(dist, 1 + dist[ADJ].min(axis=1))
    return dist


def fit(first, second):
    """First index is the receiving home. Use no clocks, source or budget."""
    low, high = bounds(first)
    p = RATES[:, None]
    m = PRICES[None, :] / 64
    k = p**4 * m**2 / 120
    second_prob = k * (2 - (p * m) ** 2) ** 2
    if not first.any():
        # At most six directions touch a single source. At least one
        # unaffected direction would exclude each nonzero price of the packet.
        if k[-1, 1] <= high.max():
            raise ValueError("Unresolved blank")
        return [(None, None, None, 0)]
    initial = []
    for site in [None, *range(20)]:
        for deposit in ([0] if site is None else range(1, 33)):
            r = np.exp(-deposit / 64)
            factors = np.ones_like(first, float)
            if site is not None:
                factors[site] = 2 * r / (1 + r)
                factors[ADJ == site] = 2 * r**4 / (1 + r)
            lo = (low / factors).max()
            hi = (high / factors).min()
            initial.extend(
                (site, deposit, int(i), int(w))
                for i, w in np.argwhere((k >= lo) & (k <= hi))
            )
    sites = {item[0] for item in initial}
    if len(sites) != 1:
        raise ValueError(f"Unresolved source locations {sites}")
    site = sites.pop()
    far = np.ones_like(first, bool)
    if site is not None:
        outside = distance(site) >= 2
        far = outside[:, None] & outside[ADJ]
    a, b = bounds(second[far].sum())
    return [item for item in initial if a <= far.sum() * second_prob[item[2:]] <= b]


def forecast(site, deposit, label, w):
    """Predict per-direction probabilities up to and including first arrival."""
    p = RATES[label]
    r = np.exp(-deposit / 64)
    m = w / 64
    k = p**4 * m**2 / 120
    dist = distance(site)
    # First contact amplitude relative to an ordinary contact, after
    # factoring out the change of conductance on the source contact itself.
    change = r**1.5 - 1
    for depth in range(1, 5):
        nearer = dist[:, None] == depth
        inward = nearer & (dist[ADJ] == depth + 1)
        outward = (dist[:, None] == depth + 1) & (dist[ADJ] == depth)
        parents = np.sum(dist[ADJ[dist == depth]] == depth - 1, axis=1)
        if len(set(parents)) != 1:
            raise ValueError("Unequal numbers of paths")
        change *= parents[0] * p**2 / 3 * (2 * r / (1 + r) if depth == 1 else 1)
        # Use the homogeneous amplitude for all earlier stops.
        u, v = 0.0, 1.0
        for n in range(1, depth + 2):
            yield depth, n, inward, outward, k * v**2, k * (
                v + (change if n == depth + 1 else 0)
            ) ** 2
            u, v = v, (2 - (p * m) ** 2) * v - u


def review(slots):
    data = np.asarray(slots, dtype=np.int64)
    if (
        data.shape != (20, 5, 5)
        or np.any(data < 0)
        or not np.all(data.sum(axis=(0, 2)) == run.SHOTS)
    ):
        raise ValueError("Incomplete detectors")
    arrivals = data.transpose(1, 0, 2)[:, :, :3]
    choices = fit(*arrivals[:2])
    if len(choices) != 1:
        raise ValueError(f"Tied {choices}")
    setting = choices[0]
    if setting[0] is None:
        return setting, []
    results = []
    for d, n, inward, outward, a, b in forecast(*setting):
        counts = [arrivals[n - 1][mask].sum() for mask in (inward, outward)]
        lo, hi = bounds(counts)
        predicted = inward.sum() * np.array([a, b])
        hits = (lo <= predicted) & (predicted <= hi)
        results.append((d, n, counts, hits, lo[0] > hi[1], lo[1] > hi[0]))
    return setting, results


def remote_scale(slots):
    """Invert only the first two inward excesses and the first remote yield.

    Find the site from three incoming excesses at the first stop.
    No payment grid or local ready rate enters the calculation.
    """
    hits = np.asarray(slots).transpose(1, 0, 2)[:, :, :3]
    low, high = bounds(hits[0])
    arriving = np.zeros((20, 20))
    homes = np.arange(20)[:, None]
    arriving[homes, ADJ] = high
    sites = np.flatnonzero((low > arriving.T[homes, ADJ]).all(axis=1))
    if len(sites) != 1:
        raise ValueError("Unresolved direction")
    site = int(sites[0])
    d = distance(site)
    remote = (d[:, None] > 0) & (d[ADJ] > 0)
    k = np.array(bounds(hits[0][remote].sum())) / remote.sum()
    excess = []
    for level in (1, 2):
        nearer = (d[:, None] == level) & (d[ADJ] == level + 1)
        farther = (d[:, None] == level + 1) & (d[ADJ] == level)
        lo, hi = bounds([hits[level][mask].sum() for mask in (nearer, farther)])
        excess.append(
            (np.sqrt([lo[0], hi[0]]) - np.sqrt([hi[1], lo[1]])) / np.sqrt(nearer.sum())
        )
    if min(values[0] for values in excess) <= 0:
        raise ValueError("Unresolved inward difference")
    p2 = 3 * excess[1] / excess[0][::-1]
    return site, np.sqrt(p2), 64 * np.sqrt(120 * k) / p2[::-1]


def origin_record(slots, site):
    """Upper bound on a complete origin reading mixed into the launch.

    Only the first odd fraction and the first two remote contact fractions
    enter this test. A source location specifies which contacts to omit.
    """
    ordinary = np.ones(20, bool)
    if site is not None:
        ordinary = distance(site) >= 2
    links = ordinary[:, None] & ordinary[ADJ]
    data = np.asarray(slots).transpose(1, 0, 2)
    counts = [row[:, :3][links].sum() for row in data[:2]]
    counts.append(data[0, ordinary, 4].sum())
    lo, hi = bounds(counts)
    if lo[0] <= 0:
        raise ValueError("No reference arrivals")
    residual = (
        np.array([lo[1] / hi[0], hi[1] / lo[0]])
        - 80 * np.array([hi[2], lo[2]]) / ordinary.sum()
    )
    return residual, 1.5 * residual[1]


def check_clocks(setting, faces):
    from .clocks import REPEATS

    totals = []
    for book in faces:
        words = [bytes.fromhex(w) for w in book.values()]
        if len(words) != 3 or any(len(w) * 8 != REPEATS for w in words):
            raise ValueError("Incomplete face survey")
        totals.append(sum(int.from_bytes(w, "big").bit_count() for w in words))
    if len(totals) != 20:
        raise ValueError("Incomplete survey")
    site, deposit, label, _ = setting
    lo, hi = bounds(totals, 3 * REPEATS, 0.01 / 240)
    if label is None:
        return None
    p = RATES[label]
    profile = np.full(20, p)
    if site is not None:
        profile[site] *= np.exp(-deposit / 64)
    fit = np.count_nonzero((lo <= profile) & (profile <= hi))
    flat = np.count_nonzero((lo <= p) & (p <= hi))
    slower = [i for i in range(20) if hi[i] < np.delete(lo, i).min()]
    return fit, flat, slower


def surveys():
    from .clocks import ARCHIVE

    raw = gzip.decompress(ARCHIVE.read_bytes())
    if (
        sha256(raw).hexdigest()
        != "616f9ee47d57c08ff3d5ec58cf4966589a22dd50d7d5df0c690d0c8904fd7a0b"
    ):
        raise ValueError("Check clock replay")
    return json.loads(raw)


if __name__ == "__main__":
    for panel, survey in zip(records(), surveys(), strict=True):
        books = panel["books"]
        slots = [b["slots"] for b in books]
        setting, checks = review(slots)
        print(setting, len(checks), sum(int(pair[3].sum()) for pair in checks))
        if checks:
            print("remote", remote_scale(slots))
        if setting[-1]:
            print("origin", origin_record(slots, setting[0]))
        print("clocks", check_clocks(setting, [b["faces"] for b in survey["books"]]))
        for d, n, counts, _, plus, minus in checks:
            if plus or minus or n == d + 1:
                print(d, n, counts, plus, minus)
