"""Quiet reply clocks at all positive waits on the three ordinary L3 histories.

Use the late launch rule of PLAN.md and reset/read rule of RELAY_PLAN.md.
Keep every directly traceable B-to-M emission, regardless of a later display.
No hand outcomes enter either scan. A duration s-r counts M's free turns
from the reset at the end of r through the hand crossing on s.
"""

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import combinations
import json

import numpy as np

from .. import law
from . import packet

FIRST, EARLY = 22, 75
FIELDS = ("A", "M", "B", "q", "t", "d", "r", "s")


def forward(words, peers, offers, edges):
    """Walk from the sender to the first uninterrupted return transfer."""
    total, n = words.shape[:2]
    trigger = law.trigger(words)
    c = words.transpose(1, 0, 2).reshape(n, -1).astype(int)
    links = peers.transpose(1, 0, 2).reshape(n, -1)
    before = c // 27
    other = c // 9 % 3
    changed = before != c // 3 % 3

    def at(h, j, label):
        start = 3 * (label - 1)
        return start + links[h, start : start + 3].tolist().index(j)

    def follow(h, load, start, stop):
        for k in range(start, stop):
            if before[h, k] != load:
                raise ValueError("lost incoming load")
            if other[h, k] != 1:
                return None  # like encounter or cancellation
            if changed[h, k]:
                return k
        return None

    found = []
    counts = Counter()
    for t in range(FIRST, total):
        d = t + 1
        candidates = np.flatnonzero(before[:, 3 * t] != 1)
        counts["candidates"] += len(candidates)
        for a in candidates.tolist():
            load = int(before[a, 3 * t])
            k = follow(a, load, 3 * t, 3 * d)
            if k is None:
                continue
            counts["launch"] += 1
            m = int(links[a, k])
            j = follow(m, load, at(m, a, d) + 1, 3 * min(d + 1, total))
            if j is None:
                continue
            b = int(links[m, j])
            if b == a or edges[a, b] >= 0:
                continue
            r = 1 + j // 3
            counts["received"] += 1
            # Allow all waits. An earlier departure, like encounter or
            # cancellation at B terminates the trace even if a load returns.
            back = follow(b, load, at(b, m, r) + 1, 3 * total)
            if back is None or links[b, back] != m:
                continue
            s = 1 + back // 3
            cross = at(m, b, s)
            if s <= r or not changed[m, cross] or before[m, cross] != 1:
                raise ValueError("wrong transfer")
            if offers[s - 1, edges[m, b]] != ((m < b) == (load == 2)):
                raise ValueError("offer disagrees with crossing")
            counts["emitted"] += 1
            if not trigger[r - 1, m]:
                continue
            counts["reset"] += 1
            if changed[m, 3 * r : cross].any():
                continue
            counts["quiet"] += 1
            if not trigger[s - 1, b] or changed[b, back + 1 : 3 * s].any():
                continue
            counts["read"] += 1
            found.append((a, m, b, load - 1, t, d, r, s))
    if len(set(found)) != len(found):
        raise ValueError("duplicate forward event")
    return set(found), dict(counts)


def backward(words, peers, edges):
    """Independently start at each possible B read and use literal contact words."""
    n = len(edges)
    c = words.transpose(1, 0, 2).reshape(n, -1)
    links = peers.transpose(1, 0, 2).reshape(n, -1)

    def opposite(h, k):
        j = int(links[h, k])
        left = k - k % 3
        (slot,) = np.flatnonzero(links[j, left : left + 3] == h)
        return j, left + int(slot)

    found = []
    # In their own records isolated vacancies and doubles stay on 10/70,
    # enter a single on 28/52 and leave for a single on 12/68.
    for q, stay, take, give in ((-1, 10, 28, 12), (1, 70, 52, 68)):
        for b, back in np.argwhere(c == give).tolist():
            s = back // 3 + 1
            if s < FIRST + 2 or np.any(c[b, back + 1 : 3 * s] // 3 % 3 != 1):
                continue
            m, cross = opposite(b, back)
            first = back - 1
            while first >= 0 and c[b, first] == stay:
                first -= 1
            if first < 0 or c[b, first] != take or links[b, first] != m:
                continue
            r = 1 + first // 3
            # M gave the load to B at r, hence a change within r is certain.
            # Ending r single supplies the reset even for a net-zero write.
            if r >= s or np.any(c[m, 3 * r - 1 : cross] // 3 % 3 != 1):
                continue
            _, j = opposite(b, first)
            prior = j - 1
            while prior >= 0 and c[m, prior] == stay:
                prior -= 1
            if prior < 0 or c[m, prior] != take:
                continue
            a, depart = opposite(m, prior)
            d = 1 + depart // 3
            if d <= FIRST or r > d + 1 or a == b or edges[a, b] >= 0:
                continue
            if np.any(c[a, 3 * (d - 1) : depart] != stay):
                continue
            found.append((a, m, b, q, d - 1, d, r, s))
    if len(set(found)) != len(found):
        raise ValueError("duplicate reverse event")
    return set(found)


def checked(key):
    words, peers, offers, edges = packet.read(key)
    found, counts = forward(words, peers, offers, edges)
    reverse = backward(words, peers, edges)
    if reverse != found:
        raise ValueError("inconsistent event sets", sorted(reverse ^ found)[:5])
    resets = {(row[1], row[6]) for row in found}
    answers = {(row[2], row[7]) for row in found}
    if len(resets | answers) != 2 * len(found):
        raise ValueError("reused detector event")
    return found, counts


def events(key):
    """Return a checked set of (A, M, B, q, t, d, r, s) tuples for one L3 key."""
    return checked(key)[0]


def duration(row):
    return row[7] - row[6]


def summarize(rows, labels):
    # One row can be paired with several others. Count each measured answer
    # once, even when describing all pairs of different wait lengths.
    links = defaultdict(list)
    for row in sorted(rows, key=lambda x: (x[7], x)):
        links[row[1:3]].append(row)
    pairs = [
        (u, v)
        for group in links.values()
        for u, v in combinations(group, 2)
        if duration(u) != duration(v)
    ]
    matched = [(u, v) for u, v in pairs if u[:4] == v[:4]]
    opposite = [
        (u, v)
        for u, v in pairs
        if {labels.get(u[4]), labels.get(v[4])} == {"low", "high"}
    ]
    return dict(
        reads=len(rows),
        durations=dict(sorted(Counter(map(duration, rows)).items())),
        oriented_links=len(links),
        links_with_different_durations=len({u[1:3] for u, _ in pairs}),
        distinct_answers_in_pairs=len({row for pair in pairs for row in pair}),
        pairs=len(pairs),
        same_sign_and_sender=len(matched),
        opposite_groups=len(opposite),
        matched_opposite_groups=[pair for pair in opposite if pair in matched],
    )


def report():
    groups = json.loads((packet.archive.HERE / "late.json").read_bytes())["starts"]
    starts = {}
    for key in packet.keys():
        rows, counts = checked(key)
        labels = {t: k for k in ("low", "high") for t in groups[key][k]["labels"]}
        early = {row for row in rows if row[7] <= EARLY}
        raw = json.dumps(sorted(rows), separators=(",", ":")).encode()
        starts[key] = dict(
            sorted_events_sha256=sha256(raw).hexdigest(),
            stages=counts,
            all=summarize(rows, labels),
            early=summarize(early, labels),
        )
    return dict(
        packets=packet.archive.digest(packet.VIEW / "hashes.json"),
        fields=FIELDS,
        first_close=FIRST,
        early_last_answer=EARLY,
        starts=starts,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
