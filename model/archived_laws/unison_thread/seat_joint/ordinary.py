"""Terminal comparisons in the three existing ordinary L3 deliveries."""

from collections import Counter
import json

import numpy as np

from ..seat_stock import observed

check = observed.check
WORDS = {1: (0, 40, 10, 12, 28, 30), 3: (40, 80, 50, 52, 68, 70)}


def protected(lab, w):
    """Test geometry, then odd sums before either feeder exchange."""
    homes = np.arange(lab.shape[1])
    for t, visits in enumerate(lab):
        middle, last = visits[:, 1], visits[:, 2]
        take = (last > homes) & (last[last] == homes)
        terminal = last[middle] == homes
        left = homes[take & terminal & terminal[last]]
        right = last[left]
        u = w[t, :, 0] // 3 % 3
        v = w[t, :, 1] // 3 % 3
        sums = u + v[middle]
        keep = (sums[left] % 2 == 1) & (sums[left] == sums[right])
        for a in left[keep]:
            b = int(last[a])
            i, j = int(middle[a]), int(middle[b])
            check(len({a, b, i, j}) == 4, "overlap")
            yield t, int(a), b, i, j, int(sums[a])


def mark(load, partner, middle):
    """The detector at the feeder reads only its own end load and appointments."""
    return load == 1 and partner == middle


def side(lab, w, t, h, r, odd):
    end = int(w[t, r, 2]) // 3 % 3
    ballot = list(lab[0, r])
    slot = ballot.index(h) + 1
    quiet = all(w[t, k, 2] // 3 % 3 == 1 for k in ballot if k != h)
    future = t + 1 < len(lab)
    middle = int(lab[t + 1, r, 1]) if future else None
    answer = mark(end, h, middle) if future else None
    # Only now compare against the endpoint and signed central gain.
    code = int(w[t, h, 2])
    a, x = code // 27, code // 3 % 3
    check(a + end == odd, "wrong feeder sum")
    target = x - a == 2 - odd
    if slot == 2 and quiet and future:
        check(target == answer, "failed remote comparison")
    return [end, slot, quiet, middle, answer, target]


def count(sides):
    present = [s for s in sides if s[3] is not None]
    good = [s for s in present if s[1] == 2 and s[2]]
    return dict(
        endpoints=len(sides),
        no_next_write=len(sides) - len(present),
        middle_ballot=sum(s[1] == 2 for s in present),
        admitted=len(good),
        positive=sum(s[4] for s in good),
        missed_or_false=sum(s[4] != s[5] for s in good),
        frozen_errors=sum((s[0] == 1) != s[5] for s in good),
        unfiltered_errors=sum(s[4] != s[5] for s in present),
    )


def summary(rows):
    result = {}
    for odd, alphabet in WORDS.items():
        part = [x for x in rows if x[5] == odd]
        observed_words = Counter(x[6] for x in part)
        check(set(observed_words) <= set(alphabet), "word outside table")
        result[str(odd)] = dict(
            contacts=len(part),
            frequency=[observed_words[k] for k in alphabet],
            sides=count([s for x in part for s in x[-2:]]),
        )
    return result


def scan(key):
    data = observed.load(key)
    lab, w = data["lab"], data["words"]
    rows = []
    for t, a, b, i, j, odd in protected(lab, w):
        u = side(lab, w, t, a, i, odd)
        v = side(lab, w, t, b, j, odd)
        rows.append([t + 1, a, b, i, j, odd, int(w[t, a, 2]), u, v])
    return dict(writes=len(w), summary=summary(rows), events=rows)


def report():
    runs = {key: scan(key) for key in observed.PINS}
    rows = [x for data in runs.values() for x in data["events"]]
    return dict(
        words={str(k): list(v) for k, v in WORDS.items()},
        columns=[
            "write",
            "lower",
            "upper",
            "lower_feeder",
            "upper_feeder",
            "sum",
            "word_at_lower",
            "lower_readout",
            "upper_readout",
        ],
        readout_columns=[
            "feeder_end",
            "endpoint_ballot_position",
            "other_two_single",
            "next_middle_partner",
            "local_mark",
            "endpoint_transfer",
        ],
        pooled=summary(rows),
        runs=runs,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
