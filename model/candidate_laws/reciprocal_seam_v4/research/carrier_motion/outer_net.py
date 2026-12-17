"""Remove the preset contact tree. Include unused and empty intervals."""

import json
from collections import Counter
from functools import cache
from itertools import combinations

import numpy as np

from .outer_echo import (
    EDGES,
    NAMES,
    OUTPUT,
    RAW,
    SIZE,
    dictionary,
    raw_counts,
    reject,
)
from .registration import HERE, digest

EXTRA = HERE / "outer_shortcut.json"
ALL = [*EDGES, "YT"]
SITES = {k: 1 << NAMES.index(k) for k in NAMES}
SUPPORT = [SITES[a] | SITES[b] for a, b in ALL]


@cache
def matchings():
    return [
        (sum(1 << i for i in sel), sum(SUPPORT[i] for i in sel), sel)
        for n in range(5)
        for sel in combinations(range(9), n)
        if len({s for i in sel for s in ALL[i]}) == 2 * n
    ]


@cache
def assignments(t=0, done=0):
    if t == 5:
        return 1
    return sum(assignments(t + 1, done | a) for a, _, _ in matchings() if not a & done)


def layer(t=1, seen=SITES["P"], done=0, visit=(0,) * 9):
    if t == 6:
        yield visit
        return
    # Any unused contact, including one with both ends already reachable.
    allowed = sum(
        1 << j for j, m in enumerate(SUPPORT) if seen & m and not done >> j & 1
    )
    for links, gain, subset in matchings():
        if links & ~allowed:
            continue
        code = list(visit)
        for j in subset:
            code[j] = t
        yield from layer(t + 1, seen | gain, done | links, tuple(code))


def silent(v):
    # Insert the remaining contact, if possible, at each earlier empty pair.
    missing = [i for i, t in enumerate(v) if t == 0]
    if len(missing) != 1:
        raise ValueError("More than one missing comparison")
    (i,) = missing
    mask = SUPPORT[i]
    seen = SITES["P"]
    slots = []
    for t in range(1, 6):
        now = sum(SUPPORT[j] for j, k in enumerate(v) if k == t)
        if not mask & (now | seen):
            slots.append(t)
        seen |= now
    return ALL[i], slots


def receive(lab, shortcut):
    arm, pulse, base = dictionary(lab["pilots"], lab["source"])
    shift = raw_counts(shortcut) - raw_counts(lab["pilots"]["Y"])
    # The missing edge has its own pilot. The prior T standard was
    # delivered on a different route, leaving different circulation.
    d = shift[5:][::-1]
    prev = shift[4:-1][::-1]
    add = np.stack([d - prev, prev])
    born = np.concatenate([np.zeros_like(add[:, :1]), add], axis=1)
    arms = np.concatenate([arm, born[:, None, :, :]], axis=1)
    return arms, pulse, base


def read(lab, shortcut, patterns):
    arms, pulse, base = receive(lab, shortcut)
    right = [(raw_counts(q["late"]) - base)[:SIZE] for q in lab["reports"]]
    keep = [[], []]
    least = [1, 1]
    for start in range(0, len(patterns), 1024):
        part = patterns[start : start + 1024]
        block = arms[:, :, :, :SIZE][:, np.arange(9)[None, :], np.array(part)]
        core = block.transpose(1, 3, 0, 2).reshape(len(part), SIZE, 18)
        for cut in (2, 3, 4):
            extra = np.broadcast_to(pulse[4 - cut, :SIZE], (len(part), SIZE))
            mats = np.concatenate((core, extra[:, :, None]), axis=2)
            for j, b in enumerate(right):
                # Signed changes are allowed on either orientation. Even
                # an arrival at both ends need not erase a comparison.
                ok, gaps = reject(mats, b, 110)
                least[j] = min(least[j], float(np.min(gaps[~ok])))
                keep[j].extend((part[i], cut) for i in np.flatnonzero(ok))
    ans = []
    for n, choices in enumerate(keep):
        if len(choices) != 1:
            raise ValueError(f"{len(choices)} possible visible records")
        ((v, t),) = choices
        extra, slots = silent(v)
        ans.append(
            {
                "visits": {k: h for k, h in zip(ALL, v, strict=True) if h},
                "source_cut": t,
                "least_rejected": least[n],
                "silent": extra,
                "possible": slots,
            }
        )
    return ans


def make():
    raw = json.loads(RAW.read_bytes())
    extra = json.loads(EXTRA.read_bytes())
    assert extra["receipt"] == digest(RAW) and extra["edge"] == ALL[-1]
    assert raw["manifest_sha256"] == extra["manifest_sha256"]
    patterns = list(layer())
    assert len(set(patterns)) == len(patterns)
    runs = {
        k: read(v, extra["held_after_transfer"][k], patterns)
        for k, v in raw["surveys"].items()
    }
    previous = json.loads(OUTPUT.read_bytes())
    for key, records in runs.items():
        for a, b in zip(records, previous["surveys"][key], strict=True):
            assert a["visits"] == b["visits"] and a["source_cut"] == b["source_cut"]
    return {
        "manifest_sha256": raw["manifest_sha256"],
        "input": digest(RAW),
        "extra": digest(EXTRA),
        "previous": digest(OUTPUT),
        "palettes": len(matchings()),
        "assignments": assignments(),
        "reachable": len(patterns),
        "by_size": dict(sorted(Counter(str(9 - r.count(0)) for r in patterns).items())),
        "surveys": runs,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
