"""Three sets of incoming words on one Hinge sphere. All tests use integer arithmetic."""
from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from . import law
from .analysis import hops, targets
from .screen import Screen


def rotation(s):
    """Lift the level-0 face (0,1,2) cycle by walking oriented sides."""
    home = np.full(s.n_homes, -1)
    shift = np.zeros(s.n_homes, dtype=int)
    home[0] = 4**(s.level - 1)
    stack = [0]
    while stack:
        i = stack.pop()
        for k in range(3):
            r = (k + shift[i]) % 3
            j, g = s.across[i, k], s.across[home[i], r]
            turn = (s.back[home[i], r] - s.back[i, k]) % 3
            if home[j] < 0:
                home[j], shift[j] = g, turn
                stack.append(j)
            assert (home[j], shift[j]) == (g, turn)
    assert np.all(home >= 0) and np.array_equal(home[home[home]], np.arange(len(home)))
    lane = (np.arange(3) + shift[:, None]) % 3
    corners = s.homes[home[:, None], lane]
    for i in range(3):
        assert np.all(corners[s.homes == i] == (i+1) % 3)
    perm = 3*home[:, None] + lane
    p = perm.ravel()
    assert np.array_equal(p[p[p]], np.arange(p.size))
    return home, perm



def launch(s, perm, seed, rule, region):
    """The product over a rotation orbit preserves all corner votes."""
    goal = targets(s, rule)
    raw = law.settle(s, law.opening(s, seed), goal)[0]
    second = raw.ravel()[perm]
    ref = raw * second * second.ravel()[perm]
    assert np.array_equal(ref.ravel()[perm], ref)
    assert np.array_equal(ref, -ref[s.across, s.back])
    assert np.array_equal(law.votes(s, ref), goal)
    opening = ref.copy()
    a, other = [(0, 1024), (512, 2304)][region]
    b = int(np.flatnonzero(s.across[a] == other)[0])
    opening[a, b] *= -1
    opening[other, s.back[a, b]] *= -1
    final, (h, _), counts = law.settle_one_by_one(s, opening, goal)
    assert len(h) == 1 and np.array_equal(final, ref)
    assert np.array_equal(np.flatnonzero(counts != 3), [a, other])
    return opening, final, counts


def power(x):
    return sum(v*v for v in x)


def at_least(x, y, sign, threshold):
    """Compare a signed cosine with threshold/1000, without rounding."""
    z = sign * sum(a*b for a,b in zip(x, y))
    return z > 0 and 1000000*z*z >= threshold**2 * power(x) * power(y)

def observe(s, perm, seed, rule, region=0, steps=256):
    opening, signs, counts = launch(s, perm, seed, rule, region)
    ids = np.flatnonzero(hops(s, [0, 1024]) <= 4)
    p = perm.ravel()
    a = 3*ids[:, None] + np.arange(3)
    indices = np.stack([a, p[a], p[p[a]]]).reshape(3, -1)
    assert np.unique(indices).size == 3*34*3
    endpoints = indices[:, [0, 3*int(np.where(ids == 1024)[0][0])]] // 3
    assert [set(row) for row in endpoints] == [{0, 1024}, {256, 5120}, {512, 2304}]
    words = law.start(s, counts.astype(object))
    labels = []
    signals = []
    raw = sha256()
    floor = 1000000
    for tick in range(1, steps+1):
        words = law.step(s, signs, words)
        assert type(words[0, 0]) is int
        packets = words.ravel()[indices]
        raw.update((",".join(map(str, packets.ravel()))+"\n").encode())
        distance = [power(packets[i-1]-packets[i-2]) for i in range(3)]
        assert distance.count(min(distance)) == 1
        labels.append(distance.index(min(distance)))
        # Score after classification. Region 0 is A, position 1 launches in C.
        x, y, z = np.roll(packets, region, axis=0)
        signal = 2*x-y-z
        signals.append(signal)
        floor = min(floor, power(signal)*1000000 // (24 * 9**tick))
    if rule == "hinge":
        assert set(labels) == {2*region}
        assert floor >= 130000
        for lag, sign, limit in [(16, -1, 967), (32, 1, 946)]:
            for k in range(127, steps-lag):
                assert at_least(signals[k], signals[k+lag], sign, limit)
    return dict(rule=rule, seed=seed, source="AC"[region], steps=steps,
                opening_sha256=sha256(opening.tobytes()).hexdigest(),
                packets_sha256=raw.hexdigest(), minimum_millionths=floor,
                labels=[labels.count(i) for i in range(3)],
                late=[labels[127:].count(i) for i in range(3)])


def replay():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    s = Screen(5)
    _, perm = rotation(s)
    for rule in ("hinge", "flat"):
        for seed in (321, 881, 2):
            yield observe(s, perm, seed, rule)
    yield observe(s, perm, 321, "hinge", region=1)


if __name__ == "__main__":
    receipt = Path(__file__).parent / "records/three_regions.json"
    results = []
    for row in replay():
        results.append(row)
        print(row, flush=True)
    if sys.argv[1:] == ["--write"]:
        receipt.write_text(json.dumps(results, indent=2)+"\n")
    assert json.loads(receipt.read_text()) == results
