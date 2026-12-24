"""Ordinary one-reversal signals and unprepared Hinge openings with one corrupted sum."""

from collections import Counter
from hashlib import sha256
import json
from random import Random

from .. import law
from ..run import targets
from ..screen import Screen
from .azimuth import bearing
from .field import unfold
from .front import prepare
from .interleave import clock
from .propagation import release
from .registration import LOCAL, steps, unseen
from .residue import MOD, candidates, forecast, gain_clock
from .rings import SITES
from .survey_panel import links, measured, samples

SEED = 14130228


def damage(w, rng):
    out = list(w)
    out[rng.randrange(len(out))] += rng.randint(1, MOD - 1)
    return out


def amplify(w, rng):
    gain = rng.randint(1, 500)
    return tuple(gain * x for x in w)


def prepared():
    s = Screen(5)
    patch = unfold(s, SITES[0], 42)
    sources = unseen(SITES, patch)
    tree = links(s, sources)
    opening, _, code, digest = prepare(s, patch, SEED)
    rng = Random(SEED + 1)
    c = Counter()
    for h in sources:
        book, _ = measured(s, opening, [h], tree, digest, stop=30)
        for home in SITES:
            words = book[:, home]
            d = bearing(words[1:28:2], LOCAL)
            x, y = patch[h][:2]
            u, v = patch[home][:2]
            actual = steps(((x - u) // 2, (y - v) // 2))
            c["eligible"] += int(3 <= actual <= 6)
            if d is None:
                continue
            c["read"] += 1
            n = steps(d)
            front = 10 + 2 * next(i for i, v in enumerate(samples(words)) if v)
            c["bearing"] += int(n == actual and front == 4 * n)
            # Window selection by the measured front. No positions enter either clock.
            z = tuple(map(int, words[::2].sum(axis=1)))
            start = z[:4]
            end = (front + 4) // 2
            late = z[end - 4 : end]
            c["full_refused"] += int(clock(start, late) is None)
            c["clean"] += int(gain_clock(start, late) == 2 * n - 2)
            c["late"] += int(
                gain_clock(amplify(start, rng), damage(amplify(late, rng), rng))
                == 2 * n - 2
            )
            c["wide_refused"] += int(gain_clock(start, late, shifts=44) is None)
            for k in range(1, len(z) - 3):
                guess = gain_clock(
                    amplify(start, rng), damage(amplify(z[k : k + 4], rng), rng)
                )
                c["windows"] += 1
                c["right"] += int(guess == k)
                c["wrong"] += int(guess is not None and guess != k)
                c["refused"] += int(guess is None)
    return dict(seed=SEED, frame=code, sha256=digest.hexdigest(), scores=dict(c))


def unprepared(level, rng):
    s = Screen(level)
    digest = sha256()
    out = [Counter(), Counter()]
    for seed in (SEED + 2, SEED + 3):
        opening = law.opening(s, seed)
        book = release(s, opening, targets(s, "hinge"), False, 43, digest)
        signs, _, counts = law.settle(s, opening)
        x = law.start(s, counts.astype(object))
        for row in book:
            x = law.step(s, signs, x)
            if (x != row).any():
                raise AssertionError("Replay mismatch")
        for words in book[::2].sum(axis=2).T:
            y = tuple(map(int, words))
            s0 = y[:4]
            c = out[y[0] % 2]
            c["homes"] += 1
            table = forecast(s0, 22)
            c["forecast"] += int(table[4:] == tuple(k % MOD for k in y[4:]))
            for k in range(1, 16):
                guesses = candidates(table, damage(y[k : k + 7], rng))
                c["windows"] += 1
                c["right"] += int(guesses == [k])
                c["wrong"] += int(k not in guesses)
                c["ties"] += int(len(guesses) > 1)
                if k >= 4:
                    c["disjoint_right"] += int(guesses == [k])
    return dict(
        level=level, sha256=digest.hexdigest(), even=dict(out[0]), odd=dict(out[1])
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    rng = Random(SEED + 4)
    return dict(
        prepared=prepared(),
        seeds=[SEED + 2, SEED + 3],
        ordinary=[unprepared(level, rng) for level in range(5)],
    )


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
