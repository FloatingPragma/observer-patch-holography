"""Settle a screen with the law's own repair and record the packet wave in exact integers.

    python -m model.candidate_laws.hinge.run LEVEL --rule hinge --seed 321 --rounds 256 --out runs

Nothing in this file is approximated or done in bulk. The repair visits one
corner at a time (`law.settle_one_by_one`). The wave is computed one home at
a time (`law.step_one_by_one`) in Python integers, which have no size limit.
No floating-point number enters a record. Two exact identities are checked
while the run goes: lane parity at every even round and the sum of squares
of all words, which grows by exactly nine a round.

One folder per level, rule and seed:

    screen.npz      homes (three corners each), across, back, points (points serve pictures only)
    opening.npy     the drawn sign at every (home, side number)
    signs.npy       the settled signs
    reversed.npy    the reversed sides as (home, side number), in the order they were written
    deposits.npy    sign writes at every home, 3 + reversals at that home
    observers.npy   the homes whose every receipt is kept
    words.bin       every receipt of those homes, as integers (read with records.read_words)
    words.json      layout of words.bin: rounds, bytes per integer in each round, offsets
    summary.json    counts and the exact checks made during the run
    manifest.json   size and SHA-256 of every file

`--rule hinge` asks every corner vote to be +1, the 20-home rule read
literally. `--rule flat` asks -1 at six-home corners and +1 at the twelve
five-home corners. The law as tested on 20 homes does not choose between them.

Not part of these runs: the instrument that delivers every sign and digit as
a record into both homes' books on the 20-home reference, and the signed
check. The files hold the signs and integers those records carry.
"""

import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np

from . import law
from .screen import Screen

def targets(screen, rule):
    t = np.ones(screen.n_corners, dtype=np.int8)
    if rule == "flat":
        t[screen.ring_size == 6] = -1
    else:
        assert rule == "hinge"
    return t


def observers(screen, count, seed):
    """The fifteen homes at corners 0, 1 and 2, then homes drawn by the seed.

    The draws do not depend on the count for counts up to 128, so a shorter
    list is the beginning of a longer one.
    """
    fixed = np.nonzero(np.isin(screen.homes, (0, 1, 2)).any(axis=1))[0]
    draw = law.splitmix(seed ^ 0x0B5E, max(512, 4 * count)) % np.uint64(screen.n_homes)
    _, first = np.unique(draw, return_index=True)
    drawn = draw[np.sort(first)].astype(np.int64)
    drawn = drawn[~np.isin(drawn, fixed)]
    return np.concatenate([fixed, drawn])[: min(count, screen.n_homes)]


def run(level, seed, rule, out, rounds, n_observers=128, check_every=None, progress=0):
    clock = time.time()
    screen = Screen(level)
    folder = Path(out) / f"level-{level:02d}" / f"{rule}-{seed}"
    folder.mkdir(parents=True, exist_ok=True)
    first = law.opening(screen, seed)
    target = targets(screen, rule)
    wrong_before = int(np.count_nonzero(law.votes(screen, first) != target))
    signs, (h, k), deposits = law.settle_one_by_one(screen, first, target)
    _, order = law.tree(screen)
    reversals = deposits - 3
    odd = reversals % 2 == 1
    summary = dict(
        law="hinge", rule=rule, level=level, seed=seed, repair="one corner at a time",
        homes=screen.n_homes, sides=screen.n_sides, corners=screen.n_corners,
        corners_off_target_before=wrong_before,
        corners_off_target_after=int(np.count_nonzero(law.votes(screen, signs) != target)),
        reversed_sides=int(len(h)), tree_depth=len(order) - 1,
        homes_by_reversals=np.bincount(reversals, minlength=3).tolist(),
        odd_homes=int(odd.sum()), rounds=rounds, settle_seconds=round(time.time() - clock, 2),
    )
    np.savez_compressed(
        folder / "screen.npz", homes=screen.homes.astype(np.int32),
        across=screen.across.astype(np.int32), back=screen.back.astype(np.int8),
        points=screen.points.astype(np.float32),
    )
    np.save(folder / "opening.npy", first)
    np.save(folder / "signs.npy", signs)
    np.save(folder / "reversed.npy", np.stack([h, k], 1).astype(np.int32))
    np.save(folder / "deposits.npy", deposits.astype(np.uint8))

    who = observers(screen, n_observers, seed)
    np.save(folder / "observers.npy", who.astype(np.int32))
    arrives_at, sign = law.wiring(screen, signs)
    words = [int(q) for q in deposits.tolist() for _ in range(3)]  # a home's first three receipts are its own count
    parity = [q & 1 for q in words]
    kept_entries = [3 * int(h) + k for h in who for k in range(3)]
    check_every = check_every or (1 if screen.n_homes * rounds <= 50_000_000 else 16)
    power0 = sum(q * q for q in words)
    widths, offsets, checked = [], [], []
    with open(folder / "words.bin", "wb") as out_file:
        for t in range(rounds + 1):
            kept = [words[i] for i in kept_entries]
            width = max(1, (max(abs(q) for q in kept).bit_length() + 8) // 8)
            offsets.append(out_file.tell())
            widths.append(width)
            out_file.write(b"".join(q.to_bytes(width, "little", signed=True) for q in kept))
            if t % 2 == 0:
                # Lane parity: at an even round every receipt has the parity of the home's count.
                assert all(q & 1 == bit for q, bit in zip(words, parity)), f"lane parity fails at round {t}"
            if t % check_every == 0 or t == rounds:
                # The rule is three times a reflection, so the sum of squares grows by exactly 9 a round.
                assert sum(q * q for q in words) == power0 * 9**t, f"sum of squares fails at round {t}"
                checked.append(t)
            if progress and t % progress == 0:
                print(json.dumps(dict(round=t, bits=max(abs(q) for q in kept).bit_length(), seconds=round(time.time() - clock, 1))), flush=True)
            if t < rounds:
                words = law.step_one_by_one(arrives_at, sign, words)
    (folder / "words.json").write_text(json.dumps(dict(
        rounds=rounds, observers=len(who), integers_per_round=3 * len(who), byte_order="little", signed=True,
        bytes_per_integer=widths, offset_of_round=offsets,
        order="round, then observer in the order of observers.npy, then side number 0, 1, 2",
    )))
    summary.update(
        observers=len(who), wave="one home at a time, Python integers of unlimited size",
        lane_parity_checked_at_every_even_round_to=rounds - rounds % 2,
        sum_of_squares_checked_exactly_at_rounds=len(checked), sum_of_squares_first=str(power0),
        floating_point_used=False, seconds=round(time.time() - clock, 2),
    )
    digests = {}
    for path in sorted(folder.iterdir()):
        if path.is_file() and path.name not in ("summary.json", "manifest.json"):
            digest = hashlib.sha256()
            with open(path, "rb") as f:
                for block in iter(lambda: f.read(1 << 22), b""):
                    digest.update(block)
            digests[path.name] = dict(bytes=path.stat().st_size, sha256=digest.hexdigest())
    (folder / "summary.json").write_text(json.dumps(summary, indent=1))
    (folder / "manifest.json").write_text(json.dumps(dict(run=f"hinge/level-{level:02d}/{rule}-{seed}", files=digests), indent=1))
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("level", type=int)
    p.add_argument("--seed", type=int, default=321)
    p.add_argument("--rule", default="hinge", choices=("hinge", "flat"))
    p.add_argument("--out", default="runs")
    p.add_argument("--rounds", type=int)
    p.add_argument("--observers", type=int, default=128)
    p.add_argument("--progress", type=int, default=0)
    a = p.parse_args()
    print(json.dumps(run(a.level, a.seed, a.rule, a.out, a.rounds or 2 ** (a.level + 3), a.observers, progress=a.progress), indent=1))
