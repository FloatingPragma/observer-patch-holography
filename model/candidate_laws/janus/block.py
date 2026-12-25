"""An independent full Janus replay of the Collider preparation test."""

from hashlib import sha256
import json
from math import prod
from random import Random

from . import law, network


def swap_axis(q, u):
    if q in (1, network.opp[1]):
        return u
    low, high = sorted((q, network.opp[q]))
    swap = {low: 1, high: network.opp[1], 1: low, network.opp[1]: high}
    return swap.get(u, u)


def masks(seed, h):
    rng = Random(f"Janus block sign/{seed}/{h//4}")
    slot = rng.getrandbits(2)
    # Choose the shorter mask below 1/2 + 1/sqrt(5).
    bound = 1 << 64
    ticket = rng.getrandbits(64)

    def below(n):
        d = 2 * n - bound
        return d <= 0 or 5 * d * d < 4 * bound * bound

    while below(ticket) != below(ticket + 1):
        ticket = (ticket << 64) + rng.getrandbits(64)
        bound <<= 64
    direction = 1 if below(ticket) else -1
    return -direction if h % 4 == slot else direction


def private(seed, h):
    target = masks(seed, h)
    rng = Random(f"Janus block probe/{seed}/{h}")
    words = iter(lambda: rng.getrandbits(64), None)
    while True:
        u, _ = law.exact_pole(1, words)
        if network.side(0, u) * network.side(1, u) == target:
            return u


MASKED = ("masked", "shared", "private")


def flip(seed, arm, group):
    if arm != "private":
        return 1
    return 1 if Random(f"Janus block orientation/{seed}/{group}").getrandbits(1) else -1


def prepare(seed, arm, word):
    opening = []
    for i, (_, ((q, u), second, third)) in enumerate(law.opening(20, seed)):
        if arm in MASKED:
            u = private(seed, i)
        elif arm == "calibrated":
            u = swap_axis(q, u)
        if arm != "ordinary":
            q = 1
        opening.append(
            (
                network.pole(0, word[i % 4] * flip(seed, arm, i // 4)),
                ((q, u), second, third),
            )
        )
    return tuple(opening)


def delivered(balls, home, slot=0):
    held = balls[home][-1]
    if set(held) != set(range(20)):
        raise ValueError("Incomplete seals")
    return [held[i][0][slot] for i in range(20)]


def blank():
    return dict(products=0, parity=0, correct=0, histogram=[[0] * 16 for _ in range(2)])


def count(row, readings, word, partition):
    bits = [p.w * network.side(0, p.q) for p in readings]
    row["products"] += sum(x * y for x, y in zip(bits, word, strict=True))
    row["correct"] += int(bits[0] * bits[1] == word[0] * word[1])
    row["parity"] += prod(bits)
    index = sum(1 << (3 - i) for i, x in enumerate(bits) if x == -1)
    row["histogram"][partition][index] += 1


def run(arm, first, screens=1024):
    history = sha256()
    rows = dict(totals=blank())
    if arm == "ordinary":
        rows["oblique"] = blank()
    if arm in MASKED:
        rows.update(later=0, cross=[0, 0])
    for i in range(screens):
        seed = first + i
        partition = (i // 2) % 2
        sign = (-1) ** i
        word = (sign, -sign, sign, -sign) if partition else (sign, sign, -sign, -sign)
        pages, balls, _, _ = law.run(0, prepare(seed, arm, word), order=i % 3)
        history.update(bytes.fromhex(network.digest(pages, balls)))
        visible = delivered(balls, 0)
        if visible != delivered(balls, 19):
            raise ValueError("Inconsistent recipients")
        if arm in MASKED:
            later = delivered(balls, 0, 1)
            if later != delivered(balls, 19, 1):
                raise ValueError("Inconsistent later replies")
            signs = [p.w * network.side(1, p.q) for p in later]
            original = [p.w for p in visible]
            for k, products in enumerate((original, signs)):
                rows["cross"][k] += sum(
                    products[i] * products[i + 5] == word[0] * word[1] for i in (0, 8)
                )
            rows["later"] += sum(
                signs[i] * signs[i + 1] == word[0] * word[1] for i in range(0, 20, 4)
            )
        for j in range(0, 20, 4):
            group = visible[j : j + 4]
            count(
                rows["totals"],
                group,
                tuple(x * flip(seed, arm, j // 4) for x in word),
                partition,
            )
            if arm == "ordinary" and all(not law.aligned(0, p.q) for p in group):
                count(rows["oblique"], group, word, partition)
    return dict(first=first, screens=screens, sha256=history.hexdigest(), **rows)


def survey():
    return {
        arm: run(arm, 14230000 + 2000 * i)
        for i, arm in enumerate(
            ("ordinary", "request", "calibrated", "masked", "shared", "private")
        )
    }


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
