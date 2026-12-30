"""An independently observed loop choice predicts the fate of a double launch."""

from collections import Counter
import gzip
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
run = run_path(str(HERE / "rings_run.py"))
moving = run_path(str(HERE / "moving.py"))
read = moving["read"]
near = moving["routes"]["calc"]["lift"]["neighbours"]
DIGEST = "de7ccfe383a9497e74c3970cb05aefd558ee4df495797224db05d0443f90acba"


def face(j):
    d = 3 * j - 3
    return ((d + 1, -1), (d + 2, -1), (d + 2, -2),
            (d + 1, -3), (d, -3), (d, -2))


def first_issues(word):
    for outgoing, block in groupby(word, key=lambda x: x < 3):
        if outgoing:
            return tuple(block)
    raise ValueError("no loop reading")


def loop(books, j):
    sites = face(j)
    signs = set()
    for i in (1, 3, 5):
        seq = first_issues(books[sites[i]])
        assert sum(x < 3 for x in books[sites[i]]) > len(seq)
        for step in (1, -1):
            k = (i + step) % 6
            side = near(sites[i]).index(sites[k])
            incoming = moving["signal"](books[sites[k]])
            assert (side in seq) == (str(side) in incoming)
        previous = (i - 1) % 3
        following = i % 3
        assert (previous in seq) != (following in seq)
        signs.add(following in seq)
    assert len(signs) == 1
    return signs.pop()


def launch(books):
    x = moving["signal"](books[-3, 0])
    y = moving["signal"](books[-4, 1])
    return {("12", "1"): 0, ("1", "1"): 1, ("2", "1"): 2,
            ("0", "1"): 3, ("12", "2"): 4, ("1", "2"): 5}[x, y]


def single(t):
    x, y = ((0, 0), (0, 1), (1, 2), (2, 2), (2, 1), (1, 0), (2, 1), (3, 1))[t % 8]
    return x - 3 + 3 * (t // 8), y


def second(t, first):
    """Extra position on the joint orbit or after its first reversal."""
    if first is not None and t >= 8 * first + 4:
        r = t - 8 * first
        if r >= 9:
            return single(t - 4)
        x, y = ((1, -1), (1, 0), (0, 0), (1, 0), (1, -1))[r - 4]
        return x - 3 + 3 * first, y
    x, y = ((0, 0), (-1, -1), (-1, -2), (0, -2),
            (0, -3), (0, -2), (1, -1), (2, -1))[t % 8]
    return x - 3 + 3 * (t // 8), y


def positions(setting, bits, stop):
    first = next((j for j, value in enumerate(bits) if value), None)
    for t in range(-2, stop):
        row = Counter()
        if setting & 1:
            row[single(t) if t >= 0 else ((-5, -1), (-4, -1))[t + 2]] += 1
        if setting & 2:
            row[second(t, first) if setting == 3 and t >= 0 else single(t)] += 1
        if setting & 4:
            row[single(t - 4)] += 1
        yield dict(row)


def doors(bits):
    return {x: h for j, flipped in enumerate(bits) if flipped
            for x, h in zip(face(j)[1::2], (1, 0, 2), strict=True)}


def verify_route(frames, hands):
    """Check the closed formula against the ordinary cyclic payment identity."""
    for t, (current, expected) in enumerate(zip(frames, frames[1:]), -2):
        following = Counter()
        for x, amount in current.items():
            hand, n = moving["TABLE"][t % 2][x[1] % 6]
            end = hands.get(x, hand) + (n if t % 4 < 2 else 0)
            for i in range(amount):
                following[near(x)[(end + i) % 3]] += 1
        assert following == expected, (t, following, expected)


def outcome(setting, bits, j):
    if setting == 3:
        return "separated" if any(bits[:j]) else "together"
    return {0: "blank", 1: "single", 2: "single", 4: "late", 5: "separated"}[setting]


def receiver(word, j):
    blocks = list(read["groups"](word))
    k = 4 * j - 1
    assert 1 + sum(map(len, blocks[:k])) == 6 * j
    if blocks[k] == "012":
        return "together"
    assert 1 + sum(map(len, blocks[:k + 2])) == 6 * j + 3
    return {("0", "12", "0"): "blank", ("0", "12", "01"): "late",
            ("01", "2", "0"): "single", ("01", "2", "01"): "separated"}[
        tuple(blocks[k:k + 3])]


def tickets(payer, receiver, j):
    """Compare two payments from side 1 by ordinal and local receipt counters."""
    issued = []
    credited = []
    n = 0
    for v in payer:
        n += v >= 3
        if v == 1:
            issued.append(n)
    n = 0
    for v in receiver:
        n += v >= 3
        if v == 4:
            credited.append(n)
    a, b = issued[2 * j:2 * j + 2]
    c, d = credited[2 * j:2 * j + 2]
    assert b - a == d - c == 3
    assert a == 6 * j + 1 and c in (6 * j, 6 * j + 1)
    return c - a


def openings():
    raw = gzip.decompress(run["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    for (design, inner, outer, panels), promised in zip(json.loads(raw), run["trials"](), strict=True):
        assert tuple(design) == promised
        level, rot, desc, _, _ = design
        if level == 5:
            assert inner == outer
        _, _, offsets = run["moving"]["lab"]["chart"](level, rot)
        words = []
        for raw_words, (radius, stop) in zip(panels, run["limits"](level), strict=True):
            panel = run["probe"]["rim"](level, rot, radius)
            decoded = {x: tuple(read["decode"](u // 2, offsets[u // 2], desc, w))
                       for (x, u), w in zip(panel.items(), raw_words, strict=True)}
            if words:
                assert all(word[:len(words[0][1][x])] == words[0][1][x] for x, word in decoded.items())
            words.append((stop, decoded))
        yield promised, words


def audit():
    stats = Counter()
    control = {}
    ordinary = {}
    for design, panels in openings():
        level, rot, desc, setting, code = design
        early, late = (words for _, words in panels)
        initial = launch(early)
        bits = tuple(loop(early, j) for j in (0, 1))
        assert initial == setting and bits == (bool(code & 1), bool(code & 2))
        hands = doors(bits)
        frames = list(positions(initial, bits, panels[1][0]))
        verify_route(frames, hands)
        for j in range(1, 2 if level == 5 else 3):
            x = 3 * j - 3
            received = receiver(late[x, 0], j)
            assert received == outcome(initial, bits, j)
            stats[j, received] += 1
            if received == "separated":
                offset = tickets(late[x, 1], late[x, 0], j)
                stats["date offset", offset] += 1
        stats["openings"] += 1
        for stop, books in panels:
            moving["verify"](design[:4], books, stop, moving["TABLE"], frames, hands)
            stats["books"] += len(books)
            if setting == 0:
                lengths = {x: tuple((receipt, len(list(g))) for receipt, g in groupby(w, lambda k: k >= 3))
                           for x, w in books.items()}
                assert ordinary.setdefault((level, rot, desc, stop), lengths) == lengths
        if setting in (3, 5):
            control[design] = {**early, **late}

    for (level, rot, desc, setting, code), joint in control.items():
        if setting != 3:
            continue
        separate = control[level, rot, desc, 5, code]
        assert joint[-3, 0] != separate[-3, 0]
        if code & 1:
            for x in joint:
                if x[0] >= 0:
                    assert joint[x] == separate[x]
                    stats["equal books"] += 1
        else:
            assert joint[0, 0] != separate[0, 0]
    return stats


if __name__ == "__main__":
    print(audit())
