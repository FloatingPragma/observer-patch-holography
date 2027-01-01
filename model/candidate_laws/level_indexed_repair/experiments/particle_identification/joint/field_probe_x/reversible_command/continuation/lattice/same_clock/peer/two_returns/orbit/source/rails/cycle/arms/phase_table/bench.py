"""Predict prices and first changed arrivals from two earlier strips at H."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PHASE = run_path(str(HERE / "read.py"))
OLD = run_path(str(HERE.parent / "purchase" / "read.py"))
SWAP = (1, 0, 6, 7, 8, 9, 2, 3, 4, 5, 10)
DIGEST = "d07a46ff3e31a87e2a7fcff9b591a3f0a9d39fc20971af2d33837144faf1c99e"


def step(state, side):
    # Just after H paid P. First the outer station issues while P
    # pays one unit into this branch. Then the near station responds.
    near, far, x, y = state
    sent = min(3, far)
    near += 1 + int((-y) % 3 < sent)
    far -= sent
    sent_near = min(3, near)
    far += int((side - x) % 3 < sent_near)
    return (near - sent_near, far, (x + sent_near) % 3, (y + sent) % 3), int(
        (-x) % 3 < sent_near
    )


def cycle(side):
    s = (0, 0, 0, 0)
    for _ in range(8):
        s, _ = step(s, side)
    states = []
    reports = []
    for _ in range(8):
        states.append(s)
        s, v = step(s, side)
        reports.append(v)
    assert states[0] == s
    return states, reports


def infer(dates):
    def strip(j):
        return [dates[k + 1] - dates[k] - 1 for k in range(j, j + 8)]

    pairs = []
    for side in (1, 2):
        _, r = cycle(side)

        def sums(shift):
            return [r[i - 1] + r[(i - 1 + shift) % 8] for i in range(8)]

        if sums(2) == strip(16):
            pairs.extend((side, k) for k in range(8) if sums(k) == strip(88))
    (answer,) = pairs
    return answer


def forecast(dates):
    # The caller only supplies H's delivered P dates through its 96th
    # direct receipt. No apparatus or placement label enters here.
    assert len(dates) == 97
    side, lead = infer(dates)
    states, template = cycle(side)
    outputs = []
    for turn in (0, 1):
        n, f, x, y = states[lead]
        current = n + 2, f + 2 * (1 - turn), x, y
        replies = []
        for _ in range(63):
            current, r = step(current, side)
            replies.append(r)
        # P's 97th date includes replies to group 96. B already paid
        # that reply when the intervention occurred.
        now = dates[96] + 1 + template[-1] + template[(lead - 1) % 8]
        later = [now]
        for j, r in enumerate(replies):
            now += 1 + template[j % 8] + r
            later.append(now)
        outputs.append(later)
    w = next(j for j, (a, b) in enumerate(zip(*outputs)) if a != b)
    assert outputs[0][w] == outputs[1][w] + 1
    return side, lead, 97 + w, outputs


def cuts(lab, r):
    # Audit the independent prices. Reindex so the buyer of the older
    # work protocol is P. This part alone uses internal words and grants.
    ids = lab["ids"] + [lab["sink"]]
    send = [[ids.index(t) for t in line] for line in lab["near"]]
    take = [[ids.index(t) for t in line if t >= 0] for line in lab["priority"]]

    def reorder(graph):
        return [[SWAP.index(v) for v in graph[u]] for u in SWAP[:-1]]

    stock = r["stock"] + [0]
    hand = lab["hand"][:]
    for j in range(1, 120):
        for lane in (0, 1):
            for i in range(10):
                if ids[i] % 2 == lane:
                    for _ in range(min(3, stock[i] - 1)):
                        stock[i] -= 1
                        stock[send[i][hand[i]]] += 1
                        hand[i] = (hand[i] + 1) % 3
        if j in (64, 96):
            for i, v in enumerate(r["actions"][int(j == 96)], 2):
                stock[i] += v
        if j >= 112:
            yield (
                j,
                (
                    reorder(send),
                    reorder(take),
                    [stock[u] for u in SWAP],
                    [hand[u] for u in SWAP[:-1]],
                ),
            )


def check(lab, samples):
    counts = Counter()
    # Predict prices before reading the bench copies.
    for axis, pole in product("ZLRTS", (0, 1)):
        rows = [lab["rows"][axis + str(pole) + str(turn)] for turn in (0, 1)]
        clocks = [PHASE["BASE"]["buyer"](lab, r, 1, 448)[0] for r in rows]
        assert clocks[0][:97] == clocks[1][:97]
        side, lead, jump, predicted = forecast(clocks[0][:97])
        counts[jump] += 1
        assert side == lab["side"] and jump == next(
            j for j, t in enumerate(zip(*clocks)) if t[0] != t[1]
        )
        for turn, r in enumerate(rows):
            assert clocks[turn][97:161] == predicted[turn]
            tests = samples[axis + str(pole) + str(turn)]
            saved = []
            for (j, inputs), panel in zip(cuts(lab, r), tests, strict=True):
                hands = {
                    key: OLD["replay"](*inputs, key, val) for key, val in panel.items()
                }
                assert hands["near"] == hands["outer"]
                w = panel[""]["fresh"] - panel["outer"]["fresh"]
                assert panel[""]["fresh"] - panel["near"]["fresh"] == w + 2
                assert w == OLD["sign"](j) + OLD["sign"](j + lead + 2 * turn)
                i = j + (1 if side == 1 else 4)
                assert clocks[turn][i + 4] - clocks[turn][i] == 6 + w
                saved.append(w)
            assert sum(saved) == 8
            power = sum((w - 1) ** 2 for w in saved)
            agreement = [int(w != 1) for w in saved]
            period = next(n for n in (1, 2, 4, 8) if agreement[n:] == agreement[:-n])
            assert period == {0: 1, 2: 4, 4: 4, 6: 4, 8: 1}[power]
            assert (
                power
                == ((2, 2), (4, 0), (2, 6), (4, 8), (2, 2))["ZLRTS".index(axis)][turn]
            )
    print(lab["level"], lab["side"], counts)
    return counts


def main():
    def read(name, digest):
        data = decompress((HERE / name).read_bytes())
        assert sha256(data).hexdigest() == digest
        return json.loads(data)

    labs = read("books.json.gz", PHASE["DIGEST"])
    samples = read("prices.json.gz", DIGEST)
    counts = Counter()
    for lab, panel in zip(labs[::2], samples, strict=True):
        assert not lab["priority_reversed"] and len(panel) == 20
        counts += check(lab, panel)
    assert counts == {99: 8, 100: 4, 101: 16, 102: 12}
    print("First changes", counts, "640 savings and 5120 delivered dates")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
