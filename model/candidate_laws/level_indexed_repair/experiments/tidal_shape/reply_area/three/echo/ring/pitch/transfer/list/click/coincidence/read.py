"""Infer the relative inputs from 19's prices, then check 8 and all matched payments."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import groupby, permutations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CLICK = HERE.parent
P = run_path(str(CLICK.parent / "check.py"))
PAIRS = ("11", "00", "10", "01")
DIALS = (213, 356, 519)
HITS = (112, 192, 283)
DUE = (546, 908, 1320)


def forecast(bills):
    # Each triple closes a set of three jobs at 19. All cuts are local.
    y = []
    assert len(bills) == 36
    for j, start in enumerate(DIALS):
        stage = []
        for k in range(4):
            i = 12 * j + 3 * k
            p = bills[i : i + 3]
            assert [r for r, _ in p] == [3 * (start + 34 * k + q) for q in (1, 2, 3)]
            a, b, c = [v["price"] for _, v in p]
            assert a == DUE[j] + 86 * k and c == a + 5
            v = 3 - (b - a)
            assert v in (0, 1)
            stage.append(v)
        y.append(stage)
    assert y[0] == y[2]
    answer = [second - first for first, second in zip(y[0], y[1], strict=True)]
    assert Counter(answer) == {0: 2, 1: 2}
    return answer, y


def inputs(raw, row):
    turned = []
    it = iter(groupby(raw, lambda b: b >= 3))
    for inc, entries in it:
        assert inc
        heard = [row["incoming"][1][k - 3] for k in entries]
        out, entries = next(it)
        sent = [row["doors"][1][k] for k in entries]
        assert not out and len(sent) == len(heard) and heard.count(19) == 1
        turned.append((heard, sent))
    assert len(turned) == 655
    return turned


def check(trial, cross=False):
    predicted, readings = forecast(trial["bills"])
    row = P["setup"](trial["priority"])
    books = list(map(bytes.fromhex, trial["words"]))
    turns = inputs(books[1], row)
    order = [trial["order"], PAIRS if cross else trial["order"], trial["order"]]
    for level, start in enumerate(DIALS):
        hist = {(u, b): Counter() for u in (21, 3) for b in (0, 1)}
        for j, prediction in enumerate(predicted):
            answer = prediction ^ int(cross and level != 1 and j in (1, 2))
            t = start + 34 * j
            pulses = []
            for u in (21, 3):
                form = tuple(int(u in turns[k][0]) for k in (t, t + 1))
                assert sum(form) == 1
                hist[u, answer][form] += 1
                pulses.append(form[0])
            assert answer == int(pulses[0] != pulses[1])
            assert "".join(map(str, pulses)) == order[level][j]
            assert readings[level][j] == (any(pulses) if level == 1 else all(pulses))
            assert [19 in turns[k][1] for k in (t, t + 1)] == [
                readings[level][j],
                1 - readings[level][j],
            ]
            assert sum(19 in turns[k][1] for k in range(t, t + 34)) == 16
        assert all(h == {(0, 1): 1, (1, 0): 1} for h in hist.values())

    slot = row["incoming"][1].index(19) + 3
    for debit, bill in trial["bills"]:
        assert bill["jobs"] == {"19": "000102" * 800, "8": bytes([slot] * 800).hex()}
        assert bill["price"] == debit - sum(
            19 in out for _, out in turns[: debit // 3 - 1]
        )

    # Replay from the supplied chart and local event triggers. No activation
    # uses a common date. Both senders choose separately on their own books.
    ids = row["sites"]
    (doors, slots), _ = P["READ"]["normalize"](row)
    stock = [2400] + [0] * 6
    hand = list(row["first"])
    history = [bytearray() for _ in ids]
    credits = [0] * 7
    debits = [0] * 7
    todo = {2: {188: ("recv", 2)}, 6: {63: ("recv", 1), 268: ("recv", 2)}}
    for start, table in zip(HITS, order, strict=True):
        for j, code in enumerate(table):
            for i, k in ((2, 0), (6, 1)):
                todo[i][start + 19 * j] = ("recv" if code[k] == "1" else "sent", 2)
    log = []
    before = {}
    for t in range(655):
        for lane in ((0, 2, 4, 6), (1, 3, 5)):
            inbox = {}
            for i in lane:
                for _ in range(min(3, stock[i])):
                    h = hand[i]
                    v = doors[i][h]
                    stock[i] -= 1
                    hand[i] = (h + 1) % 3
                    history[i].append(h)
                    debits[i] += 1
                    if v < 7:
                        inbox.setdefault(v, []).append(slots[v][i])
            for v, items in inbox.items():
                history[v].extend(sorted(items))
                credits[v] += len(items)
                stock[v] += len(items)
            for i in (2, 6):
                k = credits[i]
                when = "sent" if i in lane else "recv"
                if k in todo[i] and todo[i][k][0] == when:
                    u, n = todo[i].pop(k)
                    if when == "sent":
                        assert (
                            history[i][-1] < 3 and history[i][-2] >= 3 and not stock[i]
                        )
                    else:
                        assert history[i][-1] >= 3 and stock[i] == 1
                    log.append([ids[i], k, debits[i], n])
                    stock[i] += n
        for j, start in enumerate(DIALS):
            delta = t + 1 - start
            if 0 <= delta <= 136 and delta % 34 == 0:
                assert credits[2] == credits[6] == HITS[j] + 19 * (delta // 34)
                # Strip only the two grants just booked for the next trial.
                pending = stock[1:].copy()
                for addr, credit, _, quantity in reversed(log):
                    if credit != credits[2]:
                        break
                    pending[ids.index(addr) - 1] -= quantity
                point = tuple(hand[1:] + pending)
                assert before.setdefault(j, point) == point
    assert before[0] == before[2]
    assert not any(todo.values()) and log == trial["grants"] and history == books
    return tuple(predicted)


def main():
    tests = []
    for name, digest, n in (
        (
            "books",
            "43165f612858d30872b43c731f79c73377c7db8dc9eda70775ce17aed164714c",
            4,
        ),
        (
            "held",
            "5860c72c08920b082811a3c56d3b46f0d9de683d961fd53831eeab8987004075",
            44,
        ),
    ):
        data = decompress((HERE / (name + ".json.gz")).read_bytes())
        assert sha256(data).hexdigest() == digest
        rows = json.loads(data)
        assert len(rows) == n
        print(name, len(rows), "runs", Counter(check(x) for x in rows))
        if name == "books":
            originals = rows[::2]
        tests.extend((r["priority"], tuple(r["order"])) for r in rows)
    assert set(tests) == {(p, a) for p in (False, True) for a in permutations(PAIRS)}
    data = decompress((HERE / "cross.json.gz").read_bytes())
    assert (
        sha256(data).hexdigest()
        == "a07a2826a3a60f1627cdb24a9f9eb879fb21a5ab6366472b47bb97d2ff74023e"
    )
    for main, control in zip(originals, json.loads(data), strict=True):
        assert main["priority"] == control["priority"]
        assert main["words"][0] == control["words"][0]
        assert main["words"][1] != control["words"][1]
        assert main["bills"] == control["bills"]
        assert check(control, True) == (0, 0, 1, 1)
    print("Crossed inputs leave 19's entire book and purchases unchanged.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
