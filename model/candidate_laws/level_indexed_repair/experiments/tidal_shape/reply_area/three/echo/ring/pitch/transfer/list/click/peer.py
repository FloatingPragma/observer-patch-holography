"""Compare the same payments at 8 and 3 without revealing either book to the other reader."""

from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def blocks(book):
    if isinstance(book, str):
        book = bytes.fromhex(book)
    for inc, items in groupby(book, lambda v: v >= 3):
        yield inc, tuple(items)


def peer(book, row):
    """3 alone reads one bit on each receipt from 8."""
    assert row["sites"][6] == 3
    left = 3 + row["incoming"][6].index(8)
    other = 3 + row["incoming"][6].index(10)
    back = row["doors"][6].index(8)
    bits = bytearray()
    previous = False
    intake = ()
    for inc, words in blocks(book):
        if inc:
            assert len(set(words)) == len(words)
            if left in words:
                bits.append(previous)
            intake = words
        else:
            assert len(words) == len(intake)
            previous = intake == (other,) and words == (back,)
    return bytes(bits)


def source(book, row, length):
    """8 alone reads its clicks and indexes by issues to 3."""
    if isinstance(book, str):
        book = bytes.fromhex(book)
    click = run_path(str(HERE / "check.py"))["clicks"]
    all_bits = click(book, row, length)
    door = row["doors"][1].index(3)
    marks = []
    for t, (_, payments) in enumerate(
        ((inc, w) for inc, w in blocks(book) if not inc), 1
    ):
        if door in payments:
            marks.append(t)
        else:
            assert not all_bits[t - 1]
    return bytes(all_bits[t - 1] for t in marks), tuple(marks)


def certify(folder):
    parent = run_path(str(folder / "check.py"))
    ev = run_path(str(folder / "stationary.py"))
    step, ports = ev["step"], ev["PORTS"]
    row = parent["setup"](False)
    _, off = ev["READ"]["normalize"](row)
    hands = ev["PANEL"]["openings"](row, ev["READ"])

    def initial(i):
        return tuple(
            (x - y) % 3 for x, y in zip(hands[i][1:], off[1:], strict=True)
        ) + (0, 0, 0)

    def transition(key, g):
        s, solo, previous = key
        if s[8]:
            previous = solo and ports[6][s[5]] == 1
        t = step(s, g)[0]
        # 8 always spends between one and three. A full turn costs three.
        count = (t[0] - s[0] - 1) % 3 + 1
        sent = any(ports[1][(s[0] + i) % 3] == 6 for i in range(count))
        got = any(ports[6][(s[5] + i) % 3] == 1 for i in range(s[8]))
        click = got and ports[1][s[0]] == 6
        assert t[8] - int(sent) in (0, 1)
        return (t, t[8] == 1 and not sent, previous), click, sent and previous

    seen = set()
    todo = [(initial(0), False, False)]
    while todo:
        key = todo.pop()
        if key in seen:
            continue
        seen.add(key)
        for grant in (0, 1):
            nxt, bit, other = transition(key, grant)
            assert bit == other
            todo.append(nxt)
    key = (initial(1), False, False)
    for grant in (0, 0, 1, 0, 1, 0):
        key, bit, other = transition(key, grant)
    assert (bit, other) == (False, True)
    print(len(seen), "reachable cases. Opening 1 disagrees at mark 6.")


def archive(folder):
    parent = run_path(str(folder / "check.py"))
    data = json.loads(decompress((folder / "records.json.gz").read_bytes()))
    panel = parent["PANEL"]
    counts = [0, 0, 0]
    for entry in data:
        if entry["opening"] != 0:
            continue
        row = parent["setup"](entry["priority"])
        name, q = entry["panel"], entry["q"]
        n, length, deposit = panel["SIZES"][name]
        digest = sha256()
        for i in range(n):
            books = parent["model"](
                row, entry["first"], panel["tickets"](name, 0, q, i), deposit
            )
            for b in books:
                digest.update(len(b).to_bytes(4, "little") + b)
            assert books[1].hex() == entry["books"][i]
            bits, _ = source(books[1], row, length)
            assert bits == peer(books[6], row)
            counts[0] += 1
            counts[1] += len(bits)
            counts[2] += sum(bits)
        assert digest.hexdigest() == entry["digest"]
    print("Both priorities, releases, shared payments and clicks:", *counts)
    return tuple(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    certify(HERE.parent)
    archive(HERE.parent)
