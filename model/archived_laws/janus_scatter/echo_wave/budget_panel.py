"""Audit what each sender can see before exporting just the received words."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

from .panel import write_part

START = 54400000
COUNT = 1024


def sender_signs(history, near, h):
    """The inside sender knows its own opening and two forwarded openings."""
    j, a, b = near[h]
    new = dict(history[2].new)
    openings = (history[0].reply, new[a], new[b])
    x = tuple(word[1+near[i].index(h)].w
              for i, word in zip((j, a, b), openings, strict=True))
    y = tuple(p.w for p in dict(history[2].received)[h][-3:])
    return x, y


def check_senders(books, near):
    for h, row in enumerate(near):
        x, y = sender_signs(books[row[0]], near, h)
        incoming = tuple(word[1+near[j].index(h)].w for j, word in books[h][1].received)
        if x != incoming or y != tuple(p.w for p in books[h][1].reply[-3:]):
            raise ValueError("The sender cannot reproduce the gateway signs")


def export(job):
    kernel, directory, first = job
    return write_part((kernel, directory, 0, "echo", first, 32), check=check_senders)


if __name__ == "__main__":
    root, target = map(Path, sys.argv[1:])
    target.mkdir()
    with ProcessPoolExecutor(max_workers=2) as pool:
        for name in pool.map(export, [(root, target, i) for i in range(START, START+COUNT, 32)]):
            print(name, flush=True)
