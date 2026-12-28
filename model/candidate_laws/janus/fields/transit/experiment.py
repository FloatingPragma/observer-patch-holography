"""Coarse sign totals from two independent implementations of the full reference law."""
from hashlib import sha256
import json
from pathlib import Path
from subprocess import run

import numpy as np

from ... import law, network


def independent(level, seed):
    if not __debug__:
        raise RuntimeError("Enable Janus seal checks")
    n = 20*4**level
    pages, books, _, _ = law.run(level, law.opening(n, seed), seed % 3)
    final = books[-1][-1]
    assert all(history[-1] == final for history in books)
    logs = []
    for history in books:
        known = set()
        bins = []
        for book in history:
            bins.append(sorted(book.keys()-known))
            known.update(book)
        logs.append(bins)
    own, received = [], []
    for j in range(n):
        replies, incoming = final[j]
        own.extend([p.x, p.y, p.w] for p in replies)
        received.extend([[p.x, p.y, p.w] for p in prefix] for prefix in incoming)
    return [seed, network.digest(pages, books), own, received, logs]


def release(root, level, first, count):
    driver = Path(__file__).with_name("journal.mjs")
    digest = sha256()
    orders, tags, copies, reports = [], [], [], []
    command = ["node", str(driver), str(root), str(level)]
    n = 20*4**level
    for start in range(first, first+count, 32):
        stop = min(start+32, first+count)
        lines = run([*command, str(start), str(stop-start)],
                    check=True, stdout=-1).stdout.splitlines()
        for seed, line in zip(range(start, stop), lines, strict=True):
            result = json.loads(line)
            if result != independent(level, seed):
                raise ValueError(f"Different settlement for {seed}")
            digest.update(line+b"\n")
            _, _, own, incoming, bins = result
            if not orders:
                orders = bins
            if orders != bins:
                raise ValueError("Detector bins changed across releases")
            # Sum once over the three own slots and once over terminal receipts.
            terminal = [prefix[-1] for prefix in incoming]
            field = np.stack((own, terminal), axis=1).reshape(n, 3, 2, 3).sum(1)
            tags.append(own)
            copies.append(incoming)
            reports.append([np.stack([field[batch].sum(0) for batch in log]) for log in bins])
    return (np.asarray(tags), [np.stack(column) for column in zip(*reports)],
            digest.hexdigest(), copies, orders)
