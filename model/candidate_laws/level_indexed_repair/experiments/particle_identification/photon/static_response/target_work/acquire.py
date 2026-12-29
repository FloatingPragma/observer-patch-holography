"""Attempt a paid job at each vacant internal receiver after one ordinary launch."""

from dataclasses import replace
import gzip
from itertools import combinations
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
STATIC = runpy.run_path(str(HERE.parent / "acquire.py"))
LAB = STATIC["LAB"]
S, RING, RIM = (LAB[k] for k in ("sphere", "RING", "RIM"))
challenge = LAB["RING_LAB"]["ring_lab"]["lab"]["challenge"]
TARGETS = [(i,) for i in range(6)] + list(combinations(range(6), 2)) + [(0, 1, 5)]


def acquire(width):
    mesh, ids, _ = LAB["apparatus"](width)
    intact = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    sites = intact["sites"]
    assert sites[:6] == list(RING) and sites[6:12] == list(RIM)
    initial = np.zeros_like(mesh.hand)
    initial[[ids[u] for u in sites[:12]]] = intact["initial"]
    groups, matched = {}, {}

    def words(bank):
        frames = {}
        for i, u in enumerate(sites):
            w = bank.words(ids[u]).tobytes()
            if w:
                frames[i] = w.hex()
        assert sum(len(row) // 2 for row in frames.values()) == len(bank.tape)
        return frames

    for targets in TARGETS:
        label = "".join(map(str, targets))
        active = sorted((set(range(6)) - set(targets)) | {6})
        enabled = [ids[sites[i]] for i in active]
        stock = np.zeros_like(mesh.stock)
        stock[enabled] = 1

        def release(hands, src):
            admit = stock.copy()
            if src is not None:
                admit[ids[sites[src]]] += 1
            bank = S.Settlement(replace(mesh, stock=admit, hand=hands)).advance()
            assert bank.settled
            return bank

        def record(bank):
            return [words(bank), [challenge(bank, ids, sites[t]) for t in targets]]

        groups[label] = {"dark": record(release(initial, None))}
        sources = list(range(6))
        if len(targets) == 1:
            sources.append(6 + targets[0])
        for src in sources:
            hands = initial.copy()
            first = tuple(hands[enabled])
            seen, shots = set(), []
            while tuple(hands[enabled]) not in seen:
                seen.add(tuple(hands[enabled]))
                bank = release(hands, src)
                shots.append(record(bank))
                hands[enabled] = bank.hand[enabled]
            assert tuple(hands[enabled]) == first
            groups[label][str(src)] = shots
            if len(targets) == 1 and src < 6:
                # Re-run shots on doors from the intact apparatus, before the
                # absorption can feed back into later preparations.
                sample, hands = {}, initial.copy()
                for j, original in enumerate(intact["groups"][f"one/{src}"]):
                    if j in (0, 1, 7, 19, 31):
                        sample[j] = record(release(hands, src))
                    for i, sequence in original.items():
                        site = ids[sites[int(i)]]
                        hands[site] = (
                            hands[site] + sum(b < 3 for b in bytes.fromhex(sequence))
                        ) % 3
                matched[f"{targets[0]}/{src}"] = sample
    return dict(groups=groups, matched=matched)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(4)
    assert data == acquire(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(
        "Single, pair and three-catcher native work campaigns match on collars 4 and 6."
    )
