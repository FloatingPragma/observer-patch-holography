"""Two ordinary independent pulse sources sharing a catcher with the ring."""

from dataclasses import replace
import gzip
from itertools import permutations
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parents[1] / "acquire.py"))
SMALL = runpy.run_path(str(HERE.parents[1] / "levels/acquire.py"))


def mount(width):
    if width:
        mesh, ids, stock = LAB["PARENT"]["apparatus"](width)
        ring, rim = LAB["RING"], LAB["RIM"]
        near = LAB["LAB"].chart
        drain = lambda v: LAB["LAB"].drain(v // 2)
    else:
        chart, ring, rim, _, _ = SMALL["check"]["mounting"]()
        near = chart.__getitem__
        drain = lambda v: v not in chart
        mesh = SMALL["prepare"](1, placement=1, stock=1)
        ids = {int(i): int(i) for i in chart}
        stock = np.zeros_like(mesh.stock)
        stock[list(ring)] = 1
    return mesh, ids, stock, ring, rim, near, drain


def sample(width):
    mesh, ids, opening, ring, rim, near, drain = mount(width)
    names = {j: v for v, j in ids.items()}
    roster, frames, unique, rows, blocked = {}, [], {}, [], []
    for offset in (0, 3):
        a, m, t = ring[offset:offset+3]
        catcher = rim[offset + 1]
        pair = [v for v in near(catcher) if v != m]
        for p, s in permutations(pair):
            drivers = [v for v in near(s) if v != catcher]
            if any(drain(v) for v in drivers):
                blocked.append([offset, p, s, drivers])
                continue
            assert len(set(ring) | set(rim) | {p, s, *drivers}) == 16
            for trial in ("direct", "return", "dark"):
                for device in ("bare", "P", "S", "both", "early", "skip"):
                    stock = opening.copy()
                    hand = np.zeros_like(mesh.hand)
                    stock[ids[a]] += int(trial != "dark")
                    if device not in ("bare", "S"):
                        stock[ids[p]] = 10
                    if device not in ("bare", "P"):
                        stock[ids[s]] = 1
                        stock[[ids[x] for x in drivers]] = 7
                    for i, v in enumerate(ring):
                        lead = ring[(i + (1 if i % 3 < 2 else -1)) % 6]
                        if v == m and trial == "direct":
                            lead = catcher
                        hand[ids[v]] = near(v).index(lead)
                    hand[ids[catcher]] = (near(catcher).index(m) + (device != "early")) % 3
                    hand[ids[s]] = (near(s).index(catcher) + (device == "skip")) % 3
                    for order in permutations((m, p, s)):
                        priority = mesh.priority.copy()
                        priority[ids[catcher]] = [ids[x] for x in order]
                        bank = LAB["LAB"].Settlement(replace(
                            mesh, priority=priority, stock=stock, hand=hand,
                            mask=np.zeros_like(mesh.mask)
                        )).advance()
                        assert bank.settled
                        words = {}
                        for j in np.flatnonzero(bank.credit + bank.debit):
                            u = names[j]
                            slots = [names[k] for k in bank.priority[j] if k >= 0]
                            doors = list(near(u))
                            assert [mesh.sink if drain(v) else ids[v] for v in doors] == list(bank.near[j])
                            if u == catcher:
                                assert slots == list(order)
                            else:
                                assert set(slots) == {v for v in doors if not drain(v)}
                            # Encode the receiving side by physical door, independently
                            # of its rank in the mounted priority list.
                            roster.setdefault(u, doors)
                            assert roster[u] == doors
                            raw = bank.words(j).tobytes()
                            words[u] = bytes(w if w < 3 else 3 + doors.index(slots[w-3])
                                             for w in raw).hex()
                        index = tuple(sorted(words.items()))
                        if index not in unique:
                            unique[index] = len(frames)
                            frames.append(words)
                        rows.append([offset, p, s, list(order), trial, device, unique[index]])
    drains = sorted({v for row in roster.values() for v in row if drain(v)})
    return dict(ring=ring, rim=rim, doors=roster, drains=drains, frames=frames,
                rows=rows, blocked=blocked)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    big = sample(6)
    assert big == sample(9)
    data = {"202": big, "1": sample(0)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "books.json.gz"
    if sys.argv[1:] and not archive.exists():
        with archive.open("xb") as file:
            file.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    for level, record in data.items():
        print(level, len(record["rows"]), "trials", record["blocked"], "unmountable")
