"""Two locally armed beacons on whole v0.1 screens. The native service is unchanged."""
import argparse
import ctypes
import gzip
import json
from collections import deque
from dataclasses import replace
from functools import cache
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
sys.path.insert(0, str(LAW))
import engine  # noqa: E402

CYCLES = 72
ARCHIVE = HERE / "tickets.json.gz"
FOUR_ARCHIVE = HERE / "stock-four.json.gz"


def distances(opening):
    depth = {0: 0}
    pending = deque(depth)
    while pending:
        station = pending.popleft()
        for peer in opening.near[station].tolist():
            if peer != opening.sink and peer not in depth:
                depth[peer] = depth[station] + 1
                pending.append(peer)
    return depth


def first(words, bit, incoming):
    return next((event for event in words if event[1] == incoming and event[-1] & bit), None)


def case(level, kind, seed=1477):
    reverse = kind == "priority"
    opening = engine.prepare(level, stock=1, reverse_priority=reverse, seed=seed)
    result = contact(opening, 2 * 4 ** (level - 1), kind, CYCLES)
    if kind == "stock-four":
        result["seed"] = seed
    return result


def contact(opening, target, kind, cycles, *, question_credits=(9, 15), include_relays=False):
    degree = np.count_nonzero(opening.priority >= 0, axis=1)
    paths = distances(opening)
    if kind == "two-payer":
        target = min((u for u in paths if not u % 2 and degree[u] == 2), key=lambda u: (paths[u], u))
    budget = (4 + (cycles - 1) * (3 - degree)) * opening.active
    if kind == "stock-four":
        budget = 4 * opening.active
    if kind == "starved":
        budget = opening.stock.copy()
    opening = replace(opening, mask=np.zeros_like(opening.mask))
    bank = engine.Settlement(opening)
    # An ordinary visit can write at most three outgoing and three incoming
    # words at each register per cycle. Reserve only that observed prefix.
    bank.stock[:] = budget
    bank.start = np.arange(opening.sink + 2, dtype=np.int64) * (6 * cycles)
    bank.tape = np.zeros(bank.start[-1], dtype=np.uint8)
    bank.front = np.zeros((2, 3 * cycles), dtype=np.int64)
    view = engine.View(*(getattr(bank, field).ctypes.data for field in engine.FIELDS))
    due = {}
    gates = {}
    for _ in range(2 * cycles):
        error = engine.native().advance(ctypes.byref(view), opening.sink, opening.bea, 3 * cycles, False, 1)
        if error:
            raise RuntimeError(f"Native service failed with code {error}")
        for bit, threshold in zip((2, 4), question_credits, strict=True):
            if bit not in gates and bank.credit[0] >= threshold:
                gates[bit] = int(bank.credit[0])
                bank.mask[0] |= bit
            if bank.mask[target] & bit and bit not in due:
                due[bit] = int(bank.credit[target]) + (int(degree[target]) if kind == "wait" else 0)
            if bit in due and bank.credit[target] >= due[bit] and kind != "mute":
                bank.mask[target] |= 4 * bit
    assert bank.stock.sum() == budget.sum() and (bank.stock >= 0).all()
    if kind not in ("starved", "stock-four"):
        assert (bank.sent[opening.active] == cycles).all()
        assert np.array_equal(bank.credit, cycles * degree)

    @cache
    def events(station):
        # [local journal version, receive?, own credit, door/slot, peer,
        # directed ticket ordinal, packet mask]
        date = 0
        count = [0] * 6
        book = []
        for version, w in enumerate(bank.words(station).tolist(), 1):
            op = w & 7
            incoming = op >= 3
            date += incoming
            count[op] += 1
            slot = op - 3 if incoming else op
            peer = int((opening.priority if incoming else opening.near)[station, slot])
            book.append([version, incoming, date, slot, peer, count[op], w >> 3])
        return book

    def ancestry(bit, origin, destination):
        chain = []
        station = destination
        while station != origin:
            receive = first(events(station), bit, True)
            if receive is None:
                assert not chain
                return []
            sender, ordinal, mask = receive[4:]
            issue = next(e for e in events(sender) if not e[1] and e[4:6] == [station, ordinal])
            assert issue[-1] == mask
            if chain:
                assert receive[0] < chain[-1][3]
            # sender, receiver, sender side, sender version & date, receiver
            # slot, receiver version & date, directed ordinal, mask
            chain.append([sender, station, issue[3], issue[0], issue[2], receive[3], receive[0], receive[2], ordinal, mask])
            station = sender
        return list(reversed(chain))

    def local_book(station):
        return dict(station=station, degree=int(degree[station]), near=opening.near[station].tolist(),
                    priority=opening.priority[station].tolist(), words=bank.words(station).tobytes().hex())

    chains = {str(bit): ancestry(bit, 0 if bit < 8 else target, target if bit < 8 else 0)
              for bit in (2, 4, 8, 16)}
    row = dict(level=opening.level, condition=kind, distance=paths[target],
               caller=local_book(0), responder=local_book(target), chains=chains)
    if include_relays:
        # The observer at each relay dates the TWO questions, even if the
        # second reply has yet to reach 0 at the end of the acquisition.
        measured = {station for chain in chains.values() for hop in chain for station in hop[:2]}
        enrolled = measured.copy()
        for station in measured - {0}:
            for bit in (2, 4):
                for hop in ancestry(bit, 0, station):
                    enrolled.update(hop[:2])
        row["relayBooks"] = {str(station): local_book(station) for station in sorted(enrolled)}
    return row


def acquire():
    return [case(level, kind) for level in range(1, 6)
            for kind in ("prompt", "wait", "priority", "mute", "two-payer", "starved")]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    observations = acquire()
    ablation = [case(level, "stock-four") for level in range(1, 6)]
    ablation.extend(case(level, "stock-four", seed) for level in (4, 5) for seed in range(4))
    for rows, path in ((observations, ARCHIVE), (ablation, FOUR_ARCHIVE)):
        if args.write:
            path.write_bytes(gzip.compress(json.dumps(rows, separators=(",", ":")).encode(), mtime=0))
        else:
            assert rows == json.loads(gzip.decompress(path.read_bytes()))
    print(f"{len(observations)} controlled preparations and {len(ablation)} four-unit ablations verified")
