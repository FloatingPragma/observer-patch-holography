"""Publish only the local predecessors of Ada's 82nd incoming payment."""

from collections import defaultdict, deque
import argparse
import base64
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from engine import Settlement  # noqa: E402
from opening import prepare  # noqa: E402

CUTOFF = 82


def capture(reverse, work_backwards=False, single_writer=False):
    a = prepare(4, reverse_priority=reverse)
    if single_writer:
        h = 2 * 224 + 1
        peers = [p for p in a.priority[h] if p >= 0]
        a.priority[h, : len(peers)] = peers[::-1]
    lab = Settlement(a)
    while lab.credit[0] < CUTOFF:
        lab.advance(1, reverse=work_backwards)
    assert not lab.settled
    # The current tape end only bounds a raw read. No final state, clock,
    # priority flag or sweep number is placed in the exported record.
    reciprocal = np.full(a.near.shape, -1, dtype=int)
    for i, p in zip(*np.nonzero(a.active[:, None] & (a.near != a.sink)), strict=True):
        j = a.near[i, p]
        reciprocal[i, p] = np.flatnonzero(a.near[j] == i).item()

    raw = {}
    next_scan = defaultdict(int)
    outgoing = defaultdict(list)

    def book(h):
        if h not in raw:
            words = lab.words(h).copy()
            ops = words & 7
            for slot, j in enumerate(a.priority[h]):
                if j >= 0:
                    physical = np.flatnonzero(a.near[h] == j).item()
                    words[ops == 3 + slot] = (
                        (words[ops == 3 + slot] & 248) + 3 + physical
                    )
            raw[h] = bytes(words)
        return raw[h]

    def sending_version(h, p, occurrence):
        versions = outgoing[h, p]
        w = book(h)
        while len(versions) < occurrence:
            index = next_scan[h]
            code = w[index] & 7
            if code < 3:
                outgoing[h, code].append(index + 1)
            next_scan[h] += 1
        return versions[occurrence - 1]

    w = book(0)
    ada_version = [i for i, v in enumerate(w, 1) if v & 7 >= 3][CUTOFF - 1]
    needed = {0: ada_version}
    scanned = defaultdict(int)
    incoming = defaultdict(int)
    active = deque([0])
    while active:
        h = active.popleft()
        stop = needed[h]
        for v in book(h)[scanned[h] : stop]:
            side = (v & 7) - 3
            if side < 0:
                continue
            incoming[h, side] += 1
            sender = int(a.near[h, side])
            ver = sending_version(sender, int(reciprocal[h, side]), incoming[h, side])
            if ver > needed.get(sender, 0):
                needed[sender] = ver
                active.append(sender)
        scanned[h] = stop
    # Physical door order, known opening label, finite journal prefix. Compact
    # triangle/lane IDs on this entire level are 2*triangle + lane.
    return {
        "ada": 0,
        "bea": a.bea,
        "throughAdaCredit": CUTOFF,
        "homes": {
            str(h): [
                int(a.mask[h]),
                [int(x) if x != a.sink else -1 for x in a.near[h]],
                base64.b64encode(book(h)[: needed[h]]).decode(),
            ]
            for h in sorted(needed)
        },
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    p.add_argument("--reverse-work", action="store_true")
    args = p.parse_args()
    for label in ("ordinary", "reversed", "writer"):
        observed = capture(label == "reversed", args.reverse_work, label == "writer")
        if label == "ordinary":
            base = observed["homes"]
        if label == "writer":
            changed = observed["homes"]
            observed = {
                "replace": {h: v for h, v in changed.items() if base.get(h) != v},
                "remove": [h for h in base if h not in changed],
            }
        data = json.dumps(observed, separators=(",", ":")).encode()
        path = HERE / (label + ".json.gz")
        if args.verify:
            assert gzip.decompress(path.read_bytes()) == data
        else:
            path.write_bytes(gzip.compress(data, mtime=0))
        print(path.name, len(data), flush=True)


if __name__ == "__main__":
    main()
