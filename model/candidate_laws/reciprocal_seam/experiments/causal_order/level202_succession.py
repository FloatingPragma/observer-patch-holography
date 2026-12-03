"""Count ordered endpoint comparisons on the sealed Level 202 primary batch.

Usage: python level202_succession.py BUFFERED_REPLAY --output result.json
Addresses in witnessed events are offsets from the common base. The retained
halo and the induced subgraph on reporting-core seams are audited separately.


Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
import argparse
from hashlib import file_digest
import json
from pathlib import Path

import numpy as np

from level202_primary import HASHES, require


KEY_SHA = "807875cfdfc503b7834d8258b582cc625dd27508cc83ab737cf6022a98977df8"
EXTERIOR = np.iinfo(np.uint32).max


class PrimaryBatch:
    def __init__(self, folder):
        for name, expected in {**HASHES, "keys.u64": KEY_SHA}.items():
            with (folder / name).open("rb") as data:
                require(file_digest(data, "sha256").hexdigest() == expected, f"Input digest: {name}")
        self.summary = json.loads((folder / "summary.json").read_text())
        self.geometry = json.loads((folder / "geometry.json").read_text())
        n = self.n = self.summary["owners_including_halo"]
        def read(name, dtype, shape):
            return np.memmap(folder / name, mode="r", dtype=dtype, shape=shape)
        self.rows = read("rows.u8", "u1", (n, 48))
        self.depth = self.rows[:, 8:14].view("<u2")
        self.graph = read("neighbors.u32", "<u4", (n, 3))
        self.back = read("reverse.u8", "u1", (n, 3))
        self.core = read("core-mask.u8", "u1", (n,))
        self.keys = read("keys.u64", "<u8", (n,))

    def ordered_seams(self):
        upper = self.summary["max_dependency_depth"]
        bins = [[] for _ in range(upper + 1)]
        for start in range(0, self.n, 200_000):
            ids = np.arange(start, min(start + 200_000, self.n), dtype=np.uint32)
            local_depth = self.depth[ids]
            for s, t in ((0, 1), (0, 2), (1, 2)):
                require((local_depth[:, s] != local_depth[:, t]) | (local_depth[:, s] == 0)
                        | (local_depth[:, s] == 65535), "Tied enrolled comparisons at one owner")
            for slot in range(3):
                b = self.graph[ids, slot]
                eligible = (ids < b) & (b != EXTERIOR) & (local_depth[:, slot] > 0)
                a, b = ids[eligible], b[eligible]
                back = self.back[a, slot]
                d = self.depth[a, slot]
                require((back < 3) & (d <= upper), "Invalid slot or depth")
                require((self.graph[b, back] == a) & (self.back[b, back] == slot)
                        & (self.depth[b, back] == d), "Peer adjacency or Book record disagreement")
                left, right = self.rows[a, 4 + slot], self.rows[b, 4 + back]
                require((left >> 4 == right >> 4) & (left >> 4 <= 1)
                        & (left & 3 == ((right >> 2) & 3)) & (right & 3 == ((left >> 2) & 3))
                        & (self.rows[a, 7] >> slot & self.rows[b, 7] >> back & 1 == 1),
                        "Missing enrollment or disagreement in endpoint receipt")
                order = np.argsort(d, kind="stable")
                codes = (3 * a + slot)[order]
                ends = np.cumsum(np.bincount(d, minlength=upper + 1))
                for q in range(1, upper + 1):
                    if ends[q] > ends[q - 1]:
                        bins[q].append(codes[ends[q - 1]:ends[q]])
        return [np.concatenate(v) if v else np.empty(0, np.uint32) for v in bins]

    def endpoints(self, codes):
        a, slot = np.divmod(codes, 3)
        return a, slot, self.graph[a, slot]

    def seam_record(self, a, slot):
        b = int(self.graph[a, slot])
        back = int(self.back[a, slot])
        return [int(self.keys[a]), int(self.keys[b]), int(slot), back,
                int(self.depth[a, slot]), int(self.rows[a, 4 + slot]), int(self.rows[b, 4 + back])]


def census(batch, bins, core_only):
    last = np.zeros(batch.n, np.uint8)
    at_slot = np.zeros((batch.n, 3), np.uint8)
    hist = np.zeros(len(bins), np.int64)
    max_height = 0
    witness_tip = None
    for codes in bins[1:]:
        a, slot, b = batch.endpoints(codes)
        if core_only:
            use = (batch.core[a] == 1) & (batch.core[b] == 1)
            a, slot, b = a[use], slot[use], b[use]
        if not len(a):
            continue
        h = 1 + np.maximum(last[a], last[b])
        last[a] = last[b] = h
        at_slot[a, slot] = at_slot[b, batch.back[a, slot]] = h
        hist += np.bincount(h, minlength=len(hist))
        best = int(h.max())
        if best > max_height:
            i = int(np.argmax(h))
            witness_tip = int(a[i]), int(slot[i])
            max_height = best

    a, slot = witness_tip
    chain = []
    owners = set()
    for expected in range(max_height, 0, -1):
        cur = int(batch.depth[a, slot])
        b = int(batch.graph[a, slot])
        owners.update((a, b))
        chain.append(batch.seam_record(a, slot))
        if expected == 1:
            break
        for home in (a, b):
            choices = [s for s in range(3) if 0 < batch.depth[home, s] < cur and at_slot[home, s] > 0]
            if choices:
                previous = max(choices, key=lambda s: batch.depth[home, s])
                if at_slot[home, previous] == expected - 1:
                    a, slot = home, previous
                    break
        else:
            raise ValueError("Unwitnessed local step")
    chain.reverse()
    return {"enrolled_comparisons": int(hist.sum()), "maximum_seam_events": max_height,
            "maximum_seam_to_seam_steps": max_height - 1, "witness_distinct_owners": len(owners),
            "witness_strict_events": sum((row[5] >> 4) == 1 for row in chain),
            "witness_all_endpoints_core": all(batch.core[a] == 1 for a in owners),
            "height_histogram_from_one": hist[1:max_height + 1].tolist(),
            "witness": chain}


def run(folder):
    batch = PrimaryBatch(folder)
    bins = batch.ordered_seams()
    result = {"release": "20261201-coupled-v2", "seed": batch.summary["seed"],
              "address_base": batch.geometry["address_base"],
              "input_sha256": {**HASHES, "keys.u64": KEY_SHA},
              "relation": "Consecutive mutually enrolled seam comparisons encountered by each owner, ordered by its agreed Book depths. A chain may switch owners at a shared seam. Preparation adds one edge before the first event. Abstentions have only preparation parents and cannot lengthen a chain.",
              "witness_columns": ["left_key_offset", "right_key_offset", "left_slot", "right_slot",
                                  "book_depth", "left_receipt_byte", "right_receipt_byte"],
              "receipt_encoding": "High nibble 0 = quiet, 1 = strict. Lower bits 0-1 = self pre-load, 2-3 = peer pre-load.",
              "buffered": census(batch, bins, False), "core_core": census(batch, bins, True)}
    require(result["buffered"]["enrolled_comparisons"] ==
            batch.summary["quiet_all_owners"] + batch.summary["strict_all_owners"], "Buffered count")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(args.folder), indent=2) + "\n")
