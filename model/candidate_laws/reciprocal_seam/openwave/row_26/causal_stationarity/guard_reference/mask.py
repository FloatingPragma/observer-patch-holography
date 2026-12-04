"""Recover a sharp orientation reference from the owners' orientation-blind guards."""

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
RELEASE = "20261203-electric-seams-v1"
CAMERA_SHA = "b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4"
CAMERA_URL = "https://ldc.floatingpragma.ai/LSS/data/player-electric/face.json"
MATERIAL_SHA = "ac7fd5a465c7db7dba96cd9bba65faa86b1dd4cee0568c6dfcdf692f71af6317"


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


@dataclass(frozen=True)
class Fibre:
    # Each extreme's bit is root_bit[component[i]] XOR offset[i].
    component: tuple
    offset: tuple
    dimension: int

    def pair_weights(self, a, b):
        """Relative weights in order 00, 01, 10, 11 for named extreme ends."""
        check(self.component[a] >= 0 and self.component[b] >= 0, "A named end is single")
        if self.component[a] != self.component[b]:
            return (1, 1, 1, 1)
        if self.offset[a] == self.offset[b]:
            return (1, 0, 0, 1)
        return (0, 1, 1, 0)


def _solve(mask, edges):
    neighbors = [[] for _ in mask]
    for a, b, flip in edges:
        neighbors[a].append((b, flip))
        neighbors[b].append((a, flip))
    roots = [-1] * len(mask)
    offsets = [0] * len(mask)
    dimension = 0
    for root, extreme in enumerate(mask):
        if not extreme or roots[root] >= 0:
            continue
        dimension += 1
        roots[root] = root
        stack = [root]
        while stack:
            a = stack.pop()
            for b, flip in neighbors[a]:
                value = offsets[a] ^ flip
                if roots[b] >= 0:
                    check(offsets[b] == value, "Inconsistent guard cycle")
                else:
                    roots[b], offsets[b] = root, value
                    stack.append(b)
    return Fibre(tuple(roots), tuple(offsets), dimension)


def conditioned_fibre(n, contacts, mask, strict):
    """All sign assignments yielding the specified ordinary sharp guard transcript."""
    mask = tuple(mask)
    check(len(mask) == n, "Wrong mask width")
    live = list(mask)
    edges = []
    for (a, b), birth in zip(contacts, strict, strict=True):
        check(0 <= a < n and 0 <= b < n and a != b, "Invalid native contact")
        check(birth in (False, True), "Invalid guard outcome")
        if live[a] and live[b]:
            edges.append((a, b, int(birth)))
        elif birth:
            raise ValueError("A strict guard has a single end")
        if birth:
            live[a] = live[b] = False
    return _solve(mask, edges)


def pair_census(fibre, births, pinned=()):
    """Count all distinct birth pairs, orienting each toward its larger address."""
    by_component = defaultdict(list)
    for a, b in births:
        check(a < b and fibre.pair_weights(a, b) == (0, 1, 1, 0), "Invalid birth orientation")
        if fibre.component[a] not in pinned:
            by_component[fibre.component[a]].append(a)
    same = opposite = 0
    for ends in by_component.values():
        for a, b in combinations(ends, 2):
            if fibre.offset[a] == fibre.offset[b]:
                same += 1
            else:
                opposite += 1
    count = sum(map(len, by_component.values()))
    return {
        "births": count,
        "components_by_birth_count": dict(sorted(Counter(map(len, by_component.values())).items())),
        "independent_pairs": count * (count - 1) // 2 - same - opposite,
        "forced_equal_pairs": same,
        "forced_opposite_pairs": opposite,
    }


def sphere(record, manifest):
    source = LAW / "runs" / record["archive"]
    check(sha256(source.read_bytes()).hexdigest() == record["archive_sha256"], "Wrong sphere archive")
    with np.load(source, allow_pickle=False) as data:
        peers, backs, rows = data["neighbors"], data["reverse"], data["primary_rows"]
        check(int(data["seed"]) == record["seed"], "Wrong sphere seed")
    check(sha256(rows.tobytes()).hexdigest() == record["primary_rows_sha256"], "Wrong material rows")
    loads = rows[:, 0].tolist()
    events = []
    for a, neighbors in enumerate(peers.tolist()):
        used = set()
        for s, b in enumerate(neighbors):
            t = int(backs[a, s])
            check(int(peers[b, t]) == a and int(backs[b, t]) == s, "Nonreciprocal sphere port")
            word = int(rows[a, 4 + s])
            other = (word & 240) | (word & 3) << 2 | (word >> 2 & 3)
            check(int(rows[b, 4 + t]) == other, "Inconsistent sphere receipts")
            rank = int.from_bytes(rows[a, 8 + 2*s:10 + 2*s], "little")
            check(rank == int.from_bytes(rows[b, 8 + 2*t:10 + 2*t], "little"), "Rank mismatch")
            if word >> 4 == 3:
                check(rank == 0, "Abstention with an enrolled rank")
                continue
            check(word >> 4 in (0, 1) and rank > 0 and rank not in used, "Invalid local guard order")
            used.add(rank)
            if a < b:
                events.append((rank, a, b, word))
    events.sort()
    contacts = [(a, b) for _, a, b, _ in events]
    strict = [w >> 4 for _, _, _, w in events]
    mask = [x != 1 for x in loads]
    fibre = conditioned_fibre(len(loads), contacts, mask, strict)
    # Independent forward check against every recorded signed pre-load and final load.
    live = loads.copy()
    for _, a, b, word in events:
        actual = abs(live[a] - live[b]) == 2
        check(word == (actual << 4 | live[b] << 2 | live[a]), "Forward native guard mismatch")
        if actual:
            live[a] = live[b] = 1
    check(live == rows[:, 1].tolist(), "Wrong settled stock")
    for i, root in enumerate(fibre.component):
        if root >= 0:
            check(loads[i] // 2 == (loads[root] // 2 ^ fibre.offset[i]), "Sign differs on sphere")
    births = [contact for contact, flag in zip(contacts, strict) if flag]
    return {
        "run": f"level{record['level']}", "manifest_sha256": manifest,
        "archive": record["archive"], "archive_sha256": record["archive_sha256"],
        "primary_rows_sha256": record["primary_rows_sha256"], "seed": record["seed"],
        "owners": len(loads), "mutual_contacts": len(contacts), "extreme_stocks": sum(mask),
        "log2_sign_completions": fibre.dimension, **pair_census(fibre, births),
    }


def camera(packet, manifest):
    """Use only the two pre-load masks and guard bit to extract the camera graph."""
    check(sha256(packet).hexdigest() == CAMERA_SHA, "Wrong face camera")
    source = json.loads(packet)
    check((source["release"], source["run"], source["material_sha256"]) ==
          (RELEASE, "level202-r3000", MATERIAL_SHA), "Wrong camera provenance")
    rows = {r[0]: r for r in source["nodes"]}
    keys = sorted(rows)
    index = {k: i for i, k in enumerate(keys)}
    mask = [False] * len(keys)
    loads = {}
    edges, births, boundary = [], [], set()
    for a, r in rows.items():
        ports = sorted((rank, s) for s, (rank, word) in enumerate(zip(r[7], r[6]))
                       if word >> 4 != 3)
        if not ports:
            continue
        check(ports[0][0] > 0 and len({d for d, _ in ports}) == len(ports), "Invalid camera ranks")
        live = r[6][ports[0][1]] & 3
        loads[a] = live
        mask[index[a]] = live != 1
        for rank, s in ports:
            b, t, word = r[4][s], r[5][s], r[6][s]
            own, peer, strict = word & 3, word >> 2 & 3, word >> 4
            check(own == live and max(own, peer) <= 2 and strict == (abs(own-peer) == 2),
                  "Invalid sharp native comparison")
            if strict:
                live = 1
            if b is not None:
                other = rows[b]
                check(other[4][t] == a and other[5][t] == s and other[7][t] == rank and
                      other[6][t] == (strict << 4 | own << 2 | peer), "Nonreciprocal camera record")
            if own != 1 and peer != 1:
                if b is None:
                    boundary.add(index[a])
                elif a < b:
                    edges.append((index[a], index[b], strict))
                    if strict:
                        births.append((index[a], index[b]))
    fibre = _solve(mask, edges)
    open_roots = {fibre.component[a] for a in boundary}
    for a in loads:
        i = index[a]
        if mask[i]:
            root = keys[fibre.component[i]]
            check(loads[a] // 2 == (loads[root] // 2 ^ fibre.offset[i]), "Sign differs in camera")
    original = json.loads((HERE.parents[2] / "row_19/two-collar-source.json").read_bytes())
    held = json.loads((HERE.parents[2] / "row_19/cofacial-work.json").read_bytes())
    check(original["runManifestSha256"] == held["archiveManifestSha256"] == manifest,
          "Different source manifest")
    sources = {"original": [(g["a"], g["b"]) for g in original["sourceGateways"]],
               "cofacial": [held["seamsInOrder"][i] for i in (0, 2)]}
    # Choose the lexicographically first closed coupled pair at each relative polarity.
    ancestry = defaultdict(list)
    for a, b in sorted(births):
        if fibre.component[a] not in open_roots:
            ancestry[fibre.component[a]].append((a, b))
    controls = defaultdict(list)
    for component_births in ancestry.values():
        for first, second in combinations(component_births, 2):
            equal = fibre.offset[first[0]] == fibre.offset[second[0]]
            controls["forced_equal" if equal else "forced_opposite"].append((first, second))
    for name, candidates in controls.items():
        sources[name] = [[keys[a], keys[b]] for a, b in min(candidates)]
    arms = {}
    for name, pairs in sources.items():
        a, b = [index[e[0]] for e in pairs]
        roots = {fibre.component[a], fibre.component[b]}
        check(not roots.intersection(open_roots), "Open constraint at the edge of camera")
        for u, v in pairs:
            check(tuple(sorted((index[u], index[v]))) in births, "Selected birth missing")
        # Re-run the *ordinary* guard on every binary preparation in these components.
        # Outside endpoints return their observed pre-loads on the common transcript.
        members = [keys[i] for i, root in enumerate(fibre.component) if root in roots]
        events = []
        for u in members:
            row = rows[u]
            for v, word, rank in zip(row[4], row[6], row[7], strict=True):
                if word >> 4 == 3 or (v in members and v < u):
                    continue
                events.append((rank, u, v, word))
        events.sort(key=lambda event: event[:2])
        word_counts = [0] * 4
        left, right = pairs[0][0], pairs[1][0]
        for bits in product(range(2), repeat=len(members)):
            initial = dict(zip(members, bits, strict=True))
            live = {k: 2 * bit for k, bit in initial.items()}
            for _, u, v, word in events:
                guarded = abs(live[u] - live.get(v, word >> 2 & 3)) == 2
                if guarded != (word >> 4):
                    break
                if guarded:
                    live[u] = 1
                    if v in live:
                        live[v] = 1
            else:
                word_counts[2 * initial[left] + initial[right]] += 1
        check(tuple(word_counts) == fibre.pair_weights(a, b), "Independent source reference differs")
        arms[name] = {
            "oriented_births": [list(e) for e in pairs],
            "components": [[keys[i] for i, k in enumerate(fibre.component) if k == root]
                           for root in sorted(roots)],
            "guard_constraints": [[keys[u], keys[v], parity] for u, v, parity in sorted(edges)
                                  if fibre.component[u] in roots],
            "conditional_relative_weights_00_01_10_11": list(fibre.pair_weights(a, b)),
            "forward_replay_input_assignments": 2 ** len(members),
            "forward_replay_accepted_counts_00_01_10_11": word_counts,
            "archived_left_endpoint_bits": [loads[keys[a]] // 2, loads[keys[b]] // 2],
        }
    return {
        "run": source["run"], "manifest_sha256": manifest, "camera_url": CAMERA_URL,
        "camera_sha256": CAMERA_SHA, "primary_rows_sha256": MATERIAL_SHA,
        "key_offset_base": source["key_offset_base"], "camera_owners": len(keys),
        "two_ended_births": len(births), "closed_birth_census": pair_census(fibre, births, open_roots),
        "arms": arms,
    }


def acquire(camera_path):
    deposit = json.loads((LAW / "runs/manifest.json").read_bytes())
    public = json.loads((LAW / "openwave/flux_settling_20261203/live-release-verification.json").read_bytes())
    check(deposit["release"] == public["release"] == RELEASE, "Different archive release")
    manifests = {r["run"]: r["manifest_sha256"] for r in public["runs"]}
    return {
        "release": RELEASE,
        "complete_spheres": [sphere(r, manifests[f"level{r['level']}"]) for r in deposit["runs"]
                             if r["level"] in (1, 2, 3, 4)],
        "level202": camera(camera_path.read_bytes(), manifests["level202-r3000"]),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--camera", type=Path, required=True, help="published face.json")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = json.dumps(acquire(args.camera), indent=2) + "\n"
    if args.verify:
        check(output == (HERE / "mask.json").read_text(), "Different orientation reference")
        print("Verified four sphere transcripts and the closed Level 202 birth comparisons.")
    else:
        print(output, end="")
