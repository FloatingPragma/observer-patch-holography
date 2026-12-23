"""The cap of a screen that the repair settles first, at any level.

    python -m model.candidate_laws.hinge.cap 4096 --rule hinge --seed 321 --out runs

The repair of a whole screen walks a tree from corner 0 and starts with the
corners farthest from it. Those surround corner 11, the corner opposite the
root, where five homes meet. Two facts, checked on every screen from Level 4
to Level 9 (`cap_check.py`), make that region computable by itself:

1. The tree depth of every corner is the deepest depth minus its hops to
   corner 11. The corners visited first are therefore the rings around
   corner 11: ring 0, then ring 1, and so on.
2. In coordinates fixed to corner 11, every corner's parent is given by one
   rule that does not change with the level (`Cap.parent`).

So the first rings of the sweep on a screen of Level L read and write only
signs inside the cap, and nothing that happens later changes them. A cap of
K rings is the same lattice on every screen with 2^L > K. Run on its own it
gives, for its opening, exactly the signs, the counts and the early receipts
that the complete screen gives there. `cap_check.py` holds a cap against
complete spheres sign for sign and integer for integer. A cap of K rings is
in this sense a slice of the Level 202 screen: the part of it that the
repair settles first.

What a cap run supplies itself: the opening signs. They are drawn from the
same SplitMix64 stream in the cap's own order of sides. The positions that
the numbering of a Level 202 screen would give those sides are not computed.

Receipts are kept only where the cap determines them. A word that enters
from outside the cap is unknown, and the unknown region grows inward by one
home a round. A home h hops inside keeps exact receipts for h rounds.

Corners: 0 is the centre. Ring i has 5i corners, numbered around the ring,
position p = sector·i + j. Homes: 5K², numbered ring by ring.
"""

import argparse
import hashlib
import json
import time
from array import array
from pathlib import Path

import numpy as np

from . import law


class Cap:
    def __init__(self, rings):
        K = self.rings = int(rings)
        assert K >= 2
        self.n_corners = 1 + 5 * K * (K + 1) // 2
        self.n_homes = 5 * K * K
        i = np.arange(1, K + 1, dtype=np.int64)
        # Homes with one corner on the inner ring and two on the outer ring.
        ring = np.repeat(i, 5 * i)
        q = np.arange(len(ring), dtype=np.int64) - np.repeat(5 * i * (i - 1) // 2, 5 * i)
        s, j = q // ring, q % ring
        outer = np.stack([self.corner(ring - 1, s * (ring - 1) + j), self.corner(ring, q), self.corner(ring, q + 1)], 1)
        outer_id = 5 * (ring - 1) ** 2 + s * (2 * ring - 1) + 2 * j
        # Homes with two corners on the inner ring and one on the outer ring.
        i2 = i[1:]
        ring2 = np.repeat(i2, 5 * (i2 - 1))
        q2 = np.arange(len(ring2), dtype=np.int64) - np.repeat(5 * (i2 - 1) * (i2 - 2) // 2, 5 * (i2 - 1))
        s2, j2 = q2 // (ring2 - 1), q2 % (ring2 - 1)
        inner = np.stack([self.corner(ring2 - 1, q2), self.corner(ring2, s2 * ring2 + j2 + 1), self.corner(ring2 - 1, q2 + 1)], 1)
        inner_id = 5 * (ring2 - 1) ** 2 + s2 * (2 * ring2 - 1) + 2 * j2 + 1
        self.homes = np.empty((self.n_homes, 3), dtype=np.int64)
        self.homes[outer_id] = outer
        self.homes[inner_id] = inner
        # Side k of a home runs from its corner k to its corner k+1. The neighbour holds the same side the other way.
        start = self.homes.ravel()
        end = np.roll(self.homes, -1, axis=1).ravel()
        self._key = start * self.n_corners + end
        self._order = np.argsort(self._key, kind="stable")
        self._sorted = self._key[self._order]
        self.twin = self._entry(end, start)  # -1 on the rim, where the neighbour lies outside the cap
        self.across = np.where(self.twin >= 0, self.twin // 3, -1).reshape(-1, 3)
        self.back = np.where(self.twin >= 0, self.twin % 3, -1).reshape(-1, 3)
        self.ring_of = np.zeros(self.n_corners, dtype=np.int64)
        self.ring_of[1:] = np.repeat(i, 5 * i)
        self.inner_corners = 1 + 5 * K * (K - 1) // 2  # corners of rings 0 to K-1: their whole ring of homes is in the cap

    @staticmethod
    def corner(ring, position):
        ring = np.asarray(ring, dtype=np.int64)
        around = np.maximum(5 * ring, 1)
        return np.where(ring == 0, 0, 1 + 5 * ring * (ring - 1) // 2 + np.asarray(position) % around)

    def _entry(self, start, end):
        """The entry 3·home+side whose side runs from corner `start` to corner `end`, or -1."""
        key = np.asarray(start) * self.n_corners + np.asarray(end)
        at = np.minimum(np.searchsorted(self._sorted, key), len(self._sorted) - 1)
        return np.where(self._sorted[at] == key, self._order[at], -1)

    def parent(self):
        """The corner each corner hands its disagreement to: one ring further out.

        The rule found on every complete screen from Level 4 to Level 9, in
        these coordinates. Sectors 0, 1, 2: position p goes to p + sector on
        the next ring, except the first corner of sectors 1 and 2, which goes
        to p + sector - 1. Sectors 3, 4: p goes to p + sector + 1. The centre
        goes to position 0 of ring 1. Corners of the last ring have their
        parent outside the cap (-1).
        """
        K = self.rings
        parent = np.full(self.n_corners, -1, dtype=np.int64)
        parent[0] = 1
        i = np.arange(1, K, dtype=np.int64)
        ring = np.repeat(i, 5 * i)
        p = np.arange(len(ring), dtype=np.int64) - np.repeat(5 * i * (i - 1) // 2, 5 * i)
        s, j = p // ring, p % ring
        shift = np.where(s >= 3, s + 1, np.where((j == 0) & (s >= 1), s - 1, s))
        parent[1 : 1 + len(ring)] = self.corner(ring + 1, s * (ring + 1) + j + (shift - s))
        return parent

    def sides(self):
        """One entry per side, in increasing entry number: the lower of the two, or the rim entry."""
        entries = np.arange(3 * self.n_homes)
        return entries[(self.twin < 0) | (self.twin > entries)]

    def opening(self, seed):
        """A sign for every side of the cap from the seed, read with opposite sign by the two homes."""
        a = self.sides()
        value = np.where(law.splitmix(seed, len(a)) >> np.uint64(63), -1, 1).astype(np.int8)
        signs = np.zeros(3 * self.n_homes, dtype=np.int8)
        signs[a] = value
        both = self.twin[a] >= 0
        signs[self.twin[a][both]] = -value[both]
        assert np.all(signs != 0)
        return signs.reshape(-1, 3)

    def target(self, rule):
        """The vote each corner is asked to reach: +1 everywhere, or -1 at six-home corners under the flat rule."""
        t = np.ones(self.n_corners, dtype=np.int8)
        if rule == "flat":
            t[1:] = -1
        else:
            assert rule == "hinge"
        return t

    def votes(self, signs):
        """The product of the signs around every corner whose ring lies in the cap."""
        minus = np.bincount(self.homes.ravel(), weights=(signs < 0).ravel(), minlength=self.n_corners)
        return np.where(minus.astype(np.int64) % 2, -1, 1).astype(np.int8)[: self.inner_corners]

    def settle(self, signs, target):
        """The repair, one corner at a time, ring 0 first.

        Each corner's vote is read from the signs as they stand. A corner
        that misses its target reverses the side toward its parent, which
        both homes of that side read, and each of the two homes adds one to
        its count. Corners of one ring do not touch each other's votes, so
        their order within the ring changes no sign and no count.
        """
        n = self.inner_corners
        flat = self.homes.ravel()
        by_corner = np.argsort(flat, kind="stable")
        first = np.searchsorted(flat[by_corner], np.arange(n + 1))
        parent = self.parent()
        toward = self._entry(np.arange(n), parent[:n])
        assert np.all(toward >= 0) and np.all(self.twin[toward] >= 0)
        table = array("b", signs.astype(np.int8).tobytes())
        ring_entries = array("q", by_corner[: first[n]].astype(np.int64).tobytes())
        first = array("q", first.astype(np.int64).tobytes())
        toward = array("q", toward.astype(np.int64).tobytes())
        twin = array("q", self.twin.astype(np.int64).tobytes())
        wanted = array("b", target[:n].astype(np.int8).tobytes())
        count = array("B", bytes([3]) * self.n_homes)
        written = array("q")
        for corner in range(n):
            vote = 1
            for at in range(first[corner], first[corner + 1]):
                vote *= table[ring_entries[at]]
            if vote != wanted[corner]:
                entry = toward[corner]
                other = twin[entry]
                table[entry] = -table[entry]
                table[other] = -table[other]
                count[entry // 3] += 1
                count[other // 3] += 1
                written.append(entry)
        settled = np.frombuffer(table, dtype=np.int8).reshape(-1, 3).copy()
        assert np.array_equal(self.votes(settled), target[:n])
        written = np.frombuffer(written, dtype=np.int64)
        return settled, (written // 3, written % 3), np.frombuffer(count, dtype=np.uint8).astype(np.int64)

    def hops(self, homes, limit):
        """Hops from a set of homes, counted through sides, up to `limit`. -1 beyond."""
        d = np.full(self.n_homes, -1, dtype=np.int32)
        front = np.unique(np.asarray(homes, dtype=np.int64))
        d[front] = 0
        for r in range(1, limit + 1):
            nxt = self.across[front].ravel()
            nxt = np.unique(nxt[nxt >= 0])
            nxt = nxt[d[nxt] < 0]
            if not len(nxt):
                break
            d[nxt] = r
            front = nxt
        return d

    def around(self, corner, hops):
        """The homes within `hops` of the homes that touch a corner."""
        touching = np.nonzero((self.homes == corner).any(axis=1))[0]
        d = self.hops(touching, hops)
        return np.nonzero(d >= 0)[0]


def wave(cap, signs, deposits, group, rounds, folder, progress=0):
    """Exact receipts of a group of homes for `rounds` rounds, one home at a time.

    Round t needs the homes within rounds - t hops of the group. Every one of
    them must lie in the cap with all three neighbours, so no word from
    outside enters a kept receipt.
    """
    clock = time.time()
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    group = np.unique(np.asarray(group, dtype=np.int64))
    d = cap.hops(group, rounds)
    members = np.nonzero(d >= 0)[0]
    members = members[np.argsort(d[members], kind="stable")]  # by hops, then by home number
    reach = d[members]
    within = np.searchsorted(reach, np.arange(rounds + 2))  # within[r] = members with fewer than r hops
    assert np.all(cap.across[members[: within[rounds]]] >= 0), "the cone leaves the cap: use more rings or fewer rounds"
    local = np.full(cap.n_homes, -1, dtype=np.int64)
    local[members] = np.arange(len(members))
    neighbour = cap.across[members]
    arrives = np.where(neighbour >= 0, 3 * local[np.maximum(neighbour, 0)] + cap.back[members], -1)
    arrives[(neighbour >= 0) & (local[np.maximum(neighbour, 0)] < 0)] = -1
    arrives_at = arrives.ravel().tolist()
    sign = signs[members].ravel().tolist()
    words = [int(q) for q in deposits[members].tolist() for _ in range(3)]
    parity = [q & 1 for q in words]
    kept = 3 * len(group)
    assert np.array_equal(members[: len(group)], group)
    np.save(folder / "observers.npy", group.astype(np.int32))
    widths, offsets = [], []
    with open(folder / "words.bin", "wb") as out:
        for t in range(rounds + 1):
            valid = 3 * int(within[rounds - t + 1])  # receipts of homes within rounds - t hops are exact
            receipts = words[:kept]
            width = max(1, (max(abs(q) for q in receipts).bit_length() + 8) // 8)
            offsets.append(out.tell())
            widths.append(width)
            out.write(b"".join(q.to_bytes(width, "little", signed=True) for q in receipts))
            if t % 2 == 0:
                assert all(words[x] & 1 == parity[x] for x in range(valid)), f"lane parity fails at round {t}"
            if progress and t % progress == 0:
                print(json.dumps(dict(round=t, homes=valid // 3, bits=max(abs(q) for q in receipts).bit_length(), seconds=round(time.time() - clock, 1))), flush=True)
            if t < rounds:
                keep = 3 * int(within[rounds - t])  # the homes whose next receipts are still exact
                new = [0] * keep
                for x in range(0, valid, 3):
                    a, b, c = words[x], words[x + 1], words[x + 2]
                    twice = 2 * (a + b + c)
                    to = arrives_at[x]
                    if 0 <= to < keep:
                        answer = twice - 3 * a
                        new[to] = answer if sign[x] > 0 else -answer
                    to = arrives_at[x + 1]
                    if 0 <= to < keep:
                        answer = twice - 3 * b
                        new[to] = answer if sign[x + 1] > 0 else -answer
                    to = arrives_at[x + 2]
                    if 0 <= to < keep:
                        answer = twice - 3 * c
                        new[to] = answer if sign[x + 2] > 0 else -answer
                words = new
    (folder / "words.json").write_text(json.dumps(dict(
        rounds=rounds, observers=len(group), integers_per_round=kept, byte_order="little", signed=True,
        bytes_per_integer=widths, offset_of_round=offsets,
        order="round, then observer in the order of observers.npy, then side number 0, 1, 2",
    )))
    return dict(observers=len(group), rounds=rounds, homes_in_first_round=len(members), seconds=round(time.time() - clock, 1))


def groups(cap, rounds_centre, rounds_far):
    """The kept homes: around the centre, and around four corners far from it."""
    K = cap.rings
    chosen = {}
    for name, (sector, ring, j) in dict(a=(0, K // 4, 0), b=(1, K // 2, K // 4), c=(3, (3 * K) // 4, K // 4), d=(2, K // 8, K // 16)).items():
        if rounds_far and ring + rounds_far // 2 + 8 < K and ring > rounds_far // 2 + 8:
            chosen[f"far-{name}"] = (int(Cap.corner(ring, sector * ring + j)), 4, rounds_far)
    chosen["centre"] = (0, min(6, K // 8), rounds_centre)
    return {name: (cap.around(corner, hops), rounds) for name, (corner, hops, rounds) in chosen.items()}


def run(rings, seed, rule, out, rounds_centre, rounds_far=0, progress=0):
    clock = time.time()
    cap = Cap(rings)
    folder = Path(out) / f"cap-{rings:05d}" / f"{rule}-{seed}"
    folder.mkdir(parents=True, exist_ok=True)
    first = cap.opening(seed)
    target = cap.target(rule)
    wrong_before = int(np.count_nonzero(cap.votes(first) != target[: cap.inner_corners]))
    signs, (h, k), deposits = cap.settle(first, target)
    reversals = deposits - 3
    summary = dict(
        law="hinge", rule=rule, cap_rings=rings, seed=seed, repair="one corner at a time, ring 0 first",
        homes=cap.n_homes, corners_repaired=cap.inner_corners, corners_off_target_before=wrong_before,
        corners_off_target_after=int(np.count_nonzero(cap.votes(signs) != target[: cap.inner_corners])),
        reversed_sides=int(len(h)), homes_by_reversals=np.bincount(reversals, minlength=3).tolist(),
        odd_homes=int((reversals % 2 == 1).sum()), settle_seconds=round(time.time() - clock, 1),
    )
    np.save(folder / "opening.npy", first)
    np.save(folder / "signs.npy", signs)
    np.save(folder / "reversed.npy", np.stack([h, k], 1).astype(np.int32))
    np.save(folder / "deposits.npy", deposits.astype(np.uint8))
    print(json.dumps(summary), flush=True)
    summary["groups"] = {}
    for name, (homes, rounds) in groups(cap, rounds_centre, rounds_far).items():
        summary["groups"][name] = wave(cap, signs, deposits, homes, rounds, folder / name, progress)
        print(json.dumps({name: summary["groups"][name]}), flush=True)
    summary.update(wave="one home at a time, Python integers of unlimited size", floating_point_used=False, seconds=round(time.time() - clock, 1))
    digests = {}
    for path in sorted(p for p in folder.rglob("*") if p.is_file() and p.name not in ("summary.json", "manifest.json") and "analysis" not in p.parts):
        digest = hashlib.sha256()
        with open(path, "rb") as f:
            for block in iter(lambda: f.read(1 << 22), b""):
                digest.update(block)
        digests[str(path.relative_to(folder))] = dict(bytes=path.stat().st_size, sha256=digest.hexdigest())
    (folder / "summary.json").write_text(json.dumps(summary, indent=1))
    (folder / "manifest.json").write_text(json.dumps(dict(run=f"hinge/cap-{rings:05d}/{rule}-{seed}", files=digests), indent=1))
    return summary


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("rings", type=int)
    p.add_argument("--seed", type=int, default=321)
    p.add_argument("--rule", default="hinge", choices=("hinge", "flat"))
    p.add_argument("--out", default="runs")
    p.add_argument("--rounds", type=int, help="rounds kept at the centre")
    p.add_argument("--far-rounds", type=int, default=0)
    p.add_argument("--progress", type=int, default=0)
    a = p.parse_args()
    rounds = a.rounds or 2 * (a.rings - 12)
    print(json.dumps(run(a.rings, a.seed, a.rule, a.out, rounds, a.far_rounds, a.progress), indent=1))
