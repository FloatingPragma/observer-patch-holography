"""Local occupation rule and signed record tests for the three grant-15 preparations."""

from collections import Counter, defaultdict
import numpy as np


class OccupationCircuit:
    def __init__(self, mesh, settled):
        self.mesh = mesh
        self.sink = int(mesh.sink)
        self.credit = settled.credit.copy()
        self.debit = settled.debit.copy()
        self.sent = settled.sent.copy()
        self.ready = mesh.hand.copy()
        self.mask = mesh.mask.copy()
        self.lane = int(settled.progress[0]) % 2
        assert (settled.stock[mesh.active] == 1).all()
        # All future firing decisions are functions of earlier local records.
        for site in np.flatnonzero(mesh.active):
            b = settled.tape[settled.start[site] : settled.start[site + 1]]
            outgoing = b[(b & 7) < 3]
            assert len(outgoing)
            self.ready[site] = (int(outgoing[-1] & 7) + 1) % 3
            incoming = b[(b & 7) >= 3] >> 3
            self.mask[site] |= np.bitwise_or.reduce(incoming, initial=0)
        assert np.array_equal(self.ready[mesh.active], settled.hand[mesh.active])
        assert np.array_equal(self.mask[mesh.active], settled.mask[mesh.active])
        self.number = Counter()

    def release(self, sources, mode=None):
        assert not self.number
        self.number.update(sources)
        funded = len(sources)
        collected = 0
        events = []
        trigger = None
        idle = 0
        while idle < 2:
            sends = []
            transfers = 0
            for site in sorted(h for h in self.number if h % 2 == self.lane):
                for _ in range(min(3, self.number[site])):
                    door = int(self.ready[site])
                    dest = int(self.mesh.near[site, door])
                    self.sent[site, door] += 1
                    self.debit[site] += 1
                    key = (site, door, int(self.sent[site, door]))
                    word = int(self.mask[site]) * 8 + door
                    before = self.number[site]
                    self.number[site] -= 1
                    self.ready[site] = (door + 1) % 3
                    transfers += 1
                    if mode:
                        events.append(
                            (
                                key + (0,),
                                site,
                                int(self.debit[site] + self.credit[site]),
                                int(self.credit[site]),
                                word,
                                before,
                                before - 1,
                            )
                        )
                    if dest == self.sink:
                        collected += 1
                    else:
                        (slot,) = np.flatnonzero(self.mesh.priority[dest] == site)
                        sends.append((dest, int(slot), key, word >> 3))
                if self.number[site] == 0:
                    del self.number[site]
            for dest, slot, key, mask in sorted(sends):
                self.credit[dest] += 1
                before = self.number[dest]
                self.number[dest] += 1
                self.mask[dest] |= mask
                if mode:
                    events.append(
                        (
                            key + (1,),
                            dest,
                            int(self.credit[dest] + self.debit[dest]),
                            int(self.credit[dest]),
                            8 * mask + 3 + slot,
                            before,
                            before + 1,
                        )
                    )
            # Native one-shot appointment, tested solely on 19's first paid door to 8.
            if mode and trigger is None:
                triggers = [
                    key for dest, slot, key, _ in sends if (key[0], dest) == (19, 8)
                ]
                if triggers:
                    (trigger,) = triggers
                    if mode != "withheld":
                        self.number[{"funded": 19, "mixed": 8}[mode]] += 1
                        funded += 1
            assert sum(self.number.values()) + collected == funded
            idle = idle + 1 if transfers == 0 else 0
            self.lane = 1 - self.lane
        assert not self.number and funded == collected
        return events, trigger, collected


def local_books(initial, events):
    records = defaultdict(bytearray)
    for _, site, _, _, word, _, _ in events:
        records[site].append(word)
    return {
        str(u): dict(
            credit=int(initial.credit[u]),
            debit=int(initial.debit[u]),
            sent=initial.sent[u].tolist(),
            near=initial.mesh.near[u].tolist(),
            priority=initial.mesh.priority[u].tolist(),
            words=b.hex(),
        )
        for u, b in records.items()
    }


def local_basis_gates():
    # Sharp labels only. The two occupation exchange maps are mutual inverses
    # on their conditioned input subspaces; either uses a single occupied wire.
    pairs = [(i, h) for i in range(3) for h in range(3)]
    swap = {(i, h): (h, i) for i, h in pairs}
    assert set(swap.values()) == set(pairs)
    assert all(swap[swap[key]] == key for key in pairs)
    for n in (1, 2):
        emitted = (n - 1, 1)
        assert sum(emitted) == n
        assert (emitted[0] + 1, emitted[1] - 1) == (n, 0)
    return swap


def reread(initial, native, events, trigger, mode):
    """Reconstruct occupations, opposite physical doors and local clocks from the original pages."""
    by_site = defaultdict(list)
    for entry in events:
        by_site[entry[1]].append(entry)
    nine = Counter()
    gate = local_basis_gates()
    outside = set()
    reciprocal = set()
    stations = defaultdict(set)
    max_number = 0
    consecutive = 0
    for label, book in native.items():
        site = int(label)
        n = int(site == 0)
        credit, debit = book["credit"], book["debit"]
        sent = list(book["sent"])
        received = Counter()
        last_in = None
        ready = int(initial.ready[site])
        for word, entry in zip(
            bytes.fromhex(book["words"]), by_site[site], strict=True
        ):
            op = word & 7
            before = n
            if op < 3:
                assert n > 0 and op == ready
                dest = book["near"][op]
                if dest != initial.sink:
                    outside.add((site, dest))
                debit += 1
                n -= 1
                sent[op] += 1
                key = (site, op, sent[op], 0)
                if before == 1 and last_in is not None:
                    # Branch input i is retained and the physical emission is h.
                    inc, ready_on_entry = last_in
                    assert gate[inc, ready_on_entry] == (op, inc)
                    nine[inc, op] += 1
                    stations[site].add((inc, op))
                    consecutive += 1
                last_in = None
                ready = (op + 1) % 3
            else:
                sender = book["priority"][op - 3]
                source = native[str(sender)]
                door = source["near"].index(site)
                received[sender, door] += 1
                key = (sender, door, source["sent"][door] + received[sender, door], 1)
                credit += 1
                n += 1
                # Actual incident door at the receiver; a priority slot is a different label.
                inc = book["near"].index(sender)
                reciprocal.add((sender, site))
                last_in = (inc, ready) if before == 0 else None
            assert (key, site, credit + debit, credit, word, before, n) == entry
            if (mode, key) in (("funded", trigger + (0,)), ("mixed", trigger + (1,))):
                n += 1
                last_in = None
            max_number = max(max_number, n)
        assert n == 0
    assert outside == reciprocal
    both = {tuple(sorted((u, v))) for u, v in outside if (v, u) in outside}
    return dict(
        uniqueReceiptToIssue=consecutive,
        workingContactsUsedBothDirections=len(both),
        observedInputReadyPairs={
            f"{i},{h}": count for (i, h), count in sorted(nine.items())
        },
        largestJointTableAtOneSite=max(map(len, stations.values())),
        completeNineSites=sorted(k for k, s in stations.items() if len(s) == 9),
        maxLocalOccupation=max_number,
    )


def all_cuts(core, order, ancestors, by_key, trigger, with_reserve):
    """Exhaust all prefix pairs of the two known chains, using their actual cross-dependencies."""
    first = set(core)
    extra = [e for e in order if e not in first]
    index = {e: i for i, e in enumerate(order)}
    sites = sorted({by_key[e][1] for e in order})
    pos = {h: i for i, h in enumerate(sites)}
    assert not any(e[-1] and e[:3] + (0,) not in index for e in order)
    for chain in (core, extra):
        assert all(
            ancestors[index[b]] & (1 << index[a]) for a, b in zip(chain, chain[1:])
        )

    def prefixes(chain, other):
        other_mask = sum(1 << index[e] for e in other)
        needed = np.zeros(len(chain) + 1, dtype=int)
        # columns: site occupations, units in flight, externally granted units
        changes = np.zeros((len(chain) + 1, len(sites) + 2), dtype=np.int16)
        for j, e in enumerate(chain, 1):
            site = by_key[e][1]
            sign = 1 if e[-1] else -1
            changes[j, pos[site]] += sign
            changes[j, -2] -= sign
            if with_reserve and e == trigger + (0,):
                changes[j, pos[site]] += 1
                changes[j, -1] += 1
            needed[j] = (ancestors[index[e]] & other_mask).bit_count()
        assert np.all(np.diff(needed) >= 0)
        return needed, np.cumsum(changes, axis=0, dtype=np.int16)

    nx, x = prefixes(core, extra)
    ny, y = prefixes(extra, core)
    x[:, pos[0]] += 1  # The cut immediately before the identified 0 departure.
    x[:, -1] += 1
    cuts = 0
    states = Counter()
    for i, row in enumerate(x):
        stop = np.searchsorted(ny, i, side="right")
        valid = row + y[nx[i] : stop]
        assert np.all(valid >= 0)
        assert np.array_equal(valid[:, :-1].sum(axis=1), valid[:, -1])
        cuts += len(valid)
        for grant, flying in valid[:, [-1, -2]]:
            states[int(grant), int(flying)] += 1
    unordered = len(order) * (len(order) - 1) // 2 - sum(
        a.bit_count() for a in ancestors
    )
    # Width <= 2: each ideal is determined by its empty, singleton or incomparable-pair frontier.
    assert cuts == 1 + len(order) + unordered
    return dict(
        cuts=cuts,
        unorderedPairs=unordered,
        cutCountsByGrantedAndInFlight={
            f"{a},{b}": count for (a, b), count in sorted(states.items())
        },
    )
