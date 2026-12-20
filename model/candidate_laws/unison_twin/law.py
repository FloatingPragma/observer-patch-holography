"""Two local clocks on one-pair releases. The final law remains open."""

import numpy as np
from ..unison_carry.law import Carry
from ..unison_induction.law import execute
from ..unison_induction.records import require, verify_delivery
from ..unison_spindle.law import BASIS, STEP
from ..unison_weave.law import colours

# One setting and two signs per instrument. Relay reads use their departure slot.
COLUMNS = 1 + 2 + 2 + 3 * 2


class Ballot:
    columns = COLUMNS

    @staticmethod
    def order(log, base):
        return base


class Ports(Ballot):
    @staticmethod
    def order(log, base):
        rows, pairs, index, sides, area = base
        c = colours(log["level"])
        i, j = sides.T
        port = c[i] ^ c[j]
        # Fixed cyclic order of the three pre-existing Weave colours.
        rank = np.argsort((port[index] + 1) % 3, kind="stable")
        visits = [[] for _ in rows]
        ordered = [pairs[k] for k in rank]
        for a, b in ordered:
            visits[a].append(b)
            visits[b].append(a)
        require(np.array_equal(np.bincount(port), [0] + [len(rows) // 2] * 3), "colour count")
        for a, row in enumerate(visits):
            require(all(visits[b][k] == a for k, b in enumerate(row)), "unpaired visit")
        return visits, ordered, index[rank], sides, area


class Bench:
    """Two quiet Ramsey pairs. Each compares a native eigenvector with the null line."""

    def __init__(self):
        self.state = (BASIS[:, [0]] + BASIS[:, [1, 3]]) / np.sqrt(2.0)

    def tick(self):
        self.state = STEP @ self.state

    def phase(self):
        a, b = BASIS[:, [0]], BASIS[:, [1, 3]]
        z = np.sum(a.conj() * self.state, axis=0)
        return 2 * z.conj() * np.sum(b.conj() * self.state, axis=0)


class Twin(Carry):
    law = "unison_twin"
    carry_columns = 3 + COLUMNS
    charges = {order + "_" + basis: -1 for order in ["ports", "ballot"] for basis in ["x", "y"]}

    def __init__(self, opening, settings, rng, arm, edges):
        super().__init__(opening, settings, rng, arm, edges)
        require(
            np.sum(opening == 2) == np.sum(opening == 0) == 1
            and self.origin >= 0
            and opening[self.origin] == 2,
            "one double and one vacancy required",
        )
        self.home = Bench()
        self.stays = {}
        # Location of a complete triplet and a complete doublet between two slots.
        # The third slot is a filled doublet. All four alternatives have charge -1.
        self.pair = np.full((2, 2), 1 / np.sqrt(2), complex)
        self.turn = np.array([np.linalg.det(STEP[:3, :3]), np.linalg.det(STEP[3:, 3:])])
        self.y = arm.endswith("_y")

    def read(self, z):
        mean = -z.imag if self.y else z.real
        require(np.all(abs(mean) <= 1 + 1e-10), "analyzer")
        return np.where(self.rng.random(2) < (1 + mean) / 2, 1, -1)

    def contact(self, layers, idx, codes, turns, transport, after=None):
        super().contact(layers, idx, codes, turns, transport, after)
        out = self.results = np.zeros((len(codes), COLUMNS), dtype="<i4")
        out[:, 0] = 2 if self.y else 1
        for ids, ii, jj, ll, rr in layers:
            for i, j, left, right in zip(ii, jj, ll, rr, strict=True):
                word = int(codes[i, left])
                a, b, new = word // 27, word // 9 % 3, word // 3 % 3
                if self.origin in (i, j) and abs(a - b) != 2:
                    self.home.tick()
                if max(a, b) != 2:
                    continue
                h, dest, pos = (i, j, left) if a == 2 else (j, i, right)
                if abs(a - b) == 2:
                    if h == self.origin:
                        out[h, 1:3] = self.read(self.home.phase())
                    out[h, 3:5] = self.read(2 * self.pair[:, 0].conj() * self.pair[:, 1])
                elif a != new:
                    if h in self.stays:
                        out[h, 5 + 2 * pos : 7 + 2 * pos] = self.read(self.stays.pop(h).phase())
                    self.stays[dest] = Bench()
                else:
                    self.pair[:, 1] *= self.turn
                    if h in self.stays:
                        self.stays[h].tick()

    def carry(self, peers):
        gain, stamps = super().carry(peers)
        return gain, np.column_stack((stamps, self.results))


def protocol(arm):
    require(arm in Twin.charges, "arm")
    return Ports if arm.startswith("ports_") else Ballot


def settle(seed, arm, fixture, forward=None):
    return execute(Twin, 0, seed, arm, forward, fixture, protocol=protocol(arm))


def receive(sample, arm, homes=(0, 1, 4, 6)):
    result = verify_delivery(
        sample, Twin.law + "_" + arm, homes, carry=True, protocol=protocol(arm)
    )
    require(np.all(result["lab"][:, :, 9] == (2 if arm.endswith("_y") else 1)), "basis")
    return result
