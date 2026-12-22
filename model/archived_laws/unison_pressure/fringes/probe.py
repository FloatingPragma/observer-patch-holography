"""An explicitly supplied pair of native hand probes for a Pressure track."""

from collections import Counter
import numpy as np
from ...unison_tally.meters import require, SHORT, FULL
from ..material import Carrier, WIDTH
from ...unison.versions import THETA
from ...unison_spindle.law import RATIO, STEP, G

N = 2**17
CYCLES = 3
HAND = {
    "spindle": STEP,
    "loom": np.diag([1, 1, 1, np.exp(-1j * THETA), np.exp(-1j * THETA)]),
}
# A transverse triplet and a doublet are compared with the same axial ray.
values, U = np.linalg.eigh(G[:3, :3])
require(np.allclose(values, [0, 1, 1], rtol=0, atol=1e-12), "triplet")
ref = np.r_[U[:, 0], 0, 0]
rays = np.column_stack([np.r_[U[:, 1], 0, 0], np.eye(5)[:, 3]])
PLUS = (ref[:, None] + rays) / np.sqrt(2)
QUADRATURE = (ref[:, None] - 1j * rays) / np.sqrt(2)


def model(name, k):
    phase = THETA * float(k) * np.array([1, RATIO] if name == "spindle" else [0, 1])
    return np.r_[np.cos(phase), np.sin(phase)]


class Arm(Carrier):
    def instrument(self, name, source):
        self.name = name
        self.draws = source
        self.leg = self.cycles = self.on_leg = 0
        self.integral = 0
        self.hand = PLUS.copy()
        return self

    def detect(self, word, n):
        if self.reverse:
            probs = (1 + model(self.name, n)) / 2
        else:
            probs = np.concatenate(
                [
                    abs(np.sum(basis.conj() * word, axis=0)) ** 2
                    for basis in (PLUS, QUADRATURE)
                ]
            )
        require(probs.max() < 1 + 1e-8 and probs.min() >= 0, "contrast")
        # Store plus counts offset by one to distinguish an empty detector.
        return np.array(
            [1 + int(np.count_nonzero(self.draws.random(N) < p)) for p in probs],
            dtype=np.int32,
        )

    def forward(self, events, marks):
        src, x, turn = super().forward(events, marks)
        if self.cycles >= CYCLES:
            return src, x, turn
        row = events[x, WIDTH:].reshape(3, 4)
        one = PLUS.copy()
        # The moving entry visits each actual opposite ticket. The second
        # service uses the known spectrum and the alternative strip representation.
        if self.reverse:
            count = self.words[1 - self.leg]
        else:
            count = 0
            for item in self.inventory[1 - self.leg]:
                count += 1
                self.hand = HAND[self.name] @ self.hand
                if not self.on_leg:
                    one = HAND[self.name] @ one
        self.integral += count
        if not self.on_leg:
            row[self.leg] += self.detect(one, count)
        self.on_leg += 1
        if turn:
            require(turn == SHORT + self.leg, "switch")
            self.on_leg = 0
            self.leg = 1 - self.leg
            if turn == FULL:
                row[2] += self.detect(self.hand, self.integral)
                self.cycles += 1
                self.integral = 0
                self.hand = PLUS.copy()
        return src, x, turn


class Apparatus:
    width = WIDTH + 12

    def __init__(self, name, seed):
        self.seed = seed
        self.name = name
        self.fired = Counter()

    def launch(self, origin, *args):
        count = self.fired[origin]
        self.fired[origin] += 1
        source = np.random.default_rng(
            [self.seed, origin, count, 881 if self.name == "spindle" else 882]
        )
        return Arm(origin, *args).instrument(self.name, source)
