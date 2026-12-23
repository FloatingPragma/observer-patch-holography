"""The memory: the answers that are still kept.

A question is a product of signs, one per side it names, each asked in one of
three ways. A question that the kept answers settle gets the settled answer.
Any other question gets a fair coin, and the new answer erases exactly what
cannot be held together with it. Nothing else is stored: no amplitudes, no
probabilities and no rule for unequal weights.

Two questions can be held together when they differ in way on an even number
of sides. Two answers given in two ways on one side combine into an answer in
the third way with a sign set by the cyclic order of the ways. That order is
the orientation of the frame and it is the only input of this module.

`Kept` is the law's memory. `Stored` is the control: every side stores an
answer for each way in advance and an asked way redraws the other two.
"""

import random

import numpy as np

WAYS = {"turn": (1, 0), "agree": (0, 1), "both": (1, 1)}


def question(turn=(), agree=(), both=()):
    """A product question. `turn`, `agree` and `both` list the sides asked each way."""
    xs = frozenset(turn) | frozenset(both)
    zs = frozenset(agree) | frozenset(both)
    assert len(frozenset(turn) | frozenset(agree) | frozenset(both)) == len(turn) + len(agree) + len(both)
    return tuple(sorted(xs)), tuple(sorted(zs))


class Kept:
    """Kept answers on `n` sides.

    Rows come in pairs. Row n + p of a fixed pair is a kept answer and row p is
    the question that would unsettle it alone. Rows of a free pair are two
    questions that nothing settles.
    """

    def __init__(self, n, seed=0):
        self.n = n
        self.x = np.zeros((2 * n, n), np.uint8)
        self.z = np.zeros((2 * n, n), np.uint8)
        self.sign = np.zeros(2 * n, np.uint8)
        self.fixed = np.zeros(n, bool)
        idx = np.arange(n)
        self.x[idx, idx] = 1
        self.z[n + idx, idx] = 1
        self.rng = random.Random(seed)
        self.asked = 0
        self.fresh = 0

    # ----- products of rows -------------------------------------------------
    @staticmethod
    def _g(x1, z1, x2, z2):
        """Power of i picked up when the way pair (x1, z1) multiplies (x2, z2)."""
        x1, z1, x2, z2 = (v.astype(np.int16) for v in (x1, z1, x2, z2))
        return (
            x1 * z1 * (z2 - x2)
            + x1 * (1 - z1) * z2 * (2 * x2 - 1)
            + (1 - x1) * z1 * x2 * (1 - 2 * z2)
        )

    def _multiply(self, targets, source):
        """Replace each target row by source times target. Signs matter on kept rows."""
        if len(targets) == 0:
            return
        cols = np.flatnonzero(self.x[source] | self.z[source])
        if len(cols) == 0:
            return
        tx, tz = self.x[np.ix_(targets, cols)], self.z[np.ix_(targets, cols)]
        sx, sz = self.x[source, cols], self.z[source, cols]
        total = (
            2 * self.sign[targets].astype(np.int64)
            + 2 * int(self.sign[source])
            + self._g(sx[None, :], sz[None, :], tx, tz).sum(axis=1)
        ) % 4
        self.sign[targets] = (total // 2).astype(np.uint8)
        self.x[np.ix_(targets, cols)] = tx ^ sx
        self.z[np.ix_(targets, cols)] = tz ^ sz

    def _against(self, xs, zs):
        """Which rows cannot be held together with the question."""
        out = np.zeros(2 * self.n, np.uint8)
        if xs:
            out ^= np.bitwise_xor.reduce(self.z[:, list(xs)], axis=1)
        if zs:
            out ^= np.bitwise_xor.reduce(self.x[:, list(zs)], axis=1)
        return out.astype(bool)

    def _settled_sign(self, xs, zs, against):
        """Sign of a settled question: the product of the kept answers that make it up."""
        n = self.n
        members = np.flatnonzero(against[:n] & self.fixed)
        x = np.zeros(n, np.uint8)
        z = np.zeros(n, np.uint8)
        total = 0
        for p in members:
            row = n + p
            cols = np.flatnonzero(self.x[row] | self.z[row])
            total += 2 * int(self.sign[row]) + int(
                self._g(self.x[row, cols], self.z[row, cols], x[cols], z[cols]).sum()
            )
            x[cols] ^= self.x[row, cols]
            z[cols] ^= self.z[row, cols]
        want_x = np.zeros(n, np.uint8)
        want_z = np.zeros(n, np.uint8)
        want_x[list(xs)] = 1
        want_z[list(zs)] = 1
        assert np.array_equal(x, want_x) and np.array_equal(z, want_z)
        total %= 4
        assert total in (0, 2)
        return -1 if total == 2 else 1

    # ----- the rule ---------------------------------------------------------
    def settled(self, q):
        """The settled answer of a question, or None. Nothing changes."""
        xs, zs = q
        against = self._against(xs, zs)
        n = self.n
        if against[n:][self.fixed].any() or against[:n][~self.fixed].any() or against[n:][~self.fixed].any():
            return None
        return self._settled_sign(xs, zs, against)

    def ask(self, q, coin=None):
        """Ask a question. Return (answer, fresh). `fresh` is True for a fair coin."""
        xs, zs = q
        n = self.n
        self.asked += 1
        against = self._against(xs, zs)
        kept_against = np.flatnonzero(against[n:] & self.fixed)
        if len(kept_against):
            p = int(kept_against[0])
            pivot = n + p
            others = np.flatnonzero(against)
            others = others[others != pivot]
            others = others[others != p]
            self._multiply(others, pivot)
            self.x[p], self.z[p], self.sign[p] = self.x[pivot], self.z[pivot], self.sign[pivot]
            return self._write(pivot, xs, zs, coin)
        free_against = np.flatnonzero(against & np.concatenate([~self.fixed, ~self.fixed]))
        if len(free_against):
            r0 = int(free_against[0])
            p = r0 % n
            partner = p + n if r0 < n else p
            others = np.flatnonzero(against)
            others = others[(others != r0) & (others != partner)]
            self._multiply(others, r0)
            if r0 != p:
                self.x[p], self.z[p] = self.x[r0].copy(), self.z[r0].copy()
            self.sign[p] = 0
            self.fixed[p] = True
            return self._write(n + p, xs, zs, coin)
        return self._settled_sign(xs, zs, against), False

    def _write(self, row, xs, zs, coin):
        self.fresh += 1
        answer = coin if coin is not None else (1 if self.rng.random() < 0.5 else -1)
        self.x[row] = 0
        self.z[row] = 0
        self.x[row, list(xs)] = 1
        self.z[row, list(zs)] = 1
        self.sign[row] = 0 if answer > 0 else 1
        return answer, True

    def prepare(self, questions):
        """Preparation: these questions are all answered 'unchanged'. They must not exclude each other."""
        for q in questions:
            answer, _ = self.ask(q, coin=1)
            assert answer == 1

    def reverse(self, q):
        """Reverse every kept answer that cannot be held together with the question.

        This is a preparation by an experimenter. The law never does it.
        """
        xs, zs = q
        against = self._against(xs, zs)
        self.sign[against] ^= 1

    # ----- readings of the memory (calculations on the law) -----------------
    def kept(self):
        """The kept answers as (turn sides, agree sides, sign)."""
        out = []
        for p in np.flatnonzero(self.fixed):
            row = self.n + p
            out.append((
                tuple(np.flatnonzero(self.x[row])),
                tuple(np.flatnonzero(self.z[row])),
                -1 if self.sign[row] else 1,
            ))
        return out

    def open_questions(self, sides):
        """How many independent questions about these sides the kept answers leave open.

        This is the entropy of the patch in units of log 2.
        """
        sides = sorted(set(sides))
        outside = np.ones(self.n, bool)
        outside[sides] = False
        rows = self.n + np.flatnonzero(self.fixed)
        words = []
        for r in rows:
            bits = np.concatenate([self.x[r, outside], self.z[r, outside]])
            words.append(int.from_bytes(np.packbits(bits).tobytes(), "big"))
        return len(sides) - (len(rows) - _rank(words))


def _rank(words):
    """Rank over the two-element field of rows given as integers."""
    rank = 0
    words = [w for w in words if w]
    while words:
        pivot = max(words)
        top = pivot.bit_length() - 1
        rank += 1
        words = [w ^ pivot if (w >> top) & 1 else w for w in words if w != pivot]
        words = [w for w in words if w]
    return rank


class Stored:
    """Control: every side stores an answer for each way.

    A side asked one way returns its stored answer and redraws the other two,
    keeping their product equal to the asked one. This is the best account in
    which the answers exist before the question. It agrees with `Kept` on
    every sequence that uses two of the three ways.
    """

    def __init__(self, n, seed=0):
        self.n = n
        self.rng = random.Random(seed)
        self.x = np.array([1 if self.rng.random() < 0.5 else -1 for _ in range(n)])
        self.z = np.array([1 if self.rng.random() < 0.5 else -1 for _ in range(n)])
        self.asked = 0
        self.fresh = 0

    def ask(self, q, coin=None):
        xs, zs = q
        self.asked += 1
        answer = int(np.prod(self.x[list(xs)]) * np.prod(self.z[list(zs)]))
        flip = self.rng.random() < 0.5
        if flip:
            only_x = [e for e in xs if e not in zs]
            only_z = [e for e in zs if e not in xs]
            both = [e for e in xs if e in zs]
            self.z[only_x] *= -1
            self.x[only_z] *= -1
            self.x[both] *= -1
            self.z[both] *= -1
        return answer, None

    def settled(self, q):
        """In this account every answer exists already."""
        xs, zs = q
        return int(np.prod(self.x[list(xs)]) * np.prod(self.z[list(zs)]))

    def prepare(self, questions):
        """Preparation: every stored answer is 'unchanged', so every product is too."""
        self.x[:] = 1
        self.z[:] = 1

    def reverse(self, q):
        xs, zs = q
        self.z[[e for e in xs]] *= -1
        self.x[[e for e in zs]] *= -1
