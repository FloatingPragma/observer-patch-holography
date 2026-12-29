"""Finite audit of the closed six-catcher detector, independent of fixed-point iteration."""

from collections import Counter
from itertools import product
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
T = runpy.run_path(str(HERE / "translations.py"))


def probe(outputs, next_q, start, slots, source):
    """Run two successive challenges using only the measured first-exit permutations."""
    q = start
    seen = [0] * 6
    answers = []
    for _ in range(2):
        i = source
        hits = [0] * 6
        while True:
            e = outputs[q][i]
            q = next_q[q][i]
            hits[e] += 1
            seen[e] += 1
            if seen[e] != slots[e]:
                break
            i = e
        answers.append(bytes(hits))
    return b"".join(answers)


def tables(signature, shifts):
    index = {q: n for n, q in enumerate(signature)}
    outputs = [word[::2] for word in signature.values()]
    next_q = [[index[T["add"](q, s)] for s in shifts] for q in signature]
    return outputs, next_q


def dictionary(outputs, step, slots):
    result = {}
    for q in range(len(outputs)):
        word = b"".join(probe(outputs, step, q, slots, i) for i in range(6))
        assert word not in result, (slots, result.get(word), q)
        result[word] = q
    return result


def census(signature, shifts):
    out, step = tables(signature, shifts)
    sizes = Counter()
    # 0 means no refund on either of the first two hits.
    for slots in product((0, 1, 2), repeat=6):
        sizes[len(dictionary(out, step, slots))] += 1
    return sizes


class Meter:
    """A fresh detector uses only the rim settings and arrivals at the rim."""

    def __init__(self, table):
        self.out, self.step = tables(table.signature, table.shifts)
        self.classes = list(table.signature)
        self.decoders = {}

    def read(self, counts, door, reports):
        def slot(n):
            # A rim pays inward at cumulative intake d+1, d+4, ...
            next_hit = door + 1 + 3 * max(0, (n + 2 - door) // 3) - n
            assert next_hit >= 1
            return next_hit if next_hit <= 2 else 0

        slots = tuple(map(slot, counts))
        if slots not in self.decoders:
            self.decoders[slots] = dictionary(self.out, self.step, slots)
        return self.classes[self.decoders[slots][b"".join(map(bytes, reports))]]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    _, shifts, signature, _ = T["instrument"]()
    print(census(signature, shifts))
