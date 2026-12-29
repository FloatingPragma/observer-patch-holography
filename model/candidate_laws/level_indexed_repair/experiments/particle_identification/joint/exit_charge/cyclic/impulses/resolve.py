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


def census(signature, shifts):
    out, step = tables(signature, shifts)
    sizes, cases = Counter(), []
    # 0 means no refund on either of the first two hits.
    for slots in product((0, 1, 2), repeat=6):
        result = {}
        for q in range(len(out)):
            word = b"".join(probe(out, step, q, slots, i) for i in range(6))
            if word in result and len(cases) < 3:
                cases.append((slots, list(signature)[result[word]], list(signature)[q]))
            result[word] = q
        sizes[len(result)] += 1
    return sizes, cases


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    _, shifts, signature, _ = T["instrument"]()
    print(census(signature, shifts))
