"""Adjacent match histories and an exact four-stop ambiguity on six colours."""

from itertools import combinations
import json
from pathlib import Path
import numpy as np

from . import bend_action as act, moving_source as m, survey_kernel as s

OUT = Path(__file__).with_suffix(".json")
SIZE = 3**6
WORDS = np.arange(SIZE)
TERMS = (("013542", 8j), ("034215", 9j), ("013524", 8), ("231045", 8))
NORM = sum(int(abs(w)) for _, w in TERMS)
AMPLITUDE = 400
SCALE = 10**11


def index(word):
    """P f(w)=f(w[word])."""
    return (
        WORDS.reshape((3,) * 6).transpose(np.argsort(list(map(int, word)))).reshape(-1)
    )


def swap(i, j):
    c = list(range(6))
    c[i], c[j] = c[j], c[i]
    return index(c)


PAIRS = {ij: swap(*ij) for ij in combinations(range(6), 2)}


def exchange(x, e, d=1):
    k = PAIRS[e, e + 1]
    a = x[k]
    return ((x + a[:, k]) + 1j * d * (a - x[:, k])) / 2


def step(x, b, d=1):
    for e in range(b, 5, 2):
        x = exchange(x, e, d)
    return x


def witness():
    """Direction at count 2 before B. All arithmetic here is exact dyadic."""
    a = np.zeros((SIZE, SIZE), complex)
    for p, w in TERMS:
        a[WORDS, index(p)] += w
    v = (a + a.conj().T) / 2
    k = index("543210")
    g = (v - v[k][:, k]) / 2
    return (g - step(g.conj(), 1)) / 2


def stops():
    x = witness()
    # Earlier A at which the prepared follow-up can begin.
    for b in (1, 0, 1):
        x = step(x, b, -1)
    for t in range(-1, 5):
        yield t, x
        x = step(x, t % 2)


def odd(x, p):
    return np.sum(x[WORDS, WORDS] - x[WORDS, p]).real / 2


def scores(x, b):
    r = []
    for j in range(1, 5):
        a = j - (j - b) % 2
        f = 2 * j - 1 - a
        r.append(odd(x, PAIRS[a, a + 1]) + 2 * odd(exchange(x, a), PAIRS[f, f + 1]))
    return np.array(r)


def marginal(x, keep):
    rest = [i for i in range(6) if i not in keep]
    p = np.array([*keep, *rest])
    n = 3 ** len(keep)
    y = x.reshape((3,) * 12).transpose(*p, *(p + 6))
    return y.reshape(n, SIZE // n, n, SIZE // n).trace(axis1=1, axis2=3)


def earlier(p, t):
    """Infer both central scores from past adjacent odd rates only."""
    last_a = t if t % 2 else t - 1
    u, v = p[last_a - 2], p[last_a]

    def left(a, b):
        return 2 * a[0] + a[1] - b[0] + b[2]

    leftward = left(u[::-1], v[::-1])
    rightward = left(u, v)
    if t % 2:
        return np.array([rightward, leftward])
    return np.array([leftward + v[1] - v[3], rightward + v[3] - v[1]])


def report():
    # Check survey identity before selecting the input calibration.
    m.survey()
    assert s.reference()[0][-1] > 1 / AMPLITUDE
    data = {}
    rates = {}
    for t, x in stops():
        assert x.trace() == 0
        pair = np.array([odd(x, p) for p in PAIRS.values()])
        rates[t] = np.array([odd(x, PAIRS[i, i + 1]) for i in range(5)])
        q = scores(x, t % 2)
        assert np.array_equal(pair, pair.astype(int))
        assert np.array_equal(q, q.astype(int))
        row = dict(
            odd_numerator=pair.astype(int).tolist(),
            scores_numerator=q.astype(int).tolist(),
        )
        if t in (1, 2):
            assert np.array_equal(earlier(rates, t), q[1:3])
            origin = "BA"[t % 2]
            u = m.e.labels(origin)
            delta = m.e.triples(marginal(x, [1, 2, 3, 4]))
            labels = []
            for a, z in zip(m.e.triples(s.full_reference(origin)), delta, strict=True):

                def freq(v):
                    return (
                        np.rint(SCALE * (u.conj().T @ v @ u).diagonal().real)
                        .astype(np.int64)
                        .tolist()
                    )

                labels.append(
                    [freq(a + k * z / (NORM * SIZE * AMPLITUDE)) for k in (-1, 0, 1)]
                )
            row["label_frequencies"] = labels
        data[str(t)] = row
    return dict(
        release="20261203-electric-seams-v1",
        level=4,
        seed=2026120113,
        holders=act.HOLDERS,
        manifest_sha256=act.MANIFEST,
        denominator=NORM * SIZE,
        amplitude_denominator=AMPLITUDE,
        frequency_scale=SCALE,
        pair_order=[f"{i}{j}" for i, j in PAIRS],
        stops=data,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
