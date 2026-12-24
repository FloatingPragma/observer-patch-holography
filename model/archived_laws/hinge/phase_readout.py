"""Two phase defects on a single local triplet, in units of two wave steps.

The two archived runs determine the bands. Each forecast uses local arrivals.
"""

import json
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

X, Y = Q(7, 9), Q(-1, 3)


def tone(x, k):
    """cos(k theta), sin(k theta)/sin(theta), given x = cos(theta)."""
    c, s = Q(1), Q(0)
    for _ in range(k):
        c, s = x * c - (1 - x*x) * s, c + x * s
    return c, s


def pilot(first, second):
    """Use just this home's normalized incoming triples 2 and 4."""
    m, n = sum(first) / 3, sum(second) / 3
    u, v = 2*X*X - 1, 2*Y*Y - 1
    a, b = (m*v - n*Y)/(X*v - Y*u), (n*X - m*u)/(X*v - Y*u)
    p = [(j-n - 2*Y*(i-m))/(2*(X-Y)) for i, j in zip(first, second)]
    q = [i-m-j for i, j in zip(first, p)]
    return a, b, p, q


def forecast(cal, k):
    a, b, p, q = cal
    c, s = tone(X, k)
    d, t = tone(Y, k)
    return [a*c + b*d + i*s + j*t for i, j in zip(p, q)]


def defect(cal, k, received):
    """Positive weighted sum of cosine phase deficits, or None if unresolved."""
    a, b, p, q = cal
    c, s = tone(X, k)
    d, t = tone(Y, k)
    det = p[0]*q[1] - p[1]*q[0]
    if not det or a*c*b*d <= 0:
        return None
    m = sum(received) / 3
    i, j = received[0]-m, received[1]-m
    r = (i*q[1] - j*q[0])/det
    z = (p[0]*j - p[1]*i)/det
    sign = 1 if a*c > 0 else -1
    w, v = sign*a/c, sign*b/d
    assert w > 0 and v > 0
    return w*(1 - (1-X*X)*s*r) + v*(1 - (1-Y*Y)*t*z) - sign*m


def audit(sent):
    """Verify the two bands globally, then keep each receiver separate."""
    homes = [{} for _ in range(20)]
    A = np.zeros((20, 20), dtype=np.int64)
    for key, words in sent.items():
        sender, receiver = map(int, key.split(","))
        homes[receiver][sender] = words
        A[receiver, sender] = np.sign(words[0])
    eye = np.eye(20, dtype=np.int64)
    assert np.array_equal(A, -A.T) and np.all((A*A).sum(axis=1) == 3)
    assert not np.any((A @ A + eye) @ (A @ A + 6*eye))

    certified, singular, controls, words = [], [], [], 0
    for h, incoming in enumerate(homes):
        book = [[Q(incoming[j][t-1], 3**t) for j in sorted(incoming)] for t in (2, 4, 6, 8)]
        cal = pilot(*book[:2])
        a, b, p, q = cal
        if p[0]*q[1] == p[1]*q[0]:
            singular.append(h)
        resolved = []
        for k, held in enumerate(book[2:], 3):
            assert forecast(cal, k) == held
            words += len(held)
            delta = defect(cal, k, held)
            if delta is None:
                continue
            assert delta == 0
            earlier = book[k-2]
            # Equal mix of the intended sample and the preceding sample.
            blurred = [(i+j)/2 for i, j in zip(held, earlier)]
            expected = (abs(a/tone(X, k)[0])*(1-X) + abs(b/tone(Y, k)[0])*(1-Y))/2
            assert defect(cal, k, blurred) == expected > 0
            controls.append(str(expected))
            resolved.append(k)
        if resolved:
            assert resolved == [3, 4]
            certified.append(h)
    return dict(held_words=words, certified=certified, singular=singular,
                zero_defects=len(controls), positive_controls=len(controls),
                smallest_control=str(min(map(Q, controls))))


def run():
    """Replay the local readers on the two reference runs."""
    archive = Path(__file__).with_name("records") / "reference_20.json"
    runs = json.loads(archive.read_text())["runs"]
    return {key: audit(entry["sent"]) for key, entry in runs.items()}


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print(json.dumps(run(), indent=2))
