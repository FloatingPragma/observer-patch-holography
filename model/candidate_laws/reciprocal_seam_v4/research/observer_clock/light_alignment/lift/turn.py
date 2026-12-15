"""Calculate a closed interference sign in two independent ways."""

from fractions import Fraction
import json
from math import acos, isqrt, log, pi, sqrt

import numpy as np

from ..joint_price import bath
from . import paths


def trace_word(vectors, word):
    """Integer quaternion product for -i n.sigma. Every link occurs in reverse too."""
    w, x, y, z = 1, 0, 0, 0
    for step in word:
        a, b, c = vectors[step]
        w, x, y, z = (-a*x-b*y-c*z, w*a+b*z-c*y, w*b+c*x-a*z, w*c+a*y-b*x)
    norm = w*w+x*x+y*y+z*z
    scale = isqrt(norm)
    if not scale or scale*scale != norm:
        raise ValueError("Unpaired link normalization")
    return Fraction(w, scale)


def rotate(vectors, edges):
    """Transport only directions. Sign and phase choices have disappeared."""
    rotation = np.eye(3)
    for step in edges:
        v = np.array(vectors[step], dtype=float)
        rotation = (2*np.outer(v, v)/(v @ v)-np.eye(3)) @ rotation
    return rotation


def predict(a, b):
    """Lift the two rotation tables without choosing signs for the two circuits."""
    x = (1+np.trace(a))/4
    y = (1+np.trace(b))/4
    dot2 = (2+np.trace(a @ b)+np.trace(a.T @ b))/8 - x*y
    return float(1-2*((1-x)*(1-y)-dot2))


def repeat(t, copies):
    """Normalized real trace after repeating the complete closed operation."""
    previous, current = 1, t
    for _ in range(1, copies):
        previous, current = current, 2*t*current-previous
    return current


def choose(vectors, pair, cancel):
    a, b = pair
    if cancel:
        a, b = paths.track(a, b)[0], a
    t = predict(rotate(vectors, a), rotate(vectors, b))
    if not -1 <= t < 1:
        raise ValueError("Unresolved rotation")
    return round(pi/acos(t))


def record(book, pair, copies, cancel=False):
    a, b = pair
    if cancel:
        a, b = paths.track(a, b)[0], a
    word, peak = paths.track(a, b)
    left, right = (rotate(book.vectors, e) for e in (a, b))
    prediction = predict(left, right)
    value = trace_word(book.vectors, word)
    scalar = repeat(value, copies)
    if not (abs(prediction-float(value)) < 1e-12 and -1 <= scalar <= 1):
        raise ValueError("Bearing rotations disagree with reciprocal transport")
    # Each endpoint of a difference has Euclidean error at most 2e-9.
    # After normalization the direction error is at most 4e-6.
    amplitude = len(word)*copies*4e-6
    half = float((1-scalar)/2)
    vector = float(2*(1-scalar**2)/3)
    # The ideal charge switch is frozen during the sequence.
    # The principal oscillator factor is at most 3/2 on the certified band.
    ceiling = (sqrt(.25)+sqrt(1.5*bath.CHI*bath.J**2*peak))**2
    return dict(circuits=[[x for x, _ in e] for e in pair], ceiling=ceiling,
                rotations=[left.tolist(), right.tolist()], predicted=prediction,
                single=float(value), steps=len(word)*copies, peak=peak,
                half=[max(0., half-amplitude/2), min(1., half+amplitude/2)],
                vector=[max(0., vector-amplitude), min(1., vector+amplitude)])


def experiment(book, cancel):
    copies = choose(book.vectors, book.routes[0][0], cancel)
    banks = []
    for routes in book.routes:
        results = [record(book, e, copies, cancel) for e in routes]
        if results[0]["single"] != results[1]["single"]:
            raise ValueError("Root and tip controls disagree")
        local = choose(book.vectors, routes[0], cancel)
        banks.append(dict(ends=results, own=local, local=record(book, routes[0], local, cancel)))
    return dict(copies=copies, banks=banks)


def compare():
    book, _ = paths.prepare()
    shots = 2**14
    return dict(manifest_sha256=bath.source.waves.step.PIN,
                simple=experiment(book, False), nested=experiment(book, True),
                shots=shots, radius=sqrt(log(2*8/.01)/(2*shots)))


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2, allow_nan=False))
