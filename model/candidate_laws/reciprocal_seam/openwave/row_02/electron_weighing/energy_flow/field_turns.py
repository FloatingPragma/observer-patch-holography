"""Recover a charged winding from two complete electric surveys on three source-free faces."""

from hashlib import sha256
import json

import sympy as sp

from .translation import WORDS


STEP = sp.Rational(1, 3)


def chart(words):
    source = (WORDS.parents[3] / "row_30/collective-wiring.json").read_bytes().replace(b"\r\n", b"\n")
    if sha256(source).hexdigest() != words["wiring_sha256"]:
        raise ValueError("Different three-face enrollment")
    wiring = json.loads(source)
    if wiring["manifestSHA256"] != words["manifest_sha256"]:
        raise ValueError("Charge and field bookings differ")
    edges = [tuple(edge) for edge in words["edges"]]
    faces = [tuple(face) for face in wiring["faces"]]
    curl = sp.zeros(len(faces), len(edges))
    for i, face in enumerate(faces):
        for a, b in zip(face, face[1:] + face[:1], strict=True):
            curl[i, edges.index(tuple(sorted((a, b))))] = 1 if a < b else -1
    return edges, faces, curl


def invariants(curl, electric, magnetic):
    """The printed step conserves Q(E,B;C) and Q(CE,CᵀB;Cᵀ) independently."""
    def quadratic(c, e, b):
        return (e.dot(e) + b.dot(b) - STEP * b.dot(c * e)) / 36

    return quadratic(curl, electric, magnetic), quadratic(curl.T, curl*electric, curl.T*magnetic)


def turn_calibrations(words, curl):
    """Calculate the offset and signed gain of the field-only winding reader at each holder."""
    zero = sp.zeros(curl.rows, 1)
    gains = []
    for base, wound in zip(words["balanced"]["words"], words["wound"]["words"], strict=True):
        e = sp.Matrix(list(map(sp.Rational, base["field"])))
        d = sp.Matrix(list(map(sp.Rational, wound["field"]))) - e
        # At zero magnetic reading, the two quadratic coefficients fix the
        # unique subtraction that removes k² while preserving the linear term.
        quadratic, curl_quadratic = invariants(curl, d, zero)
        ratio = curl_quadratic / quadratic
        q0, q1 = invariants(curl, e, zero)
        p0, p1 = invariants(curl, e + d, zero)
        offset = q1 - ratio*q0
        gain = p1 - ratio*p0 - offset
        assert gain != 0
        gains.append((ratio, offset, gain))
    return gains


def read_turn(curl, calibration, electric, following):
    """Infer the integer turn on this orbit, using a consecutive forward free appointment."""
    magnetic = (curl*curl.T).inv() * curl * ((following-electric) / STEP)
    if STEP * curl.T * magnetic != following-electric:
        raise ValueError("The electric pair contains a change outside the enrolled curl")
    q0, q1 = invariants(curl, following, magnetic)
    ratio, offset, gain = calibration
    result = (q1 - ratio*q0 - offset) / gain
    if not result.is_Integer:
        raise ValueError("Pair does not give a registered integer winding")
    return int(result)
