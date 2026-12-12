"""Price the stationary blank from arrivals and a one-step magnetic comparison."""

import argparse
from cmath import phase
from hashlib import sha256
import json
from math import exp, prod

import numpy as np
import sympy as sp

from . import measure as m

HERE = m.HERE
OUT = HERE / "phases.json"


def incidence(faces):
    """Detector geometry only. No field, work or charge data."""
    sides = [set(m.walk(f)) for f in faces]
    links = sorted({tuple(sorted(e)) for loop in sides for e in loop})
    matrix = sp.Matrix(
        [[int(e in u) - int(e[::-1] in u) for u in sides] for e in links]
    )
    assert len(links) - len(set(sum(faces, []))) + 1 == matrix.rank() == len(faces)
    return links, matrix


def simulate(faces, plans, taps):
    links, matrix = incidence(faces)
    basis = np.array(matrix, dtype=float)
    lam, u = np.linalg.eigh(basis.T @ basis)
    omega = np.sqrt(lam * (1 - lam / 36))
    # Variance of each link in the prepared c5 covariance. A sharp advance,
    # prior to the split, displaces the mean without changing the width.
    var = 9 * ((basis @ u) ** 2 @ (1 / omega))
    ports = []
    for plan, tap in zip(plans, taps, strict=True):
        i = links.index(tuple(sorted(plan[-1])))
        start = float(sp.Rational(tap["before"]))
        assert sp.Rational(tap["after"]) - sp.Rational(tap["before"]) == 1
        # Characteristic function on the charged stationary preparation.
        z = exp(-var[i] / (2 * 54**2)) * np.exp(-1j * (2 * start + 1) / 108)
        ports.append(
            {
                "X": round(float((1 + z.real) / 2), 14),
                "Y": round(float((1 + z.imag) / 2), 14),
                "early": tap["early"],
                "late": tap["late"],
            }
        )
    return ports


def decode(faces, ports):
    """The decoder gets the loops, two arrival rates and two magnetic means per face."""
    _, matrix = incidence(faces)
    c = sp.zeros(len(faces), 1)
    signals = []
    for p in ports:
        z = complex(2 * p["X"] - 1, 2 * p["Y"] - 1)
        if abs(z) < 0.99 or abs(z) > 1.000001:
            raise ValueError("Unresolved contrast or invalid rates")
        signals.append(z)
        for i, (early, late) in enumerate(zip(p["early"], p["late"], strict=True)):
            c[i] -= 3 * (sp.Rational(early) - sp.Rational(late))
    if any(not v.is_integer for v in c):
        raise ValueError("Expected sharp unit transfers")
    raw = 3 * phase(prod(signals))
    correction = c.dot((matrix.T * matrix).inv() * c) / 36
    return {
        "minimum_visibility": round(min(map(abs, signals)), 12),
        "uncorrected": round(raw, 12),
        "turns": list(map(int, c)),
        "correction": str(correction),
        "recovered": round(raw + float(correction), 12),
    }


def run():
    data = json.loads(m.OUT.read_text())
    answers = []
    for c, taps in zip(data["charts"], data["meter"]["records"], strict=True):
        ports = simulate(c["faces"], data["plans"], taps)
        answer = decode(c["faces"], ports)
        assert answer["minimum_visibility"] > 0.99869
        # Only after decoding, compare with the independent static calculation.
        exact = c["chosen"]["excess"]
        assert abs(answer["recovered"] - float(sp.Rational(exact))) < 1e-12
        answers.append(
            {
                "additional_face": c["faces"][3:],
                "ports": ports,
                **answer,
                "direct": exact,
            }
        )
    return {
        "release": data["release"],
        "run": data["run"],
        "manifest_sha256": data["manifest_sha256"],
        "lead": data["lead"],
        "input_sha256": sha256(m.OUT.read_bytes()).hexdigest(),
        "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "scope": "Calculated on copies. Last exchange on each contact. X and Y are unconditional arrival probabilities.",
        "ordered_links": [plan[-1] for plan in data["plans"]],
        "base_faces": data["source"]["faces"],
        "with_order_mark": [0.5, 0.5],
        "results": answers,
        "rest_energy": None,
    }


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    cmd.add_argument("--verify", action="store_true")
    content = json.dumps(run(), indent=2) + "\n"
    if cmd.parse_args().verify:
        assert OUT.read_text() == content
    else:
        OUT.write_text(content)
