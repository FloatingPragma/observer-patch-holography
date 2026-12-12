"""Rebuild the sharp two-colour records and compare whole spatial bands."""
import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "colour_scattering/readings.json"
SAVED = HERE / "audit.json"


def permutations():
    """An edge transposition acts equally on the addresses of two separated copies."""
    cycles = np.zeros((9, 9), dtype=int)
    single = np.zeros((10, 10), dtype=int)
    common = np.zeros_like(cycles)
    for edge in range(10):
        a, b = edge, (edge+1) % 10
        for on in (False, True):
            p = np.arange(10)
            if on:
                p[a], p[b] = b, a
            single[np.arange(10), p] += 1
            for i in range(10):
                for j in range(10):
                    if i == j:
                        continue
                    r = (j-i) % 10
                    common[r-1, (p[j]-p[i]) % 10-1] += 1
                    # A single physical ring with two minority colours.
                    strip = list("B"*10)
                    strip[i], strip[j] = "R", "G"
                    if on:
                        strip[a], strip[b] = strip[b], strip[a]
                    assert strip.index("G") == p[j] and strip.index("R") == p[i]
                    out = (strip.index("G")-strip.index("R")) % 10
                    cycles[r-1, out-1] += 1
    np.testing.assert_array_equal(cycles, common)
    return single/20, cycles/200


def matrix(table):
    return np.array([[float(Fraction(x)) for x in row] for row in table])


def solve(kernel):
    # Sum the probabilities for stopping after n attempts, no matrix inversion.
    term = np.eye(len(kernel))/11
    total = term.copy()
    for _ in range(400):
        term = (10/11) * term @ kernel
        total += term
    assert (10/11)**401 < 3e-17
    return total


def analyze(main, control, modes, parity, kept, s):
    band = modes[:, np.arange(1, kept+1)[(np.arange(1, kept+1) % 2) == parity]-1]
    direction = (band[0] + (2*parity-1)*band[-1])/np.sqrt(2)
    response = np.linalg.inv(band.T @ control @ band) - np.linalg.inv(band.T @ main @ band)
    measured = response[0, 0]/direction[0]**2
    np.testing.assert_allclose(response, measured*np.outer(direction, direction), atol=1e-11, rtol=0)
    omitted = [i for i in range(kept+1, 10) if i % 2 == parity]
    h = sum(0.4*np.sin(i*np.pi/10)**2/(3-2*np.cos(i*np.pi/10)) for i in omitted)
    actual = parity/(1-parity*h)
    expected = actual - s/(1-s*h)
    assert abs(measured-expected) < 1e-10
    return measured, h


def audit(data):
    one, two = permutations()
    np.testing.assert_array_equal(one, matrix(data["one_red"]))
    np.testing.assert_array_equal(two, matrix(data["joint"]))
    # Free displacement, constructed on a ten-slot periodic register.
    walk = 2*one - np.eye(10)
    stopped = walk[1:, 1:]
    np.testing.assert_allclose(stopped, matrix(data["independent"]), atol=1e-15)
    reflected = stopped + np.diag(1-stopped.sum(axis=1))
    main = solve(two)
    item = next(s for s in data["scales"] if s["mu"] == "1")
    np.testing.assert_allclose(main[0], matrix([item["terminal_from_one"]])[0], atol=1e-14, rtol=0)
    ix = np.arange(1, 10)
    modes = np.sin(np.outer(ix, ix)*np.pi/10)/np.sqrt(5)
    results = {}
    for name, reference, s, t in [
        ("first_coincidence", solve(stopped), 0., 0.),
        ("return_from_coincidence", solve(walk)[1:, 1:], 2/3, 0.),
        ("reflect", solve(reflected), 1., 1.),
        ("common_commands", main, 1., 0.),
        ("half_reflect", solve((stopped+reflected)/2), 0.5, 0.5)]:
        row = []
        for count in [2, 4, 6, 8, 9]:
            plus, h = analyze(main, reference, modes, 1, count, s)
            minus, j = analyze(main, reference, modes, 0, count, t)
            contrast = plus-minus
            if name == "common_commands":
                assert abs(contrast) < 1e-12
            elif count < 8:
                assert contrast > 1-s+t + 1e-5
            if name == "first_coincidence":
                assert abs(plus-data["spatial"]["bands"][len(row)]["coupling"]) < 1e-10
            row.append(dict(modes=count, even=round(plus, 9), odd=round(minus, 9),
                            twice_exchange=round(contrast, 9)))
        results[name] = row
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--create", action="store_true")
    args = parser.parse_args()
    outcome = {"source_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
               "bands": audit(json.loads(SOURCE.read_text()))}
    text = json.dumps(outcome, indent=2, allow_nan=False) + "\n"
    if args.create:
        with SAVED.open("x") as f:
            f.write(text)
    elif SAVED.read_text() != text:
        raise SystemExit("Audit changed")
    for name, row in outcome["bands"].items():
        print(name, [entry["twice_exchange"] for entry in row])
