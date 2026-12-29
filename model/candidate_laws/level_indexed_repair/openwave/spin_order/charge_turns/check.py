"""Verify both native archives and the two finite comparison identities."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
import runpy

from sympy import I, Matrix, eye, simplify, sqrt, symbols, trace, zeros

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
APERTURE = LAW / "experiments/particle_identification/matter/spin/turn_aperture"


def weak_doublet():
    pauli = [Matrix([[0, 1], [1, 0]]), Matrix([[0, -I], [I, 0]]), Matrix.diag(1, -1)]
    n = symbols("x y z", real=True)
    norm = sum(t**2 for t in n)
    charge_axis = sum((t * s for t, s in zip(n, pauli)), start=zeros(2))
    charge = (eye(2) + charge_axis) / 2
    for t, gate in zip(n, pauli):
        # Signs and scalar phases of a gate cancel in this probability.
        assert simplify(trace(charge * gate * charge * gate) - t**2 - (1 - norm) / 2) == 0
    for p in pauli:
        assert sum((g * p * g for g in [eye(2), *pauli]), start=zeros(2)) == zeros(2)


def fifth_turn():
    result = runpy.run_path(str(APERTURE / "read.py"))["run"]()
    assert result["detector"] == 2181 and result["calibration"] == [6, 0]
    p = [Fraction(n, 6) for n in [6, *result["heldHitsOfSix"]]]
    assert p == [1, Fraction(2, 3), Fraction(1, 3), Fraction(1, 3), Fraction(2, 3)]
    cosine = (sqrt(5) - 1) / 4
    second_cosine = 2 * cosine**2 - 1
    ratio = simplify((1 - second_cosine) / (1 - cosine))
    assert simplify(ratio - (3 + sqrt(5)) / 2) == 0
    first_gap = p[0] - (p[1] + p[4]) / 2
    second_gap = p[0] - (p[2] + p[3]) / 2
    witness = simplify(ratio * first_gap - second_gap)
    assert simplify(witness - (ratio - 2) / 3) == 0 and witness.is_positive
    error = simplify(witness / (2 * ratio))
    contamination = simplify(witness / ratio)
    assert error > Fraction(3934, 100000) and contamination > Fraction(7868, 100000)
    # The background bound can be reached with perfect direct calibration.
    # A background clicks at 0 and ±2 only. The remainder follows a pure
    # weak doublet with 1 - amp sin²(kπ/5) charged returns.
    sin_squared = (1 - cosine) / 2
    amplitude = simplify(second_gap / ((1 - contamination) * ratio * sin_squared))
    assert 0 <= amplitude <= 1
    assert simplify((1 - contamination) * amplitude * sin_squared + contamination - first_gap) == 0
    return float(error), float(contamination)


def local_work():
    raw = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    f, group, _ = runpy.run_path(str(APERTURE / "read.py"))["group_and_stars"]()
    layout = raw["layout"]
    turns = set(map(tuple, layout["turns"]))
    assert len(turns) == 4 and turns <= group
    assert all(tuple(a[i] for i in b) in turns for a in turns for b in turns)
    assert all(all(g[g[i]] == i for i in range(12)) for g in turns)
    assert len(raw["trials"]) == 12
    results = []
    for j, (g, guide, (w, closer)) in enumerate(zip(
        layout["turns"], layout["guides"], layout["detectors"], strict=True
    )):
        launch = layout["launch"]
        source, target = guide[0], guide[-1]
        face = next(i for i, triple in enumerate(f) if set(triple) == {g[v] for v in f[0]})
        # At three refinements the corner child is at offset 16 times
        # its original position. The next two descents take child zero.
        assert source == 0 and target == 2 * (64 * face + 16 * f[face].index(g[0]))
        chain = [launch, *guide, w]
        assert len(set([*chain, closer])) == len(chain) + 1
        witnesses = {}
        for arm in ("launch", "held", "replace"):
            pages = raw["trials"][f"{j}/{arm}"]
            received, issued = Counter(), Counter()
            local = {}
            for station, tape in pages.items():
                u = int(station)
                near, priority = raw["rosters"][station]
                events = []
                for op in bytes.fromhex(tape):
                    assert op < 6
                    if op < 3:
                        issued[u, near[op]] += 1
                        events.append(("send", near[op]))
                    else:
                        received[priority[op-3], u] += 1
                        events.append(("receive", priority[op-3]))
                local[u] = events
            expected = [(closer, w)]
            if arm == "launch":
                expected += list(zip(chain, chain[1:]))
                assert local[target] == [("receive", chain[-3]), ("send", w)]
            if arm == "replace":
                expected.append((target, w))
                assert local[target] == [("send", w)]
            assert issued == received == Counter(expected)
            at_w = [("receive", closer)]
            if arm != "held":
                at_w.insert(0, ("receive", target))
            assert local[w] == at_w
            witnesses[arm] = pages[str(w)]
        assert witnesses["launch"] == witnesses["replace"] != witnesses["held"]
        results.append((target, len(guide) - 1, w))
    return results


if __name__ == "__main__":
    weak_doublet()
    error, fraction = fifth_turn()
    print(f"2181: maximum probability error at least {error:.8f}; other-response fraction at least {fraction:.8f}.")
    print("Triangle images, guide transfers and closing witnesses:", local_work())
