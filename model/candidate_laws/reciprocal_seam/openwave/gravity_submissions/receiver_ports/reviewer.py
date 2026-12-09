"""Check the two receiver ports by exact face-incidence matrices."""

from fractions import Fraction as Q
from pathlib import Path
import json
import sympy as sp

HERE = Path(__file__).resolve().parent


def run():
    if not __debug__:
        raise RuntimeError("Run with scientific assertions enabled")
    result = json.loads((HERE / "result.json").read_text())
    optics = HERE.parents[1] / "row_27/tagged_clock_survey"
    original = json.loads((optics / "source.json").read_text())
    rows = json.loads((HERE / "three_incident_faces.json").read_text())
    cycles = []
    for start in range(3):
        u, s = 249, start
        cycle = []
        admitted = True
        while u not in cycle:
            cycle.append(u)
            a = rows[str(u)]
            v = a["neighbors"][s]
            b = rows[str(v)]
            back = b["neighbors"].index(u)
            assert a["reverse"][s] == back
            admitted &= bool(
                a["core"]
                and b["core"]
                and a["ports"][s] >> 4 != 3
                and b["ports"][back] >> 4 != 3
            )
            if admitted:
                assert a["electric"][s] == -b["electric"][back]
            u, s = v, (back + 1) % 3
        assert u == 249 and s == start
        if admitted and set(cycle) != set(original["faces"][0]):
            cycles.append(cycle)
    assert len(cycles) == 1
    faces = original["faces"] + cycles
    edges = sorted(
        set(tuple(sorted((u, v))) for f in faces for u, v in zip(f, f[1:] + f[:1]))
    )

    def bond(a, b):
        s = sp.zeros(len(edges), 1)
        s[edges.index(tuple(sorted((a, b))))] = 1 if a < b else -1
        return s

    incidence = sp.Matrix.hstack(
        *(
            sum((bond(u, v) for u, v in zip(f, f[1:] + f[:1])), sp.zeros(len(edges), 1))
            for f in faces
        )
    )
    lap = incidence * incidence.T / 9

    # Zero initial magnetic difference. After one step the vector is (I-L)x.
    # Eliminating the magnetic variable gives the stated two-step recurrence.
    def propagate(input_vector):
        previous = input_vector
        field = previous - lap * previous
        out = []
        for _ in range(4):
            out.append(
                sp.Matrix([bond(251, 249).dot(field), bond(254, 249).dot(field)])
            )
            previous, field = field, 2 * field - lap * field - previous
        return out

    first = propagate(-bond(248, 251))
    other = propagate(bond(254, 242))
    scatter = propagate(4 * bond(203, 200))
    assert sp.Matrix.hstack(first[0], other[0]).det() == sp.Rational(1, 81)
    for step, k in [(3, 1), (4, 2)]:
        D, S = first[step - 1], scatter[step - 3]
        assert (
            list(map(str, D)) == result["direct"][k]
            and list(map(str, S)) == result["full_minus_parked_exchange"][k]
        )
        factor = sp.Matrix.hstack(S, D).det() * sp.Rational(9, 4)
        assert str(factor) == result["determinant_to_original_flux"][k]
        source = json.loads((optics / "material_scattering/result.json").read_text())
        for t in ["120", "540"]:
            for name, field in [
                ("held", "held_prediction"),
                ("equal_energy_controls", "equal_energy_prediction"),
            ]:
                old = source[name][t]["far_field_contrast"]
                lo, hi = [
                    Q(str(x)) for x in result["source_comparisons"][t][str(step)][field]
                ]
                assert (
                    lo <= Q(factor) * Q(str(old[0])) <= Q(factor) * Q(str(old[1])) <= hi
                )
    print(
        "Verified archivable neighboring face, two independent ports and both retarded gains."
    )


if __name__ == "__main__":
    run()
