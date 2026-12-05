"""Second method for the census: unit quaternions of the binary icosahedral group in exact Q(sqrt5).

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/spin_and_exchange/quaternion_census.py

The group, its Q(sqrt5) arithmetic and the icosahedron come from code/defect_particle_classes/exact.py. Classes by
brute-force conjugation, characters from SU(2) Chebyshev polynomials and their Galois conjugates. Shares no code
with census.py or lifts.py. Also: the multiplicity of 2 in 2 x 3' (the charge tilt of the weak levels is a component
of the weak adjoint 3') and the lifts that keep a weak line along a 2-, 3- and 5-fold axis. Writes
quaternion-census.json beside this file.
"""
import hashlib
import importlib.util
import json
import os
from fractions import Fraction as F
from pathlib import Path

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
EXACT = "code/defect_particle_classes/exact.py"
RELEASE = "20261203-electric-seams-v1"
_spec = importlib.util.spec_from_file_location("dpc_exact", ROOT / EXACT)
_exact = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_exact)
Q5, ZERO, ONE = _exact.Q5, _exact.ZERO, _exact.ONE
binary_icosahedral, qmul, qconj, qgalois = _exact.binary_icosahedral, _exact.qmul, _exact.qconj, _exact.qgalois
rotation, apply3, icosahedron = _exact.rotation, _exact.apply3, _exact.icosahedron

HERE = Path(__file__).resolve().parent


def cheb(n, a):
    """U_n(a) = character of the spin-n/2 representation at a unit quaternion of scalar part a."""
    u0, u1 = ONE, a * 2
    if n == 0:
        return u0
    for _ in range(n - 1):
        u0, u1 = u1, a * 2 * u1 - u0
    return u1


def main():
    G = binary_icosahedral()
    assert len(G) == 120
    # conjugacy classes
    seen, classes = set(), []
    for g in G:
        if g in seen:
            continue
        cl = {qmul(qmul(x, g), qconj(x)) for x in G}
        seen |= cl
        classes.append(sorted(cl, key=lambda q: tuple((c.a, c.b) for c in q)))
    assert len(classes) == 9 and sorted(map(len, classes)) == [1, 1, 12, 12, 12, 12, 20, 20, 30]
    verts, edges, faces = icosahedron()
    vidx = {v: i for i, v in enumerate(verts)}

    def portmap(q):
        R = rotation(q)
        return [vidx[apply3(R, v)] for v in verts]

    def chars(q):
        a, sa = q[0], q[0].galois()
        t = {"1": ONE, "2": cheb(1, a), "3": cheb(2, a), "4'": cheb(3, a), "5": cheb(4, a), "6": cheb(5, a),
             "2'": cheb(1, sa), "3'": cheb(2, sa)}
        t["4"] = cheb(6, a) - t["3'"]
        g = portmap(q)
        signed = sum((1 if g[a_] == a_ else -1) for a_, b_ in edges if {g[a_], g[b_]} == {a_, b_})
        fset = {f: i for i, f in enumerate(faces)}
        fixed_faces = 0
        for f in faces:
            img = tuple(g[p] for p in f)
            rots = {img, img[1:] + img[:1], img[2:] + img[:2]}
            if f in rots:
                fixed_faces += 1
            else:
                assert sorted(img) != sorted(f)
        directed = sum(1 for a_, b_ in edges for x, y in ((a_, b_), (b_, a_)) if (g[x], g[y]) == (x, y))
        R = rotation(q)
        trR = R[0][0] + R[1][1] + R[2][2]
        # slow band: projector V^T V / (4|v|^2) on the port space, |v|^2 = (5+sqrt5)/2
        n2 = sum((c * c for c in verts[0]), ZERO)
        assert n2 * Q5(F(1, 2), F(-1, 10)) == ONE   # 1/|v|^2 = (5-sqrt5)/10
        slow = ZERO
        for p in range(12):
            dot = sum((x * y for x, y in zip(verts[g[p]], verts[p])), ZERO)
            slow = slow + dot * Q5(F(1, 8), F(-1, 40))   # 1/(4|v|^2) = (5-sqrt5)/40
        return t, {"ports": sum(g[p] == p for p in range(12)), "signed_seams": signed, "faces": fixed_faces,
                   "directed_collars": directed, "trR": trR, "slow_band": slow}

    table = []
    for cl in classes:
        t, rec = chars(cl[0])
        for q in cl[1:3]:
            t2, rec2 = chars(q)
            assert all(t2[k] == t[k] for k in t) and rec2 == rec
        table.append((len(cl), t, rec))
    names = ["1", "2", "2'", "3", "3'", "4", "4'", "5", "6"]

    def inner(f, h):
        s = ZERO
        for size, t, rec in table:
            s = s + f(t, rec) * h(t, rec) * size      # all characters of 2I are real
        return Q5(s.a / 120, s.b / 120)
    for a in names:
        for b in names:
            assert inner(lambda t, r: t[a], lambda t, r: t[b]) == (ONE if a == b else ZERO), (a, b)
    assert all(rec["trR"] == t["3"] and rec["slow_band"] == t["3"] for _, t, rec in table)

    def decompose(f):
        out = {}
        for nm in names:
            m = inner(f, lambda t, r, nm=nm: t[nm])
            assert m.b == 0 and m.a.denominator == 1 and m.a >= 0
            if m.a:
                out[nm] = int(m.a)
        return out
    spaces = {
        "weak levels (charge 0 and -e)": lambda t, r: t["2'"],
        "colour levels (charge +e/3)": lambda t, r: t["3"],
        "determinant double (charge -e)": lambda t, r: ONE,     # det of an SU(2) matrix
        "port address (12)": lambda t, r: Q5(r["ports"]),
        "collar orientation and seam flux, signed seams (30)": lambda t, r: Q5(r["signed_seams"]),
        "oriented collar records (60 directed seams)": lambda t, r: Q5(r["directed_collars"]),
        "oriented faces (20)": lambda t, r: Q5(r["faces"]),
        "slow band of thm:rank-three (5 - sqrt5)": lambda t, r: r["slow_band"],
        "clock pair orbit: uniform + slow band": lambda t, r: ONE + r["slow_band"],
    }
    census = {k: decompose(f) for k, f in spaces.items()}
    joint = {}
    for k in ("port address (12)", "collar orientation and seam flux, signed seams (30)", "oriented faces (20)",
              "oriented collar records (60 directed seams)", "slow band of thm:rank-three (5 - sqrt5)"):
        joint["weak levels x " + k] = decompose(lambda t, r, f=spaces[k]: t["2'"] * f(t, r))
    # Wigner-Eckart: the charge tilt sigma_z on the weak levels is a component of the weak adjoint (3')
    we = {"mult_2_in_2x3'": inner(lambda t, r: t["2"] * t["3'"], lambda t, r: t["2"]).a,
          "mult_2'_in_2'x3'": inner(lambda t, r: t["2'"] * t["3'"], lambda t, r: t["2'"]).a,
          "mult_4'_in_4'x3'": inner(lambda t, r: t["4'"] * t["3'"], lambda t, r: t["4'"]).a,
          "mult_6_in_6x3'": inner(lambda t, r: t["6"] * t["3'"], lambda t, r: t["6"]).a,
          "mult_2_in_2x3": inner(lambda t, r: t["2"] * t["3"], lambda t, r: t["2"]).a}
    # stabilizers in the weak lift S(sigma q) of a line along a 2-fold, 3-fold and 5-fold axis of the frame
    def stab(axis):
        cnt = 0
        for q in G:
            sq = qgalois(q)
            vec = sq[1:]
            # S(sigma q) keeps the line of Bloch vector n iff the vector part of sigma q is parallel to n
            cross = (vec[1] * axis[2] - vec[2] * axis[1], vec[2] * axis[0] - vec[0] * axis[2],
                     vec[0] * axis[1] - vec[1] * axis[0])
            if all(c == ZERO for c in cross):
                cnt += 1
        return cnt
    phi = Q5(F(1, 2), F(1, 2))
    stabilizers = {"2-fold coordinate axis (0,0,1) (the registered electric axis)": stab((ZERO, ZERO, ONE)),
                   "3-fold axis (1,1,1)": stab((ONE, ONE, ONE)),
                   "5-fold axis through a conjugate-frame port": stab((ZERO, ONE, phi.galois()))}
    z = next(cl[0] for cl in classes if len(cl) == 1 and cl[0][0] == -ONE)
    result = {"release": RELEASE, "release_data_read": False, "seed": None,
              "inputs_sha256": {EXACT: hashlib.sha256((ROOT / EXACT).read_bytes()).hexdigest()},
              "group_order": 120, "class_sizes": [len(c) for c in classes],
              "class_table": [{"size": s, "characters": {k: repr(v) for k, v in t.items()},
                               "records": {k: repr(v) for k, v in r.items()}} for s, t, r in table],
              "census": census, "joint_spaces": joint, "wigner_eckart": {k: str(v) for k, v in we.items()},
              "lifts_keeping_a_weak_line": stabilizers,
              "full_turn_on_weak_levels_scalar_part_after_galois_map": repr(qgalois(z)[0])}
    (HERE / "quaternion-census.json").write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps({k: result[k] for k in ("census", "joint_spaces", "wigner_eckart", "lifts_keeping_a_weak_line")},
                     indent=1))


if __name__ == "__main__":
    main()
