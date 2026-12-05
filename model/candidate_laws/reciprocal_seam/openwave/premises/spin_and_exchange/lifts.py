"""The 120 signed rechartings of one Reciprocal Seam cell, exact, from the registered vertex-turn words.

Imported by census.py, charge_average.py and isotypic.py. Running it alone checks the lifts and prints one line.

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/spin_and_exchange/lifts.py

The registered pulse (coupled/make_tables.py) is pulse(p, t) = I + (e^{it} - 1) P_p + (e^{-it} - 1) Q_p with
P_p = (I - v v^T - i[v]x)/2 on the colour block and Q_p = (I + w.sigma)/2 on the weak block (unit frame vectors),
and the vertex turn is rot[p] = pulse(opp(p), -2pi/5) pulse(p, 2pi/5). The same products are written here in
closed form over Q(sqrt5, i) and checked against a float replica of the registered lines. Each lift is the product
of vertex turns along one of the two words that the registered certificate atomic-rechart.json gives for each of
the sixty proper port maps. The port term is a declared intervention on the carried code (current_epoch.py,
port_generators); the certificate scope states that its realization as a source-owned actuator is a separate
premise.
"""
import json
import os
import sys
from pathlib import Path

import numpy as np
import sympy as sp

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))
from model.experiments.joined_seam.current_epoch import oriented_cell_frames, PAULI  # noqa: E402

S5 = sp.sqrt(5)
PHI = (1 + S5) / 2
COS72 = (S5 - 1) / 4
CERT = ROOT / "model/candidate_laws/reciprocal_seam/coupled/gauge/atomic-rechart.json"


def cross(v):
    x, y, z = v
    return sp.Matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])


def galois(expr):
    return sp.expand(sp.sympify(expr).xreplace({S5: -S5}))


def exact_vertex_turns(v, w):
    """rot[p] in closed form: colour = rotation by 72 degrees about v_p, weak = cos72 I - i (phi/2) w_p.sigma."""
    norm2 = sp.expand(v[:, 0].dot(v[:, 0]))          # (5+sqrt5)/2
    wnorm2 = sp.expand(w[:, 0].dot(w[:, 0]))         # (5-sqrt5)/2
    assert sp.simplify(norm2 - (5 + S5) / 2) == 0 and sp.simplify(wnorm2 - (5 - S5) / 2) == 0
    sin72 = sp.sqrt(10 + 2 * S5) / 4                 # sin72/|v| = 1/2 and sin72/|w| = phi/2, exactly
    assert sp.simplify((sin72 / sp.sqrt(norm2)) ** 2 - sp.Rational(1, 4)) == 0
    assert sp.simplify((sin72 / sp.sqrt(wnorm2)) ** 2 - PHI ** 2 / 4) == 0
    rot = []
    for p in range(12):
        vp, wp = v[:, p], w[:, p]
        proj = vp * vp.T * (5 - S5) / 10   # v v^T / |v|^2 with the radical cleared
        assert (proj * proj - proj).applyfunc(sp.expand) == sp.zeros(3)
        colour = proj + COS72 * (sp.eye(3) - proj) + cross(vp) / 2
        weak = COS72 * sp.eye(2) - sp.I * (PHI / 2) * sum((c * m for c, m in zip(wp, PAULI)), sp.zeros(2))
        rot.append((colour.applyfunc(sp.expand), weak.applyfunc(sp.expand)))
    return rot


def registered_float_turns():
    """Replica of the lines of coupled/make_tables.py that build `rot` and `H`."""
    real, other = (np.array(x.evalf(), dtype=float).T for x in oriented_cell_frames())
    real /= np.linalg.norm(real, axis=1)[:, None]
    other /= np.linalg.norm(other, axis=1)[:, None]
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)
    projectors = []
    for v, w in zip(real, other, strict=True):
        x, y, z = v
        cr = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        p = np.zeros((5, 5), complex)
        q = p.copy()
        p[:3, :3] = (np.eye(3) - np.outer(v, v) - 1j * cr) / 2
        q[3:, 3:] = (np.eye(2) + np.einsum('i,ijk->jk', w, pauli)) / 2
        projectors.append((p, q))

    def pulse(p, t):
        P, Q = projectors[p]
        return np.eye(5) + np.expm1(1j * t) * P + np.expm1(-1j * t) * Q
    H = np.array([p - q for p, q in projectors])
    opposite = [int(np.argmin(np.linalg.norm(real + v, axis=1))) for v in real]
    rot = np.array([pulse(opposite[p], -2 * np.pi / 5) @ pulse(p, 2 * np.pi / 5) for p in range(12)])
    return rot, H


def block(colour, weak):
    m = sp.zeros(5)
    m[:3, :3] = colour
    m[3:, 3:] = weak
    return m


def mul(a, b):
    return ((a[0] * b[0]).applyfunc(sp.expand), (a[1] * b[1]).applyfunc(sp.expand))


def key(el):
    return tuple(str(x) for x in list(el[0]) + list(el[1]))


def lifts():
    v, w = oriented_cell_frames()
    rot = exact_vertex_turns(v, w)
    frot, H = registered_float_turns()
    for p in range(12):
        ex = np.array(block(*rot[p]).evalf(), dtype=complex)
        assert np.max(abs(ex - frot[p])) < 1e-12, p
    cert = json.loads(CERT.read_bytes())
    ident = (sp.eye(3), sp.eye(2))
    out = []
    for row in cert["port_maps_and_native_word_witnesses"]:
        g = row["map"]
        pair = []
        for word in row["vertex_generator_words"]:
            u = ident
            for p in word:
                u = mul(rot[p], u)
            uc, uw = u
            # exact covariance u H_p u^dag = H_{g(p)} on the frame data (|v|, |w| common to all ports)
            for p in range(12):
                assert (uc * v[:, p] - v[:, g[p]]).applyfunc(sp.expand) == sp.zeros(3, 1)
                ws = sum((c * m for c, m in zip(w[:, p], PAULI)), sp.zeros(2))
                wq = sum((c * m for c, m in zip(w[:, g[p]], PAULI)), sp.zeros(2))
                assert (uw * ws * uw.H - wq).applyfunc(sp.expand) == sp.zeros(2)
            assert (uc.T * uc).applyfunc(sp.expand) == sp.eye(3) and sp.expand(uc.det()) == 1
            assert (uw * uw.H).applyfunc(sp.expand) == sp.eye(2) and sp.expand(uw.det()) == 1
            uf = np.array(block(*u).evalf(), dtype=complex)
            assert np.max(abs(uf @ H @ uf.conj().T - H[list(g)])) < 1e-10
            pair.append({"map": tuple(g), "word": tuple(word), "colour": uc, "weak": uw})
        # the two lifts of one map differ by rho(z) = diag(1, 1, 1, -1, -1)
        assert pair[0]["colour"] == pair[1]["colour"]
        assert (pair[0]["weak"] + pair[1]["weak"]).applyfunc(sp.expand) == sp.zeros(2)
        out.extend(pair)
    keys = {key((e["colour"], e["weak"])) for e in out}
    assert len(keys) == 120
    # the two smallest generating vertex turns of the certificate (ports 2 and 6) generate all 120 lifts
    gens = [rot[p] for p in cert["smallest_tested_generating_ports"]]
    reached, frontier = {key(ident): ident}, [ident]
    while frontier:
        nxt = []
        for a in frontier:
            for g in gens:
                b = mul(g, a)
                if key(b) not in reached:
                    reached[key(b)] = b
                    nxt.append(b)
        frontier = nxt
    assert set(reached) == keys
    return v, w, rot, out


if __name__ == "__main__":
    lifts()
    print("120 exact signed lifts: covariant, unit determinant, generated by the vertex turns at ports 2 and 6; "
          "float replica of make_tables agrees to 1e-12")
