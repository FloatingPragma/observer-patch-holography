"""The phase that a carried charge acquires from the flux of a face, on the declared construction.

    python3 -B model/candidate_laws/reciprocal_seam/openwave/row_31/loop_phase/loop_phase.py            # writes loop-phase.json
    python3 -B model/candidate_laws/reciprocal_seam/openwave/row_31/loop_phase/loop_phase.py --verify   # recomputes, compares, writes nothing

Experiment E31-A of solutions/row_31.md and E05a of solutions/row_05.md. The pre-registration is prereg.json.

Observers. S installs a sharp incident word (k units of e circulating around one face, k = +1, 0, -1) and waits
one field step. P holds one stock in two alternatives under a control bit. R recombines the alternatives with every
seam and face register unread and records one bit in phase and one in quadrature.

Construction. Declared construction of SPEC.md: the face chart with area weights (c2), one field step per
comparison round (c3), the quantization with the bracket {E_s, Phi_f} = C_sf, one action unit kappa and the
seam-local electric factor (c4), the vacuum of the conserved quadratic form (c5). Declarations of this test: a
booked full exchange displaces its seam reading by the registered shift of swap_term (T1), the incident word of S
is the mean of a displaced vacuum (T2), the reader leaves the field unread (T3).

Method. Each exchange is a displacement operator K(d, t) = exp(-i d.a(t)/kappa) of the seam potentials a, with
[E_s, a_t] = i kappa delta_st, a(t+1) = a(t) - h E(t) and Phi = C^T a. The overlap of the field states of the two
alternatives is a vacuum expectation of a product of such operators, V exp(i theta):
    theta = (h / 2 kappa) sum_{a<b} s(a, b)     over the operators in their order,
    s(a, b) = + sum_{m = t_b}^{t_a - 1} <d_a, R(m - t_b) d_b>   for t_a > t_b,
              - sum_{m = t_a}^{t_b - 1} <d_b, R(m - t_a) d_a>   for t_a < t_b,     0 for t_a = t_b,
with R(n) d the seam readings n field steps after a kick d on a blank field (exact rationals), and
    V = exp(-Q / 2 kappa),  Q the vacuum quadratic form of the difference of the two classical field words.
R reads p = (1 + V cos theta)/2 in phase and p_q = (1 - V sin theta)/2 in quadrature.

Second method. Brute force on hand-made charts with three faces: truncated Fock spaces of two local oscillators,
the step unitary, the displacement operators and the charge-sector phases as explicit matrices.
"""
import argparse
import hashlib
import json
import os
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RER_ROOT") or HERE.parents[5])
RS = "model/candidate_laws/reciprocal_seam"
PREMISE = ROOT / RS / "openwave/premises/seam_field_on_matter"
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(PREMISE))

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, ElectricField, swap_term  # noqa: E402

RELEASE = "20261203-electric-seams-v1"
SEED = 2026120113
INPUTS = [
    f"{RS}/SPEC.md", f"{RS}/electric.py", f"{RS}/runs/manifest.json", f"{RS}/runs/level1-seed2026120113.npz",
    f"{RS}/openwave/premises/seam_field_on_matter/alternatives.py",
    f"{RS}/openwave/premises/seam_field_on_matter/interference.json",
    f"{RS}/openwave/premises/seam_field_on_matter/action-sign.json",
    f"{RS}/openwave/row_31/loop_phase/prereg.json",
]
MANIFEST_SHA256 = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
ARCHIVE_SHA256 = "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e"

H = F(1, 3)
KAPPA = 18
SETTINGS = {"forward": 1, "blank": 0, "reverse": -1}
WEAK_UP, WEAK_DOWN, COLOUR = 4, 5, 1
STOCKS = {"lower weak single": WEAK_DOWN, "upper weak single": WEAK_UP, "colour single": COLOUR}
RECEIPT = HERE / "loop-phase.json"


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


# ---------------------------------------------------------------------------------------------------- chart

class FieldChart:
    """Owners, seams in stored orientation (the reading at the first owner toward the second), faces as lists of
    (seam, sign) with sign +1 where the face runs along the stored orientation, and face areas."""

    def __init__(self, owners, seams, faces, areas):
        self.owners, self.seams = list(owners), [tuple(s) for s in seams]
        self.faces, self.area = [list(f) for f in faces], [F(a) for a in areas]
        self.S, self.Fn = len(self.seams), len(self.faces)
        self._traj = {}

    def zero(self):
        return (F(0),) * self.S

    def curl(self, E):
        return [sum(sg * E[s] for s, sg in face) for face in self.faces]

    def step(self, E, b, h=H):
        """One field step of the specification: B' = B - (h/A) C^T E, then E' = E + h C B'."""
        circ = self.curl(E)
        b = [b[f] - h / self.area[f] * circ[f] for f in range(self.Fn)]
        E = list(E)
        for f, face in enumerate(self.faces):
            for s, sg in face:
                E[s] += h * sg * b[f]
        return tuple(E), b

    def trajectory(self, d, steps):
        """Seam readings and face readings 0 .. steps field steps after a kick d on a blank field."""
        known = self._traj.setdefault(d, [(d, [F(0)] * self.Fn)])
        while len(known) <= steps:
            known.append(self.step(*known[-1]))
        return known

    def column(self, f):
        col = [F(0)] * self.S
        for s, sg in self.faces[f]:
            col[s] += sg
        return tuple(col)

    def matrices(self):
        C = np.zeros((self.S, self.Fn))
        for f, face in enumerate(self.faces):
            for s, sg in face:
                C[s, f] += sg
        G = np.zeros((self.S, len(self.owners)))
        index = {o: i for i, o in enumerate(self.owners)}
        for s, (a, b) in enumerate(self.seams):
            G[s, index[a]], G[s, index[b]] = 1.0, -1.0
        return C, G, np.array([float(a) for a in self.area])

    def kick(self, seam, frm, shift):
        """Displacement of the stored reading of `seam` when the reading at owner `frm` toward the other end
        changes by `shift`."""
        a, _ = self.seams[seam]
        d = [F(0)] * self.S
        d[seam] = F(shift) if frm == a else -F(shift)
        return tuple(d)


def add(u, v, sign=1):
    return tuple(x + sign * y for x, y in zip(u, v, strict=True))


def neg(u):
    return tuple(-x for x in u)


def dot(u, v):
    return sum(x * y for x, y in zip(u, v, strict=True) if x and y)


def exchange_shift(stock, partner):
    """Registered flux shift of a booked full exchange, read at the owner that gives the stock away."""
    return swap_term(stock, partner, 0).flux


# -------------------------------------------------------------------------------------------- closed forms

def pair_sum(chart, ops):
    """sum_{a<b} s(a, b) over the displacement operators (d, t) in their operator order. Exact."""
    total = F(0)
    for i, (da, ta) in enumerate(ops):
        for db, tb in ops[i + 1:]:
            if ta > tb:
                traj = chart.trajectory(db, ta - tb)
                total += sum(dot(da, traj[n][0]) for n in range(ta - tb))
            elif ta < tb:
                traj = chart.trajectory(da, tb - ta)
                total -= sum(dot(db, traj[n][0]) for n in range(tb - ta))
    return total


def phase_kappa(chart, background, alt0, alt1):
    """kappa * theta of the overlap <alternative 0 | alternative 1>, an exact rational. Each alternative is a list
    of (d, t); the incident word is a kick at t = 0 on the vacuum."""
    ops = [(neg(background), 0)]
    ops += [(neg(d), t) for d, t in sorted(alt0, key=lambda x: x[1])]
    ops += [(d, t) for d, t in sorted(alt1, key=lambda x: -x[1])]
    ops += [(background, 0)]
    return H / 2 * pair_sum(chart, ops)


def phase_kappa_from_records(chart, background, alt0, alt1, gauge=None):
    """The same number from classical records: minus the sum over exchanges of d . A(t), with A the running sum
    A(t) = A(0) - h (E(0) + ... + E(t-1)) of each seam's own readings of the incident field, plus the part that
    the exchanges of P give among themselves. `gauge` adds a gradient to A(0)."""
    last = max([t for _, t in alt0 + alt1] + [0])
    traj = chart.trajectory(background, last)
    a0 = gauge or chart.zero()

    def potential(t):
        A = a0
        for m in range(t):
            A = add(A, tuple(H * x for x in traj[m][0]), -1)
        return A

    mean = -sum(dot(d, potential(t)) for d, t in alt1) + sum(dot(d, potential(t)) for d, t in alt0)
    own = [(neg(d), t) for d, t in sorted(alt0, key=lambda x: x[1])]
    own += [(d, t) for d, t in sorted(alt1, key=lambda x: -x[1])]
    return mean + H / 2 * pair_sum(chart, own)


def net_word(chart, alt0, alt1):
    """Classical field word of alternative 1 minus that of alternative 0 at the last exchange."""
    events = [(t, d) for d, t in alt1] + [(t, neg(d)) for d, t in alt0]
    last = max(t for t, _ in events)
    E, b = chart.zero(), [F(0)] * chart.Fn
    for t in range(min(t for t, _ in events), last + 1):
        for tt, d in events:
            if tt == t:
                E = add(E, d)
        if t < last:
            E, b = chart.step(E, b)
    return E, b


class Vacuum:
    """Covariance of the vacuum of the conserved quadratic form at kappa = 1, in the face variables q (E = E_G +
    C q) and Phi: X = <q q>, Z = <{q, Phi}>/2, P = <Phi Phi>. Double precision."""

    def __init__(self, chart, h=float(H)):
        self.C, self.G, self.A = chart.matrices()
        sA = np.sqrt(self.A)
        K = self.C / sA[None, :]
        w, U = np.linalg.eigh(K.T @ K)
        keep = w > 1e-9 * max(1.0, w[-1])
        self.zero_modes = int((~keep).sum())
        if h * h * w[-1] >= 4.0:
            raise ValueError("The step is unstable on this chart")
        w, U = w[keep], U[:, keep]
        Om = np.sqrt(w * (1.0 - h * h * w / 4.0))
        self.h2w_max = float(h * h * w[-1])
        self.X = (U / (2.0 * Om)) @ U.T / np.outer(sA, sA)
        self.Z = (U * (h * w / (4.0 * Om))) @ U.T * np.outer(1.0 / sA, sA)
        self.P = (U * (w / (2.0 * Om))) @ U.T * np.outer(sA, sA)

    def visibility(self, chart, alt0, alt1, kappa):
        E, b = net_word(chart, alt0, alt1)
        if not any(E) and not any(b):
            return 1.0
        E = np.array([float(x) for x in E])
        dq, *_ = np.linalg.lstsq(self.C, E, rcond=None)
        if np.abs(self.C @ dq - E).max() > 1e-9:
            raise ValueError("The two alternatives end in different charge sectors")
        dPhi = self.A * np.array([float(x) for x in b])
        quad = float(dPhi @ self.X @ dPhi - 2.0 * dPhi @ (self.Z @ dq) + dq @ self.P @ dq)
        return float(np.exp(-quad / (2.0 * kappa)))


def reading(V, theta):
    """In phase and in quadrature (a quarter turn on alternative 1)."""
    return 0.5 * (1.0 + V * np.cos(theta)), 0.5 * (1.0 - V * np.sin(theta))


# ------------------------------------------------------------------------------------------------ carriers

def cell_chart():
    """The twelve-port cell of row 05 and of the premise test: 30 seams, 20 triangular faces, unit weight."""
    from alternatives import cell_chart as registered_cell

    reg = registered_cell()
    index = dict(reg.eindex)
    faces = []
    for face in reg.faces:
        faces.append([(index[tuple(sorted((a, b)))], 1 if a < b else -1) for a, b in zip(face, face[1:] + face[:1])])
    chart = FieldChart(reg.ports, reg.edges, faces, [1] * len(faces))
    chart.face_names = list(reg.faces)
    chart.registered = reg
    return chart


def level1_chart():
    """The complete Level 1 sphere of the registered run with the c2 chart: native faces (orbits of the dart map)
    joined across every gateway that is no seam, area equal to the corner count over six."""
    assert digest(ROOT / RS / "runs/manifest.json") == MANIFEST_SHA256, "different run manifest"
    assert digest(ROOT / RS / "runs/level1-seed2026120113.npz") == ARCHIVE_SHA256, "different Level 1 archive"
    with np.load(ROOT / RS / "runs/level1-seed2026120113.npz", allow_pickle=False) as archive:
        graph, reverse, rows = archive["neighbors"], archive["reverse"], archive["primary_rows"]
    n = len(rows)
    slots = np.arange(3)[None, :]
    mutual = (((rows[:, 7, None] >> slots) & (rows[graph, 7] >> reverse)) & 1).astype(bool)
    native, sizes = -np.ones((n, 3), dtype=int), []
    for a in range(n):
        for t in range(3):
            if native[a, t] >= 0:
                continue
            x, y, k = a, t, 0
            while native[x, y] < 0:
                native[x, y] = len(sizes)
                k += 1
                x, y = int(graph[x, y]), (int(reverse[x, y]) + 1) % 3
            assert (x, y) == (a, t), "the dart map does not close"
            sizes.append(k)
    parent = list(range(len(sizes)))

    def find(u):
        while parent[u] != u:
            parent[u] = parent[parent[u]]
            u = parent[u]
        return u

    for a in range(n):
        for t in range(3):
            if not mutual[a, t]:
                u, v = find(native[a, t]), find(native[graph[a, t], reverse[a, t]])
                if u != v:
                    parent[max(u, v)] = min(u, v)
    group = [find(u) for u in range(len(sizes))]
    ids = {g: i for i, g in enumerate(sorted(set(group)))}
    corners = [0] * len(ids)
    for u, g in enumerate(group):
        corners[ids[g]] += sizes[u]
    seams, faces, bridges = [], [[] for _ in ids], []
    for a in range(n):
        for t in range(3):
            b = int(graph[a, t])
            if mutual[a, t] and a < b:
                s = len(seams)
                seams.append((a, b))
                left, right = ids[group[native[a, t]]], ids[group[native[b, reverse[a, t]]]]
                if left == right:
                    bridges.append((a, b))
                else:
                    faces[left].append((s, 1))
                    faces[right].append((s, -1))
    chart = FieldChart(range(n), seams, faces, [F(c, 6) for c in corners])
    chart.corners, chart.bridges = corners, bridges
    chart.pentagons = sum(1 for k in sizes if k == 5)
    chart.native_faces = len(sizes)
    return chart


def theta_chart():
    """Two owners joined by three gateways: three faces of area 1/3 (hand-made, for the brute force)."""
    faces = [[(0, 1), (1, -1)], [(1, 1), (2, -1)], [(2, 1), (0, -1)]]
    return FieldChart([0, 1], [(0, 1)] * 3, faces, [F(1, 3)] * 3)


def tetra_cut_chart():
    """Tetrahedron with gateway 2-3 abstained: two triangles of area 1/2 and one face of area 1 (hand-made, an
    addition after the pre-registration: its two radiative modes are not degenerate)."""
    seams = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]
    faces = [[(0, 1), (3, 1), (1, -1)],            # 0 -> 1 -> 2 -> 0
             [(0, -1), (2, 1), (4, -1)],           # 0 -> 3 -> 1 -> 0
             [(1, 1), (3, -1), (4, 1), (2, -1)]]   # 0 -> 2 -> 1 -> 3 -> 0
    return FieldChart([0, 1, 2, 3], seams, faces, [F(1, 2), F(1, 2), F(1)])


def seam_index(chart, a, b):
    hits = [s for s, e in enumerate(chart.seams) if set(e) == {a, b}]
    assert len(hits) == 1, (a, b)
    return hits[0]


def word(chart, entries):
    """Seam word from {(a, b): value}, the value read at a toward b."""
    w = [F(0)] * chart.S
    for (a, b), value in entries.items():
        s = seam_index(chart, a, b)
        w[s] += F(value) if chart.seams[s][0] == a else -F(value)
    return tuple(w)


def loop_word(chart, cycle, value):
    """`value` on every seam of the closed route in the sense of the route."""
    return word(chart, {(a, b): value for a, b in zip(cycle, cycle[1:] + cycle[:1])})


def route_kicks(chart, hops, stock, times):
    """Displacements of the booked full exchanges that carry `stock` along `hops` past neutral upper singles."""
    shift = exchange_shift(stock, WEAK_UP)
    return [(chart.kick(seam_index(chart, a, b), a, shift), t) for (a, b), t in zip(hops, times, strict=True)]


def face_of_route(chart, hops):
    """Index of the face whose seams are those of the route, and w = +1 when the route runs in its sense."""
    seams = {seam_index(chart, a, b) for a, b in hops}
    hits = [f for f, face in enumerate(chart.faces) if {s for s, _ in face} == seams]
    if len(hits) != 1:
        return None, None
    f = hits[0]
    signs = {s: sg for s, sg in chart.faces[f]}
    along = {(1 if chart.seams[seam_index(chart, a, b)][0] == a else -1) * signs[seam_index(chart, a, b)]
             for a, b in hops}
    assert len(along) == 1, "the route does not run around the face in one sense"
    return f, along.pop()


# ------------------------------------------------------------------------------------------------- designs

def designs(chart, loop, d3_seam, base_d2, base_d3, s_cycle, s_d3):
    """Kick lists of the three designs for one stock. Times: the incident word at 0, P starts at 1."""
    n = len(loop)

    def build(stock):
        x, y = d3_seam
        cross = chart.kick(seam_index(chart, x, y), x, exchange_shift(stock, WEAK_UP))
        return {
            "D2 prompt": ([], route_kicks(chart, loop, stock, [1] * n)),
            "D2 calendar": ([], route_kicks(chart, loop, stock, [2 + i for i in range(n)])),
            "D3 delayed crossing": ([(cross, 1)], [(cross, 2)]),
        }

    def incident(design, k):
        if design.startswith("D2"):
            return add(base_d2, loop_word(chart, s_cycle, 3 * k))
        return add(base_d3, s_d3(k))

    return build, incident


def carrier_cases():
    cell = cell_chart()
    L1 = level1_chart()
    route = (1, 18, 28, 66, 25)
    loop1 = [(66, 28), (28, 18), (18, 1), (1, 25), (25, 66)]
    f1, _ = face_of_route(L1, loop1)
    assert f1 is not None, "the route of the premise test bounds no single face of the c2 chart"
    return {
        "one cell, face (0, 1, 7)": dict(
            chart=cell, loop=[(1, 7), (7, 0), (0, 1)], d3_seam=(1, 7), s_cycle=(0, 1, 7),
            base_d2=word(cell, {(0, 5): -3, (0, 1): 3}), base_d3=word(cell, {(0, 5): -3}),
            s_d3=lambda k, c=cell: loop_word(c, (0, 1, 7), 3 * k)),
        "Level 1 sphere, route (1, 18, 28, 66, 25)": dict(
            chart=L1, loop=loop1, d3_seam=(0, 3), s_cycle=route,
            base_d2=word(L1, {(25, 66): 3}), base_d3=L1.zero(),
            s_d3=lambda k, c=L1: word(c, {(0, 3): 3 * k})),
    }


def frac(x):
    return str(F(x))


def run_carrier(case, kappas=(KAPPA, 2 * KAPPA)):
    chart = case["chart"]
    vac = Vacuum(chart)
    build, incident = designs(chart, case["loop"], case["d3_seam"], case["base_d2"], case["base_d3"],
                              case["s_cycle"], case["s_d3"])
    face, sense = face_of_route(chart, case["loop"])
    x, y = case["d3_seam"]
    crossed = seam_index(chart, x, y)
    out = {"chart": {"owners": len(chart.owners), "seams": chart.S, "faces": chart.Fn,
                     "zero_modes": vac.zero_modes, "h2_w_max": round(vac.h2w_max, 12)},
           "enclosed_face": {"index": face, "area": frac(chart.area[face]), "route_runs_in_its_sense": sense},
           "readings_of_S_at_the_start_of_P": {}, "designs": {}}
    start = {}
    for name, k in SETTINGS.items():
        E2, b2 = chart.trajectory(incident("D2", k), 1)[1]
        E3, _ = chart.trajectory(incident("D3", k), 1)[1]
        along = E3[crossed] if chart.seams[crossed][0] == x else -E3[crossed]
        start[name] = {"flux_of_the_enclosed_face_thirds": chart.area[face] * b2[face],
                       "crossed_seam_reading_along_travel_thirds": along}
        out["readings_of_S_at_the_start_of_P"][name] = {key: frac(v) for key, v in start[name].items()}
    for stock_name, stock in STOCKS.items():
        alts = build(stock)
        q = CHARGE_THIRDS[stock]
        for design, (alt0, alt1) in alts.items():
            row = {"charge_thirds": q, "settings": {}}
            V = {kap: vac.visibility(chart, alt0, alt1, kap) for kap in kappas}
            for name, k in SETTINGS.items():
                B = incident(design, k)
                tk = phase_kappa(chart, B, alt0, alt1)
                rec = phase_kappa_from_records(chart, B, alt0, alt1)
                p, pq = reading(V[KAPPA], float(tk) / KAPPA)
                p2, pq2 = reading(V[2 * KAPPA], float(tk) / (2 * KAPPA))
                row["settings"][name] = {
                    "kappa_theta": frac(tk), "kappa_theta_from_seam_records": frac(rec),
                    "theta_rad": round(float(tk) / KAPPA, 12), "V": round(V[KAPPA], 12),
                    "in_phase": round(float(p), 12), "quadrature": round(float(pq), 12),
                    "at_kappa_36": {"theta_rad": round(float(tk) / (2 * KAPPA), 12), "V": round(V[2 * KAPPA], 12),
                                    "in_phase": round(float(p2), 12), "quadrature": round(float(pq2), 12)}}
            row["kappa_theta_minus_blank"] = {
                name: frac(F(row["settings"][name]["kappa_theta"]) - F(row["settings"]["blank"]["kappa_theta"]))
                for name in ("forward", "reverse")}
            if design == "D2 prompt":
                row["prediction_w_q_flux_difference"] = {
                    name: frac(sense * q * (start[name]["flux_of_the_enclosed_face_thirds"]
                                            - start["blank"]["flux_of_the_enclosed_face_thirds"]))
                    for name in ("forward", "reverse")}
                phi = tuple(F((7 * i * i + 3 * i) % 11, 23) for i in range(len(chart.owners)))
                _, G, _ = chart.matrices()
                grad = tuple(sum(F(int(G[s, i])) * phi[i] for i in range(len(chart.owners)) if G[s, i])
                             for s in range(chart.S))
                row["kappa_theta_with_planted_gradient"] = {
                    name: frac(phase_kappa_from_records(chart, incident(design, k), alt0, alt1, gauge=grad))
                    for name, k in SETTINGS.items()}
            if design == "D3 delayed crossing":
                row["prediction_minus_q_h_seam_difference"] = {
                    name: frac(-q * H * (start[name]["crossed_seam_reading_along_travel_thirds"]
                                         - start["blank"]["crossed_seam_reading_along_travel_thirds"]))
                    for name in ("forward", "reverse")}
            out["designs"].setdefault(design, {})[stock_name] = row
    return out


# -------------------------------------------------------------------------------------- registered lift (K3)

def unit_weight_cell():
    """The same programs on the cell with the registered material operations and the face step at unit weight,
    through the code of the premise test (alternatives.py). Matter reader."""
    import sympy as sp
    from alternatives import H as HS
    from alternatives import Limb, clone, ctrl_index, interfere, op_step, op_swap
    from alternatives import cell_chart as registered_cell

    cell = registered_cell()

    def incident(base, k):
        w = dict(base)
        for e, v in cell.loop_word((0, 1, 7), 3 * k).items():
            w[e] = w.get(e, 0) + v
        field = cell.field(w)
        field.step(HS)
        return field

    def run(field, stocks, program):
        half = sp.sqrt(2) / 2
        state = [Limb(half, dict(stocks), (), clone(field), c) for c in (0, 1)]
        for item in program:
            if item[0] == "step":
                state = op_step(state)
            else:
                _, a, b, ctrl = item
                state = op_swap(state, a, b, when=lambda L, c=ctrl: L.ctrl == c)
        return state

    def matter(state):
        quad = [Limb(L.amp * sp.I if L.ctrl == 1 else L.amp, L.stocks, L.collars, L.field, L.ctrl) for L in state]
        return [str(sp.simplify(interfere(cell, state, ctrl_index, +1)[0])),
                str(sp.simplify(interfere(cell, quad, ctrl_index, +1)[0]))]

    loop = [(1, 7), (7, 0), (0, 1)]
    programs = {
        "D2 prompt": (dict(base={(0, 5): -3, (0, 1): 3}), [("swap", a, b, 1) for a, b in loop]),
        "D2 calendar": (dict(base={(0, 5): -3, (0, 1): 3}),
                        [x for a, b in loop for x in (("step",), ("swap", a, b, 1))] + [("step",)]),
        "D3 delayed crossing": (dict(base={(0, 5): -3}),
                                [("swap", 1, 7, 0), ("step",), ("swap", 1, 7, 1), ("step",)]),
    }
    out = {}
    for design, (prep, program) in programs.items():
        out[design] = {}
        for stock_name, stock in STOCKS.items():
            stocks = dict.fromkeys(cell.ports, WEAK_UP)
            stocks[1] = stock
            out[design][stock_name] = {name: matter(run(incident(prep["base"], k), stocks, program))
                                       for name, k in SETTINGS.items()}
    return out


# ------------------------------------------------------------------------------------- second method: brute

def unitary(Hm, t=1.0):
    lam, Q = np.linalg.eigh(Hm)
    return (Q * np.exp(-1j * t * lam)) @ Q.conj().T


class Brute:
    """Field of a three-face chart on the product of two truncated local oscillators (q_0, q_1 with q_2 = 0;
    Phi = (p_0, p_1, -p_0 - p_1)). The charge sector is a classical label E_G with its phase exp(-i (h/2 kappa)
    |E_G|^2) per step, which is the seam-local electric factor of c4 on the complete seam reading."""

    def __init__(self, chart, kappa, levels, detune=0.85):
        self.chart, self.kappa, self.h, self.N = chart, float(kappa), float(H), levels
        C, _, A = chart.matrices()
        assert chart.Fn == 3 and np.abs(C.sum(axis=1)).max() == 0
        self.C, self.Cr = C, C[:, :2]
        T = np.array([[1.0, 0.0], [0.0, 1.0], [-1.0, -1.0]])
        ME, MB = self.Cr.T @ self.Cr, T.T @ np.diag(1.0 / A) @ T
        NX = T.T @ np.diag(1.0 / A) @ C.T @ self.Cr
        a = np.diag(np.sqrt(np.arange(1.0, levels)), 1)
        eye = np.eye(levels)
        self.y, self.p = [], []
        for i in range(2):
            s2 = detune * np.sqrt(MB[i, i] / ME[i, i])
            self.y.append(np.sqrt(s2 * self.kappa / 2.0) * (a + a.T))
            self.p.append(-1j * np.sqrt(self.kappa / (2.0 * s2)) * (a - a.T))
        Q = [np.kron(self.y[0], eye), np.kron(eye, self.y[1])]
        P = [np.kron(self.p[0], eye), np.kron(eye, self.p[1])]
        HE = 0.5 * sum(ME[i, j] * Q[i] @ Q[j] for i in range(2) for j in range(2))
        HB = 0.5 * sum(MB[i, j] * P[i] @ P[j] for i in range(2) for j in range(2))
        cross = sum(NX[i, j] * P[i] @ Q[j] for i in range(2) for j in range(2))
        Heff = HE + HB - self.h / 4.0 * (cross + cross.conj().T)
        self.U = unitary(HB, self.h / self.kappa) @ unitary(HE, self.h / self.kappa)
        lam, vec = np.linalg.eigh(Heff)
        self.vac = vec[:, 0]
        moved = self.U @ self.vac
        self.vacuum_residual = float(np.linalg.norm(moved - np.vdot(self.vac, moved) * self.vac))
        self._kicks = {}

    def split(self, d):
        d = np.array([float(x) for x in d])
        dq, *_ = np.linalg.lstsq(self.Cr, d, rcond=None)
        return dq, d - self.Cr @ dq

    def displacement(self, dq, dp=(0.0, 0.0)):
        """Operator that moves q by dq and p by dp: exp(i (dp.q - dq.p)/kappa), one factor per oscillator."""
        key = tuple(np.round(np.concatenate([dq, dp]), 12))
        if key not in self._kicks:
            ops = [unitary(-(dp[i] * self.y[i] - dq[i] * self.p[i]) / self.kappa) for i in range(2)]
            self._kicks[key] = np.kron(ops[0], ops[1])
        return self._kicks[key]

    def run(self, background, kicks, end):
        EG, state, phase = np.zeros(self.chart.S), self.vac.astype(complex), 0.0

        def apply(d, EG, state):
            dq, dG = self.split(d)
            return EG + dG, self.displacement(dq) @ state

        EG, state = apply(background, EG, state)
        for t in range(end + 1):
            for d, tt in kicks:
                if tt == t:
                    EG, state = apply(d, EG, state)
            if t < end:
                state = self.U @ state
                phase -= self.h / (2.0 * self.kappa) * float(EG @ EG)
        return EG, state, phase

    def overlap(self, background, alt0, alt1, joint=False):
        end = max([t for _, t in alt0 + alt1] + [1])
        E0, s0, ph0 = self.run(background, alt0, end)
        E1, s1, ph1 = self.run(background, alt1, end)
        assert np.abs(E0 - E1).max() < 1e-9, "different charge sectors"
        if joint:
            # the reader translates the registers of alternative 0 by the classical difference of the words
            E, b = net_word(self.chart, alt0, alt1)
            dq, rest = self.split(E)
            assert np.abs(rest).max() < 1e-9
            _, _, A = self.chart.matrices()
            dPhi = A * np.array([float(x) for x in b])
            assert abs(dPhi.sum()) < 1e-9
            s0 = self.displacement(dq, dPhi[:2]) @ s0
        return np.vdot(s0, s1) * np.exp(1j * (ph1 - ph0))


def brute_cases(chart, name):
    """Designs on a three-face chart. Incident word: a declared base word plus k units of e around face 0."""
    if name == "theta":
        base = tuple(F(x) for x in (0, 0, 3))
        d2 = [(chart.kick(0, 0, 1), None), (chart.kick(1, 1, 1), None)]      # owner 0 -> 1 on seam 0, back on seam 1
        d3 = chart.kick(0, 0, 1)
    else:
        base = word(chart, {(0, 3): -3, (0, 1): 3})
        d2 = [(chart.kick(seam_index(chart, a, b), a, 1), None) for a, b in ((1, 2), (2, 0), (0, 1))]
        d3 = chart.kick(seam_index(chart, 1, 2), 1, 1)
    column = chart.column(0)

    def build(stock):
        shift = exchange_shift(stock, WEAK_UP)
        unit = [tuple(shift * x for x in d) for d, _ in d2]
        cross = tuple(shift * x for x in d3)
        return {"D2 prompt": ([], [(d, 1) for d in unit]),
                "D2 calendar": ([], [(d, 2 + i) for i, d in enumerate(unit)]),
                "D3 delayed crossing": ([(cross, 1)], [(cross, 2)])}

    return build, lambda k: add(base, tuple(3 * k * x for x in column))


def brute_check(name, kappa=KAPPA, ladder=(30, 40, 50)):
    chart = theta_chart() if name == "theta" else tetra_cut_chart()
    vac = Vacuum(chart)
    for levels in ladder:
        brute = Brute(chart, kappa, levels)
        if brute.vacuum_residual < 1e-9:
            break
    build, incident = brute_cases(chart, name)
    worst, worst_sign, worst_kappa, rows, joint = 0.0, 0.0, 0.0, {}, {}
    for stock_name, stock in STOCKS.items():
        for design, (alt0, alt1) in build(stock).items():
            V = vac.visibility(chart, alt0, alt1, kappa)
            V2 = vac.visibility(chart, alt0, alt1, 2 * kappa)
            tk0 = phase_kappa(chart, incident(0), alt0, alt1)
            jphase = []
            for setting, k in SETTINGS.items():
                B = incident(k)
                tk = phase_kappa(chart, B, alt0, alt1)
                closed = reading(V, float(tk) / kappa)
                z = brute.overlap(B, alt0, alt1)
                found = reading(abs(z), float(np.angle(z)))
                dev = max(abs(closed[0] - found[0]), abs(closed[1] - found[1]))
                worst = max(worst, dev)
                rows[f"{design} | {stock_name} | {setting}"] = {
                    "closed": [round(float(closed[0]), 10), round(float(closed[1]), 10)],
                    "brute": [round(float(found[0]), 10), round(float(found[1]), 10)]}
                # planted wrong forms: the setting-dependent phase with reversed sign, and kappa doubled
                flipped = reading(V, float(2 * tk0 - tk) / kappa)
                doubled = reading(V2, float(tk) / (2 * kappa))
                worst_sign = max(worst_sign, abs(flipped[0] - found[0]), abs(flipped[1] - found[1]))
                worst_kappa = max(worst_kappa, abs(doubled[0] - found[0]), abs(doubled[1] - found[1]))
                if stock == WEAK_DOWN:
                    j = brute.overlap(B, alt0, alt1, joint=True)
                    jphase.append((abs(j), float(np.angle(j))))
            if stock == WEAK_DOWN:
                joint[design] = {
                    "largest_departure_of_the_modulus_from_one": round(max(abs(m - 1.0) for m, _ in jphase), 10),
                    "largest_phase_difference_between_settings": round(
                        max(abs(np.angle(np.exp(1j * (a - jphase[1][1])))) for _, a in jphase), 10)}
    return {"chart": name, "faces": chart.Fn, "seams": chart.S, "areas": [frac(a) for a in chart.area],
            "fock_levels_per_oscillator": brute.N, "vacuum_residual_under_one_step": float(f"{brute.vacuum_residual:.3e}"),
            "largest_deviation_closed_minus_brute": float(f"{worst:.3e}"),
            "planted_sign_reversed_largest_deviation": round(worst_sign, 6),
            "planted_kappa_doubled_largest_deviation": round(worst_kappa, 6),
            "joint_reader_lower_weak_single": joint, "readings": rows}


# ----------------------------------------------------------------------------------------------- assemble

def criteria(result):
    """The criteria A1 to A6 and the controls K1 to K6 of prereg.json, evaluated on the result."""
    verdict = {}
    carriers = result["carriers"]

    def rows(design, stock):
        return [c["designs"][design][stock] for c in carriers.values()]

    low, up, col = "lower weak single", "upper weak single", "colour single"
    verdict["A1_dependence"] = all(
        abs(r["settings"]["forward"]["quadrature"] - r["settings"]["reverse"]["quadrature"]) >= 0.01
        for r in rows("D2 prompt", low))
    verdict["A2_coefficient"] = all(
        r["kappa_theta_minus_blank"] == r["prediction_w_q_flux_difference"]
        and all(s["kappa_theta"] == s["kappa_theta_from_seam_records"] for s in r["settings"].values())
        for stock in STOCKS for r in rows("D2 prompt", stock))
    verdict["A3_zero_charge_null"] = all(
        s["in_phase"] == 1.0 and s["quadrature"] == 0.5 and s["V"] == 1.0 and s["kappa_theta"] == "0"
        for c in carriers.values() for d in c["designs"].values() for s in d[up]["settings"].values())
    verdict["A3_charge_ratio"] = all(
        F(rc["kappa_theta_minus_blank"][n]) == F(-1, 3) * F(rl["kappa_theta_minus_blank"][n])
        for rl, rc in zip(rows("D2 prompt", low), rows("D2 prompt", col), strict=True) for n in ("forward", "reverse"))
    verdict["A4_electric_part"] = all(
        r["kappa_theta_minus_blank"] == r["prediction_minus_q_h_seam_difference"]
        for stock in STOCKS for r in rows("D3 delayed crossing", stock))
    verdict["A5_reversal"] = all(
        F(r["kappa_theta_minus_blank"]["forward"]) == -F(r["kappa_theta_minus_blank"]["reverse"])
        and len({s["V"] for s in r["settings"].values()}) == 1
        for c in carriers.values() for d in c["designs"].values() for r in d.values())
    verdict["A6_second_method"] = result["second_method"]["theta"]["largest_deviation_closed_minus_brute"] <= 1e-6
    verdict["K2_gradient"] = all(
        r["kappa_theta_with_planted_gradient"][n] == r["settings"][n]["kappa_theta"]
        for stock in STOCKS for r in rows("D2 prompt", stock) for n in SETTINGS)
    unit = result["registered_lift_unit_weight_cell"]
    verdict["K3_registered_lift_equal_at_three_settings"] = all(
        len({tuple(v) for v in by_setting.values()}) == 1 for d in unit.values() for by_setting in d.values())
    verdict["K4_action_unit"] = all(
        abs(s["at_kappa_36"]["theta_rad"] - s["theta_rad"] / 2) < 1e-11
        for c in carriers.values() for d in c["designs"].values() for r in d.values() for s in r["settings"].values())
    second = result["second_method"]["theta"]
    verdict["K5_planted_wrong_forms_resolved"] = (second["planted_sign_reversed_largest_deviation"] >= 0.01
                                                  and second["planted_kappa_doubled_largest_deviation"] >= 0.01)
    verdict["K6_joint_reader_blind"] = all(
        j["largest_departure_of_the_modulus_from_one"] <= 1e-6
        and j["largest_phase_difference_between_settings"] <= 1e-6
        for j in second["joint_reader_lower_weak_single"].values())
    verdict = {name: bool(value) for name, value in verdict.items()}
    verdict["pass"] = all(verdict.values())
    return verdict


def compute():
    cases = carrier_cases()
    L1 = cases["Level 1 sphere, route (1, 18, 28, 66, 25)"]["chart"]
    s03 = seam_index(L1, 0, 3)
    result = {
        "release": RELEASE, "seed": SEED, "kappa": KAPPA, "step": str(H),
        "inputs_sha256": {path: digest(ROOT / path) for path in INPUTS},
        "level1_c2_chart": {
            "owners": len(L1.owners), "seams": L1.S, "faces": L1.Fn, "euler": len(L1.owners) - L1.S + L1.Fn,
            "native_faces": L1.native_faces, "native_pentagons": L1.pentagons,
            "faces_of_six_corners": sum(1 for c in L1.corners if c == 6), "bridges": [list(b) for b in L1.bridges],
            "faces_at_seam_0_3": sum(1 for face in L1.faces for s, _ in face if s == s03),
            "area_sum": frac(sum(L1.area))},
        "carriers": {title: run_carrier(case) for title, case in cases.items()},
        "registered_lift_unit_weight_cell": unit_weight_cell(),
        "second_method": {"theta": brute_check("theta"), "tetra_cut_added_after_prereg": brute_check("tetra_cut")},
    }
    stored = json.loads((PREMISE / "interference.json").read_text())["cases"]["one cell, face (0, 1, 7)"]
    unit = result["registered_lift_unit_weight_cell"]
    result["registered_lift_equals_premise_receipt"] = {
        "D2 calendar": all(unit["D2 calendar"]["lower weak single"][n]
                           == stored["D2"]["readings_bright_and_quadrature"][n]["matter"] for n in SETTINGS),
        "D3 delayed crossing": all(unit["D3 delayed crossing"]["lower weak single"][n]
                                   == stored["D3"]["readings_bright_and_quadrature"][n]["matter"] for n in SETTINGS)}
    action = json.loads((PREMISE / "action-sign.json").read_text())
    result["exchange_action_difference_on_record"] = action["1_delayed_minus_prompt_exponent_on_one_face_free_seam"][
        "exchange_action_difference_in_registered_orientation"]
    result["criteria"] = criteria(result)
    # Numbers that the README states and that follow from the readings above.
    low, summary = "lower weak single", {}
    for title, c in result["carriers"].items():
        prompt, calendar = c["designs"]["D2 prompt"][low], c["designs"]["D2 calendar"][low]
        summary[title] = {
            "quadrature_forward_minus_reverse_D2_prompt": round(
                prompt["settings"]["forward"]["quadrature"] - prompt["settings"]["reverse"]["quadrature"], 10),
            "kappa_phase_difference_forward_D2_prompt": prompt["kappa_theta_minus_blank"]["forward"],
            "kappa_phase_difference_forward_D2_calendar": calendar["kappa_theta_minus_blank"]["forward"],
            "kappa_phase_difference_forward_D2_calendar_as_float": round(
                float(F(calendar["kappa_theta_minus_blank"]["forward"])), 10)}
    result["summary"] = {
        "carriers": summary,
        "zero_charge_lines": sum(len(d["upper weak single"]["settings"])
                                 for c in result["carriers"].values() for d in c["designs"].values()),
        "second_method_comparisons_per_chart": len(result["second_method"]["theta"]["readings"])}
    return result


def same(a, b, tol=1e-9, path=""):
    """Equal up to `tol` on floats. Returns the list of differing paths."""
    if isinstance(a, dict) and isinstance(b, dict):
        return sum((same(a.get(k), b.get(k), tol, f"{path}/{k}") for k in sorted(set(a) | set(b))), [])
    if isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        return sum((same(x, y, tol, f"{path}[{i}]") for i, (x, y) in enumerate(zip(a, b))), [])
    if isinstance(a, float) or isinstance(b, float):
        try:
            return [] if abs(float(a) - float(b)) <= tol * max(1.0, abs(float(a))) else [path]
        except (TypeError, ValueError):
            return [path]
    return [] if a == b else [path]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify", action="store_true", help="recompute and compare with the receipt; write nothing")
    args = parser.parse_args()
    result = compute()
    if args.verify:
        stored = json.loads(RECEIPT.read_text())
        loose = {"vacuum_residual_under_one_step", "largest_deviation_closed_minus_brute"}
        diffs = [d for d in same(stored, result) if d.rsplit("/", 1)[-1] not in loose]
        print(json.dumps({"verified": not diffs, "differences": diffs, "criteria": result["criteria"]}, indent=1))
        sys.exit(0 if not diffs and result["criteria"] == stored["criteria"] else 1)
    RECEIPT.write_text(json.dumps(result, indent=1) + "\n")
    print(json.dumps(result["criteria"], indent=1))


if __name__ == "__main__":
    main()
