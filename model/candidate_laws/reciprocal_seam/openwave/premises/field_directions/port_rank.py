"""Rank of each receiver's port-vector readout on the complete Level 1 sphere (first method).

From the RER root:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/field_directions/port_rank.py

Every owner of the complete Level 1 sphere of seed 2026120113 (release 20261203-electric-seams-v1) is a
receiver. It reads the outward signed flux on each enrolled gateway slot, as the difference between a
launched copy and a parked copy. A declared readout turns the three readings into the vector
v = sum_s w_s u_{m(s)}, with m(s) the mouth port of slot s and u_p the unit port vectors of the cell
(G = 4 P_slow of the twelve-port adjacency, computed exactly in Q(sqrt5)). The script reports, per owner,
the exact ranks of v, of its component along the normal of the plane through the three mouth ports and of
its part in that plane, over the complete source-free launch space at step zero and through the closure
of the registered face step, and over the face circulations and unit magnetic launches.

Registered code supplies the enrolled gateways (engine.native_inputs), the face chart and the row 29
launch (row_29.finite_pulse) and the field step (electric.ElectricField.step). Controls: a planted radial
seam per owner on a doubled chart, three substituted port charts and the charged matter preparation of
the row 29 record. Writes port-rank.json and level1-chart.json (the archived wiring and port chart, read
by collider_check.mjs) beside this file.
"""
import json
import os
import random
import re
import sys
from collections import Counter, deque
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

import numpy as np  # noqa: E402

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, ElectricField  # noqa: E402
from model.candidate_laws.reciprocal_seam.openwave.row_29 import finite_pulse as fp  # noqa: E402
from model.executable_model.carrier import CELL_SEAMS  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "port-rank.json"
CHART_OUT = HERE / "level1-chart.json"
RELEASE, SEED = "20261203-electric-seams-v1", 2026120113
STEP = fp.STEP
T_MAX = 40
T_MAX_PLANTED = 12
UNIT = 3  # one e in thirds, the launch of the row 29 record
F0, F1 = Fraction(0), Fraction(1)


# ---------------------------------------------------------------- exact numbers a + b*sqrt5
class Q5:
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = Fraction(a), Fraction(b)

    @staticmethod
    def of(x):
        return x if isinstance(x, Q5) else Q5(x)

    def __add__(self, o):
        o = Q5.of(o)
        return Q5(self.a + o.a, self.b + o.b)

    __radd__ = __add__

    def __neg__(self):
        return Q5(-self.a, -self.b)

    def __sub__(self, o):
        o = Q5.of(o)
        return Q5(self.a - o.a, self.b - o.b)

    def __rsub__(self, o):
        return Q5.of(o) - self

    def __mul__(self, o):
        o = Q5.of(o)
        return Q5(self.a * o.a + 5 * self.b * o.b, self.a * o.b + self.b * o.a)

    __rmul__ = __mul__

    def inv(self):
        d = self.a * self.a - 5 * self.b * self.b
        return Q5(self.a / d, -self.b / d)

    def __truediv__(self, o):
        return self * Q5.of(o).inv()

    def __bool__(self):
        return bool(self.a) or bool(self.b)

    def __eq__(self, o):
        o = Q5.of(o)
        return self.a == o.a and self.b == o.b

    def __hash__(self):
        return hash((self.a, self.b))

    def __float__(self):
        return float(self.a) + float(self.b) * 5 ** 0.5

    def __str__(self):
        if not self.b:
            return str(self.a)
        if not self.a:
            return f"({self.b})*sqrt5"
        return f"{self.a} + ({self.b})*sqrt5"


SQRT5 = Q5(0, 1)
PHI = Q5(Fraction(1, 2), Fraction(1, 2))


def echelon(rows, width):
    """Row-reduced basis of the span of `rows` (Fraction or Q5 entries)."""
    basis = []  # (pivot index, normalized row)
    for row in rows:
        row = list(row)
        for pivot, vec in basis:
            if row[pivot]:
                factor = row[pivot]
                row = [x - factor * y for x, y in zip(row, vec)]
        pivot = next((i for i, x in enumerate(row) if x), None)
        if pivot is None:
            continue
        lead = row[pivot]
        basis.append((pivot, [x / lead for x in row]))
        if len(basis) == width:
            break
    return [vec for _, vec in basis]


def rank_of(rows, width=None):
    rows = list(rows)
    if not rows:
        return 0
    return len(echelon(rows, width or len(rows[0])))


# ---------------------------------------------------------------- port geometry from the slow band
def dot(x, y):
    return sum((a * b for a, b in zip(x, y)), Q5(0))


def cross(x, y):
    return (x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0])


def sub(x, y):
    return tuple(a - b for a, b in zip(x, y))


def port_geometry():
    """G = 4 P_slow from the registered twelve-port adjacency, and coordinates that realize it."""
    A = [[Q5(0)] * 12 for _ in range(12)]
    for p, q in CELL_SEAMS:
        A[p][q] = A[q][p] = Q5(1)

    def mat(x, y):
        return [[sum((x[i][k] * y[k][j] for k in range(12)), Q5(0)) for j in range(12)] for i in range(12)]

    def shift(m, c):
        return [[m[i][j] + (c if i == j else 0) for j in range(12)] for i in range(12)]

    # Spectral projector on the eigenvalue sqrt5 of A (eigenvalues 5, sqrt5, -1, -sqrt5).
    num = mat(mat(shift(A, Q5(-5)), shift(A, Q5(1))), shift(A, SQRT5))
    den = (SQRT5 - 5) * (SQRT5 + 1) * (2 * SQRT5)
    P = [[x / den for x in row] for row in num]
    G = [[4 * x for x in row] for row in P]
    G2 = mat(G, G)
    assert all(G2[i][j] == 4 * G[i][j] for i in range(12) for j in range(12)), "G^2 = 4G fails"
    assert sum((G[i][i] for i in range(12)), Q5(0)) == 12 and all(G[i][i] == 1 for i in range(12))
    AG = mat(A, G)
    assert all(AG[i][j] == SQRT5 * G[i][j] for i in range(12) for j in range(12)), "A G = sqrt5 G fails"
    seams = {tuple(sorted(e)) for e in CELL_SEAMS}
    assert all((G[p][q] == SQRT5 / 5) == ((min(p, q), max(p, q)) in seams)
               for p in range(12) for q in range(12) if p != q)
    # Coordinates (0, +-1, +-phi) and cyclic shifts in the labelling of the cell. |y|^2 = phi + 2.
    f = PHI
    Y = [(-1, f, 0), (1, f, 0), (-1, -f, 0), (1, -f, 0), (0, -1, f), (0, 1, f),
         (0, -1, -f), (0, 1, -f), (f, 0, -1), (f, 0, 1), (-f, 0, -1), (-f, 0, 1)]
    Y = [tuple(Q5.of(c) for c in y) for y in Y]
    scale = PHI + 2
    for p in range(12):
        for q in range(12):
            assert dot(Y[p], Y[q]) == scale * G[p][q], "coordinates differ from the slow-band Gram"
    assert rank_of([list(y) for y in Y]) == 3
    return G, Y


def inv3(m):
    """Inverse of a 3x3 Q5 matrix, or None when singular."""
    a = [list(r) + [Q5(int(i == j)) for j in range(3)] for i, r in enumerate(m)]
    for c in range(3):
        p = next((r for r in range(c, 3) if a[r][c]), None)
        if p is None:
            return None
        a[c], a[p] = a[p], a[c]
        lead = a[c][c]
        a[c] = [x / lead for x in a[c]]
        for r in range(3):
            if r != c and a[r][c]:
                k = a[r][c]
                a[r] = [x - k * y for x, y in zip(a[r], a[c])]
    return [row[3:] for row in a]


def port_distances():
    d = [[9] * 12 for _ in range(12)]
    for i in range(12):
        d[i][i] = 0
    for p, q in CELL_SEAMS:
        d[p][q] = d[q][p] = 1
    for k in range(12):
        for i in range(12):
            for j in range(12):
                d[i][j] = min(d[i][j], d[i][k] + d[k][j])
    return d


class Cell:
    """The frame of one owner: its three mouth ports, their Gram and the normal of their plane."""

    def __init__(self, mouths, G, Y, dist):
        self.mouths = tuple(int(p) for p in mouths)
        a, b, c = self.mouths
        self.kind = tuple(sorted((dist[a][b], dist[a][c], dist[b][c])))
        self.G3 = [[G[p][q] for q in self.mouths] for p in self.mouths]
        self.y = [Y[p] for p in self.mouths]
        inverse = inv3(self.G3)
        self.coplanar_with_centre = inverse is None
        # c^2 = 1 / (1^T G3^-1 1): squared inner product of the unit normal with each unit port vector.
        self.c2 = Q5(0) if inverse is None else Q5(1) / sum((x for row in inverse for x in row), Q5(0))
        # Unnormalized orthogonal frame in the scaled coordinates. N is normal to the plane through the ports.
        self.e1 = sub(self.y[1], self.y[0])
        self.N = cross(self.e1, sub(self.y[2], self.y[0]))
        assert any(self.N), "collinear ports"
        self.e2 = cross(self.N, self.e1)
        assert len({dot(self.N, y) for y in self.y}) == 1, "the normal has one inner product with all three ports"
        assert self.coplanar_with_centre == (not dot(self.N, self.y[0]))

    def components(self, w):
        """(normal, in-plane 1, in-plane 2) of sum_s w_s y_s in the unnormalized frame (N, e1, e2)."""
        v = tuple(sum((Q5.of(w[s]) * self.y[s][i] for s in range(3)), Q5(0)) for i in range(3))
        return v, (dot(v, self.N), dot(v, self.e1), dot(v, self.e2))


# ---------------------------------------------------------------- charts and evolution
def edge(a, b):
    return (a, b) if a < b else (b, a)


def loop_flux(face, unit=UNIT):
    flux = {}
    for a, b in fp.sides(face):
        flux[edge(a, b)] = flux.get(edge(a, b), 0) + (unit if a < b else -unit)
    return flux


def cycle_basis(nodes, edges, unit=UNIT):
    """Fundamental cycles of a spanning forest: an integer basis of the divergence-free seam fields."""
    nbrs = {a: [] for a in nodes}
    for a, b in edges:
        nbrs[a].append(b)
        nbrs[b].append(a)
    parent, tree, components = {}, set(), 0
    for root in nodes:
        if root in parent:
            continue
        components += 1
        parent[root] = None
        queue = deque([root])
        while queue:
            a = queue.popleft()
            for b in sorted(nbrs[a]):
                if b not in parent:
                    parent[b] = a
                    tree.add(edge(a, b))
                    queue.append(b)

    def to_root(a):
        path = [a]
        while parent[path[-1]] is not None:
            path.append(parent[path[-1]])
        return path

    basis = []
    for a, b in edges:
        if edge(a, b) in tree:
            continue
        pa, pb = to_root(a), to_root(b)
        while len(pa) > 1 and len(pb) > 1 and pa[-2] == pb[-2]:
            pa.pop()
            pb.pop()
        cycle = [a] + pb + pa[-2::-1]  # the chord a -> b, b up to the meeting owner, down to a
        assert cycle[0] == cycle[-1] == a
        flux = {}
        for x, y in zip(cycle, cycle[1:]):
            flux[edge(x, y)] = flux.get(edge(x, y), 0) + (unit if x < y else -unit)
        basis.append({e: v for e, v in flux.items() if v})
    assert len(basis) == len(edges) - len(nodes) + components
    return basis, components


def bridges(nodes, edges):
    """Seams whose removal disconnects their endpoints (they carry no closed flux)."""
    def connected(a, b, skip):
        nbrs = {x: [] for x in nodes}
        for x, y in edges:
            if (x, y) != skip:
                nbrs[x].append(y)
                nbrs[y].append(x)
        seen, queue = {a}, deque([a])
        while queue:
            x = queue.popleft()
            for y in nbrs[x]:
                if y not in seen:
                    seen.add(y)
                    queue.append(y)
        return b in seen
    return {e for e in edges if not connected(e[0], e[1], e)}


def evolve(edges, faces, initial=None, magnetic=None, steps=T_MAX, h=STEP):
    """Snapshots E_0..E_steps of the registered field evolution, as dicts seam -> flux (low -> high)."""
    field = ElectricField(edges, initial or {}, faces=faces)
    if magnetic:
        for face, value in magnetic.items():
            assert face in field._magnetic
            field._magnetic[face] = Fraction(value)  # a declared B_0; the class has no public setter
    snapshots = []
    for t in range(steps + 1):
        snapshots.append({e: field.read(*e) for e in edges})
        if t < steps:
            field.step(h)
    return snapshots


def readings(snapshot, owner, ports):
    """Outward seam readings of an owner on its three slots (0 where the gateway is not enrolled)."""
    w = [F0, F0, F0]
    for slot, peer in ports[owner]:
        value = snapshot[edge(owner, peer)]
        w[slot] = value if owner < peer else -value
    return w


def krylov_closure(snapshots, edges):
    """Smallest t* with span(E_0..E_t*) = span(E_0..E_T), and that dimension."""
    basis, dims = [], []
    for t, snap in enumerate(snapshots):
        row = [snap[e] * 9 ** t for e in edges]
        for pivot, vec in basis:
            if row[pivot]:
                k = row[pivot]
                row = [x - k * y for x, y in zip(row, vec)]
        pivot = next((i for i, x in enumerate(row) if x), None)
        if pivot is not None:
            lead = row[pivot]
            basis.append((pivot, [x / lead for x in row]))
        dims.append(len(basis))
    return dims.index(dims[-1]), dims[-1]


def build_launches(nodes, edges, faces, *, loops=None, steps=T_MAX, h=STEP, full_space=True, magnetic=True,
                   closure=True):
    loops = list(faces) if loops is None else list(loops)
    cycles, components = cycle_basis(nodes, edges)
    launches = {}
    if full_space:
        for i, flux in enumerate(cycles):
            launches["cycle", i] = evolve(edges, faces, flux, steps=steps, h=h)
    for face in loops:
        launches["loop", face] = evolve(edges, faces, loop_flux(face), steps=steps, h=h)
    if magnetic:
        for face in loops:
            launches["magnetic", face] = evolve(edges, faces, None, magnetic={face: UNIT}, steps=steps, h=h)
    info = {"owners": len(nodes), "seams": len(edges), "faces": len(faces), "step": str(h), "steps": steps,
            "components": components, "divergence_free_dimension": len(cycles),
            "face_boundary_rank": rank_of([[F1 * loop_flux(f).get(e, 0) for e in edges] for f in faces], len(edges))}
    if closure:
        closures = [krylov_closure(run, edges) for label, run in launches.items() if label[0] == "loop"]
        info["loop_closure_step_max"] = max(c[0] for c in closures)
        info["loop_krylov_dimension_min_max"] = [min(c[1] for c in closures), max(c[1] for c in closures)]
    else:
        # E_t = p_t(C C^T) E_0 with deg p_t = t on the invariant image of C: the span closes by step rank(C) - 1.
        info["loop_closure_step_bound"] = info["face_boundary_rank"] - 1
    violations = readings_count = 0
    for run in launches.values():
        for snap in run:
            div = Counter()
            for (a, b), value in snap.items():
                div[a] += value
                div[b] -= value
            violations += sum(1 for a in nodes if div[a])
            readings_count += len(nodes)
    info["owner_readings"] = readings_count
    info["owner_readings_with_a_nonzero_divergence"] = violations
    return launches, info


FAMILIES = ("all", "all_t0", "propagating", "remote_loops", "magnetic")
RANKS = ("vector", "normal", "in_plane", "seam_readings", "gateway_sum")


def rank_analysis(launches, faces, ports, cells, receivers):
    """Exact ranks of the port readout over each launch family, per receiver.

    all: every launch at every step; all_t0: every launch at step zero; propagating: face circulations;
    remote_loops: face circulations whose face does not contain the receiver; magnetic: unit B_0 launches.
    The reading rows are rational. Their row space has at most three dimensions, so the ranks of the
    vector, of its normal component and of its in-plane part are computed on a basis of that row space,
    carried through the port vectors in Q(sqrt5).
    """
    per_receiver, tables = {}, {kind: Counter() for kind in FAMILIES}
    for r in receivers:
        cell = cells[r]
        on_face = {face for face in faces if r in face}
        rows = {kind: [] for kind in FAMILIES}
        for label, run in launches.items():
            kinds = ["all"]
            if label[0] == "loop":
                kinds.append("propagating")
                if label[1] not in on_face:
                    kinds.append("remote_loops")
            if label[0] == "magnetic":
                kinds.append("magnetic")
            for t, snap in enumerate(run):
                w = readings(snap, r, ports)
                if not any(w):
                    continue
                w = [x * 9 ** t for x in w]  # a positive factor per row leaves every rank unchanged
                for kind in kinds:
                    rows[kind].append(w)
                if t == 0:
                    rows["all_t0"].append(w)
        entry = {}
        for kind in FAMILIES:
            basis = echelon(rows[kind], 3)
            images = [cell.components(w) for w in basis]
            ranks = (rank_of([v for v, _ in images], 3), rank_of([[c[0]] for _, c in images], 1),
                     rank_of([[c[1], c[2]] for _, c in images], 2), len(basis),
                     rank_of([[sum(w)] for w in basis], 1))
            entry[kind] = dict(zip(RANKS, ranks))
            tables[kind][(len(ports[r]),) + ranks] += 1
        per_receiver[r] = entry
    census = {kind: [dict(zip(("enrolled_gateways",) + RANKS, k), receivers=n) for k, n in sorted(table.items())]
              for kind, table in tables.items()}
    return census, per_receiver


def first_readings(launches, ports, receivers):
    """At each three-gateway receiver and each face circulation: how many gateways read at the first step."""
    patterns, never, responding, summing = Counter(), 0, 0, 0
    for label, run in launches.items():
        if label[0] != "loop":
            continue
        for r in receivers:
            series = [readings(snap, r, ports) for snap in run]
            lit = [t for t, w in enumerate(series) if any(w)]
            if not lit:
                never += 1
                continue
            responding += 1
            first = series[lit[0]]
            patterns["on_loop" if r in label[1] else "remote", sum(1 for x in first if x),
                     "zero_sum" if not sum(first) else "nonzero_sum"] += 1
            summing += any(sum(w) for w in series)
    first_count = Counter()
    for k, n in patterns.items():
        first_count[str(k[1])] += n
    return {"pairs": responding + never, "pairs_with_a_response": responding, "pairs_never_reached": never,
            "pairs_where_the_gateway_sum_responds": summing,
            "pairs_by_gateways_reading_at_the_first_step": dict(sorted(first_count.items())),
            "first_step_patterns": [{"relation": k[0], "gateways_reading_at_the_first_step": k[1], "sum": k[2],
                                     "pairs": n} for k, n in sorted(patterns.items())]}


def by_class(per_receiver, kind, cells, receivers):
    tally = Counter()
    for r in receivers:
        e = per_receiver[r][kind]
        tally[cells[r].kind + tuple(e[k] for k in RANKS)] += 1
    return [dict(mouth_class=list(k[:3]), **dict(zip(RANKS, k[3:])), receivers=v) for k, v in sorted(tally.items())]


def write_json(path, obj):
    """Indented JSON with every list and every object of scalars on one line."""
    text = json.dumps(obj, indent=1)
    for left, right in (("[", "]"), ("{", "}")):
        pattern = re.escape(left) + r"\n\s*([^\[\]{}\n]*(?:,\n\s*[^\[\]{}\n]*)*)\n\s*" + re.escape(right)
        text = re.sub(pattern, lambda m: left + ", ".join(re.split(r",\n\s*", m.group(1))) + right, text)
    path.write_text(text + "\n")


# ---------------------------------------------------------------- main
def main():
    manifest_path = fp.RUNS / "manifest.json"
    manifest = json.loads(manifest_path.read_text())
    assert manifest["release"] == RELEASE
    run, ports, graph = fp.level_1_chart()  # checks the archive digest against the run manifest
    archive_path = fp.RUNS / "level1-seed2026120113.npz"
    assert sha256(archive_path.read_bytes()).hexdigest() == run["archive_sha256"]
    out = {"release": RELEASE, "seed": SEED,
           "inputs_sha256": {"runs/manifest.json": sha256(manifest_path.read_bytes()).hexdigest(),
                             "runs/level1-seed2026120113.npz": run["archive_sha256"]}}
    with np.load(archive_path, allow_pickle=False) as archive:
        mouths = archive["mouths"].astype(int).tolist()
        neighbors = archive["neighbors"].astype(int).tolist()
        reverse = archive["reverse"].astype(int).tolist()
    write_json(CHART_OUT, {
        "release": RELEASE, "seed": SEED, "inputs_sha256": out["inputs_sha256"],
        "content": "archived wiring (neighbors, reverse), port chart (mouths) and enrolled gateway slots",
        "mouths": mouths, "neighbors": neighbors, "reverse": reverse,
        "enrolled_ports": {str(a): [[s, b] for s, b in row] for a, row in ports.items()}})

    nodes = sorted(ports)
    enrolled = {edge(a, b) for a, links in ports.items() for _, b in links}
    edges = tuple(sorted(enrolled))
    faces = fp.enrolled_faces(graph, enrolled)
    out["chart"] = {"owners": len(nodes), "enrolled_seams": len(edges), "intact_faces": len(faces),
                    "face_lengths": dict(sorted(Counter(len(f) for f in faces).items())),
                    "owners_by_enrolled_gateways": dict(sorted(Counter(len(ports[a]) for a in nodes).items())),
                    "faces": [list(f) for f in faces]}

    # The published numbers of the row 29 record, through the registered replay ...
    record = fp.pulse((run, ports, graph), fp.SOURCE_LEVEL_1)
    published = {tuple(r["signed_seam"]): r["loop_minus_parked_in_e"] for r in record["receivers"]}
    assert published[(5, 21)][1] == "-1/9" and published[(2, 5)][2] == "1/81"
    # ... and through the linear launch used below (unit circulation around the same face).
    donor, loop = fp.SOURCE_LEVEL_1
    mine = evolve(edges, faces, loop_flux(loop), steps=6)
    for seam, history in published.items():
        assert [str(Fraction(snap[seam], UNIT)) for snap in mine] == history, "linear launch differs from the replay"
    out["row_29_record"] = {
        "source_face": list(loop), "receivers": {f"{a}->{b}": h for (a, b), h in published.items()},
        "linear_launch_equals_registered_replay_on_both_seams_through_6_steps": True,
        "stored_record_cites_level1_archive_sha256": json.loads(fp.OUT.read_text())["level_1_sphere"]["archive_sha256"]}

    # Port geometry.
    G, Y = port_geometry()
    dist = port_distances()
    cells = {a: Cell(mouths[a], G, Y, dist) for a in nodes}
    classes = Counter(cell.kind for cell in cells.values())
    out["port_chart"] = {
        "unit_port_gram_by_port_distance": {"0": "1", "1": "1/sqrt5", "2": "-1/sqrt5", "3": "-1"},
        "owners_by_mouth_class": {str(k): n for k, n in sorted(classes.items())},
        "c_squared_by_mouth_class": {str(k): sorted({str(c.c2) for c in cells.values() if c.kind == k})
                                     for k in sorted(classes)},
        "c_for_class_222": float(next(c for c in cells.values() if c.kind == (2, 2, 2)).c2) ** 0.5}

    three = [r for r in nodes if len(ports[r]) == 3]

    # Registered chart: complete launch space, face circulations and unit B_0, through closure.
    launches, info = build_launches(nodes, edges, faces)
    assert info["loop_closure_step_max"] < T_MAX, "the run is shorter than the closure of the response"
    census, per_receiver = rank_analysis(launches, faces, ports, cells, nodes)
    cut = bridges(nodes, edges)
    on_cycles = {a: sum(1 for _, b in ports[a] if edge(a, b) not in cut) for a in nodes}
    out["registered"] = {
        **info, "launches": len(launches),
        "rank_census": census,
        "owners_whose_step_zero_ranks_equal_their_ranks_through_closure": sum(
            1 for a in nodes if per_receiver[a]["all_t0"] == per_receiver[a]["all"]),
        "owners_whose_seam_reading_rank_is_gateways_on_cycles_minus_one": sum(
            1 for a in nodes if per_receiver[a]["all"]["seam_readings"] == max(on_cycles[a] - 1, 0)),
        "owners_with_normal_rank_zero_in_every_family": sum(
            1 for a in nodes if all(per_receiver[a][k]["normal"] == 0 for k in FAMILIES)),
        "three_gateway_receivers_by_mouth_class_complete_space": by_class(per_receiver, "all", cells, three),
        "first_readings": first_readings(launches, ports, three),
        "owner_ranks": {"columns": [f"{k}.{x}" for k in FAMILIES for x in RANKS],
                        "rows": [[per_receiver[a][k][x] for k in FAMILIES for x in RANKS] for a in nodes]}}

    # The identity on the charged matter preparation of the row 29 record: gateway sum = own charge.
    reference = fp.charge_reference(ports, donor, loop)
    stationary, stocks = fp.prepare(edges, faces, reference[1], reference[0], donor, loop[0], ())
    forward, _ = fp.prepare(edges, faces, reference[1], reference[0], donor, loop[0], loop)
    charge = {a: CHARGE_THIRDS[s] for a, s in stocks.items()}
    checks = violations = 0
    for field in (stationary, forward):
        for t in range(T_MAX + 1):
            for a in nodes:
                checks += 1
                violations += sum(field.read(a, b) for _, b in ports[a]) != charge[a]
            field.step(STEP)
    out["matter_preparation"] = {
        "charged_owners_in_thirds": {str(a): q for a, q in sorted(charge.items()) if q}, "arms": 2, "steps": T_MAX,
        "owner_readings": checks, "owner_readings_where_the_gateway_sum_differs_from_the_charge": violations}

    # Control: a planted radial channel (two copies, one radial seam per owner, one face per gateway).
    n = len(nodes)
    p_nodes = nodes + [a + n for a in nodes]
    p_edges = tuple(sorted(list(edges) + [edge(a + n, b + n) for a, b in edges] + [(a, a + n) for a in nodes]))
    vertical = tuple((a, b, b + n, a + n) for a, b in edges)
    p_faces = tuple(faces) + tuple(tuple(a + n for a in f) for f in faces) + vertical
    p_launches, p_info = build_launches(p_nodes, p_edges, p_faces, loops=faces, magnetic=False, steps=T_MAX_PLANTED)
    p_census, p_receivers = rank_analysis(p_launches, p_faces, ports, cells, nodes)
    v_launches, v_info = build_launches(p_nodes, p_edges, p_faces, loops=vertical, full_space=False, magnetic=False,
                                        steps=T_MAX_PLANTED)
    v_census, v_receivers = rank_analysis(v_launches, p_faces, ports, cells, nodes)
    out["control_planted_radial"] = {
        "plant": "a second copy of the enrolled seams and intact faces, one radial seam a - a' per owner, "
                 "one four-seam face (a, b, b', a') per enrolled seam; reader unchanged on the first copy",
        **{k: p_info[k] for k in ("owners", "seams", "faces", "steps", "divergence_free_dimension",
                                  "owner_readings_with_a_nonzero_divergence")},
        "complete_launch_space": {
            "rank_census_all": p_census["all"],
            "three_gateway_receivers_by_mouth_class": by_class(p_receivers, "all", cells, three)},
        "registered_source_faces": {
            "three_gateway_receivers_by_mouth_class": by_class(p_receivers, "propagating", cells, three),
            "first_readings": first_readings(p_launches, ports, three)},
        "planted_faces": {
            "sources": len(vertical),
            "owner_readings_with_a_nonzero_divergence": v_info["owner_readings_with_a_nonzero_divergence"],
            "rank_census_remote_loops": v_census["remote_loops"],
            "three_gateway_receivers_by_mouth_class_remote": by_class(v_receivers, "remote_loops", cells, three),
            "first_readings": first_readings(v_launches, ports, three)}}

    # Controls on the port chart: the same launches and readings, read through other mouth triples.
    derangement_seed = 2026120501
    rng = random.Random(derangement_seed)
    while True:
        perm = nodes[:]
        rng.shuffle(perm)
        if all(a != b for a, b in zip(nodes, perm)):
            break
    variants = {"S1_each_owner_receives_another_owners_triple": {a: mouths[perm[i]] for i, a in enumerate(nodes)},
                "S2_every_owner_0_2_8": {a: (0, 2, 8) for a in nodes},
                "S3_every_owner_0_1_5": {a: (0, 1, 5) for a in nodes}}
    out["control_port_chart"] = {"derangement_seed_of_S1": derangement_seed}
    for label, chart in variants.items():
        alt_cells = {a: Cell(chart[a], G, Y, dist) for a in nodes}
        alt_census, alt_receivers = rank_analysis(launches, faces, ports, alt_cells, nodes)
        out["control_port_chart"][label] = {
            "owners_by_mouth_class": {str(k): v for k, v in sorted(Counter(c.kind for c in alt_cells.values()).items())},
            "c_squared_values": sorted({str(c.c2) for c in alt_cells.values()}),
            "owners_with_the_ranks_of_the_registered_port_chart": sum(
                1 for a in nodes if alt_receivers[a] == per_receiver[a])}

    write_json(OUT, out)
    brief(out)


def brief(out):
    reg = out["registered"]
    print("release", out["release"], "| inputs", out["inputs_sha256"])
    print("chart", {k: v for k, v in out["chart"].items() if k != "faces"})
    print("row 29 record", out["row_29_record"])
    print("port chart", out["port_chart"])
    print("registered", {k: v for k, v in reg.items() if k not in ("rank_census", "owner_ranks", "first_readings",
                                                                  "three_gateway_receivers_by_mouth_class_complete_space")})
    for kind, table in reg["rank_census"].items():
        print(" ranks", kind)
        for row in table:
            print("    ", row)
    for row in reg["three_gateway_receivers_by_mouth_class_complete_space"]:
        print(" by class", row)
    print("first readings", reg["first_readings"])
    print("matter preparation", out["matter_preparation"])
    pl = out["control_planted_radial"]
    print("planted", {k: v for k, v in pl.items() if not isinstance(v, dict)})
    for key in ("complete_launch_space", "registered_source_faces", "planted_faces"):
        for k, v in pl[key].items():
            print(" planted", key, k)
            for row in v if isinstance(v, list) else [v]:
                print("    ", row)
    for label, v in out["control_port_chart"].items():
        print("port chart control", label, v)


if __name__ == "__main__":
    main()
