"""Which two-stage face steps keep Gauss, face locality and resting charges at rest.

A step B' = B - N E, then E' = E + M B', acts on seam readings E and face readings B of a face chart. With D the
outward divergence (owners by seams) three requirements are asked of it:

    (G)  D M = 0                 every owner's outward sum is kept for every state;
    (L)  M[s, f] = N[f, s] = 0   unless seam s borders face f;
    (S)  N D^T = 0               a potential field E = D^T phi with B = 0 is a fixed point for every phi.

The module builds the declared face charts, computes the dimension of the solutions of (G)+(L) and of (S)+(L)
by exact elimination, compares both with the count of boundary cycles and with the number of faces, checks the
registered step against the three requirements and runs changed laws on the receivers of the row 29 record.

    python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_29.forced_step.forced_step --verify
"""

import argparse
from fractions import Fraction
import json
from math import gcd
from pathlib import Path

import networkx as nx
import numpy as np

from ....engine import native_inputs
from ...premises.seam_field_on_matter.result_file import ROOT, compact, digest, header
from ...receipts import matches
from ...row_27.source_written_clock.source_map import native_faces
from .. import camera_pulse, finite_pulse
from ..wave_observability import RECEIVERS, private_seam

HERE = Path(__file__).resolve().parent
OUT = HERE / "forced-step.json"
COHORT = HERE / "level1-cohort.json"
RUNS = "model/candidate_laws/reciprocal_seam/runs"
APERTURE = "model/candidate_laws/reciprocal_seam/openwave/row_04/phase-aperture.json"
SEED = 2026120113                               # registered seed of the release
COHORT_SEEDS = tuple(range(2026120800, 2026120816))
LEVELS = (1, 2, 3, 4)
STEP = Fraction(1, 3)
OTHER_STEP = Fraction(1, 4)
TICKS = 16
# Owners, seams, faces and bridges of the Collider's chart of observer 0 (large-defect-collider at a8956f0,
# science/sphere_field/results.json, key `digest`). The Collider settles the enrollment with its own engine.
COLLIDER = {
    "level1-full": (80, 120, 42, 0), f"level1-seed{SEED}": (80, 105, 27, 4),
    "level2-full": (320, 480, 162, 0), f"level2-seed{SEED}": (317, 409, 94, 26),
    "level3-full": (1280, 1920, 642, 0), f"level3-seed{SEED}": (1278, 1671, 395, 76),
    "level4-full": (5120, 7680, 2562, 0), f"level4-seed{SEED}": (5113, 6789, 1678, 263),
}
# Requirements that each law breaks. Every other requirement holds for it.
BREAKS = {
    "registered": "", "other_time_unit": "", "lobe_weighted": "",
    "unsigned_face_read": "S", "weighted_face_read": "S",
    "unsigned_seam_write": "G", "weighted_seam_write": "G",
    "wider_seam_write": "L",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


# ---------- Charts ----------

class Chart:
    """Owners, oriented seams and faces.

    Seam i runs from its lower to its higher address. `sides[i]` lists the faces that the seam borders, at most
    two, each with the sign with which the walk around that face reads the seam: +1 along its stored direction
    and -1 against it. A seam whose two sides are one face is a bridge: it borders that face and has no entry in
    the boundary matrix C.
    """

    def __init__(self, name, kind, owners, seams, sides, areas, closed):
        self.name, self.kind, self.closed = name, kind, closed
        self.owners, self.seams = tuple(owners), tuple(seams)
        self.sides, self.areas = tuple(tuple(entries) for entries in sides), tuple(areas)
        self.faces = len(self.areas)
        self.boundary = [[] for _ in self.areas]
        self.curl = [{} for _ in self.areas]          # C[s, f] by face
        require(len(self.sides) == len(self.seams), "Every seam names its sides")
        for i, entries in enumerate(self.sides):
            require(self.seams[i][0] < self.seams[i][1], "A seam runs from its lower to its higher address")
            require(len(entries) <= 2 and all(sign in (1, -1) for _, sign in entries), "A seam has two sides")
            for f in {face for face, _ in entries}:
                self.boundary[f].append(i)
                total = sum(sign for face, sign in entries if face == f)
                if total:
                    self.curl[f][i] = total
        self.bridges = sum(1 for i in range(len(self.seams)) if self.bridge(i))
        self.index = {seam: i for i, seam in enumerate(self.seams)}

    def bridge(self, i):
        entries = self.sides[i]
        return len(entries) == 2 and entries[0][0] == entries[1][0]

    def reading(self, field, a, b):
        """The reading of the seam from a towards b."""
        return field[self.index[a, b]] if a < b else -field[self.index[b, a]]

    def divergence(self, field):
        """Every owner's outward sum D E."""
        out = dict.fromkeys(self.owners, Fraction(0))
        for (a, b), value in zip(self.seams, field):
            out[a] += value
            out[b] -= value
        return out

    def gradient(self, potential):
        """The potential field D^T phi."""
        return [Fraction(potential.get(a, 0)) - Fraction(potential.get(b, 0)) for a, b in self.seams]

    def circuit(self, weights):
        """A current of the given thirds around each named face: C applied to the face weights."""
        field = [Fraction(0)] * len(self.seams)
        for f, weight in weights.items():
            for i, sign in self.curl[f].items():
                field[i] += weight * sign
        return field

    def face_of_route(self, route):
        """The face whose boundary is the closed route."""
        rim = sorted(self.index[finite_pulse.edge(a, b)] for a, b in finite_pulse.sides(tuple(route)))
        face, = [f for f in range(self.faces) if sorted(self.boundary[f]) == rim]
        return face


def sphere_chart(name, kind, graph, reverse, enrolled, observer=0):
    """The chart of construction c2 on a three-gateway wiring.

    Owners: the enrolled component of the observer. Seams: its enrolled gateways. Faces: the native faces of the
    wiring, joined across every gateway that is no seam. Area: corner count over six. The construction follows
    `declared_steps` of row 27 and `chartFromWiring` of the Collider and reuses the native faces of the former.
    """
    owners = len(graph)
    inside, frontier = {observer}, [observer]
    while frontier:
        a = frontier.pop()
        for slot in range(3):
            peer = int(graph[a, slot])
            if enrolled[a, slot] and peer not in inside:
                inside.add(peer)
                frontier.append(peer)
    face_of, natives = native_faces(graph, reverse)
    parent = list(range(len(natives)))

    def find(face):
        while parent[face] != face:
            parent[face] = parent[parent[face]]
            face = parent[face]
        return face

    def across(a, slot):
        return int(graph[a, slot]), int(reverse[a, slot])

    def seam(a, slot):
        return a in inside and bool(enrolled[a, slot])

    for a in range(owners):
        for slot in range(3):
            require(bool(enrolled[a, slot]) == bool(enrolled[across(a, slot)]), "An enrollment is not reciprocal")
            if not seam(a, slot):
                parent[find(face_of[a, slot])] = find(face_of[across(a, slot)])
    number = {}
    for a in range(owners):
        for slot in range(3):
            number.setdefault(find(face_of[a, slot]), len(number))
    corners = [0] * len(number)
    for native, orbit in enumerate(natives):
        corners[number[find(native)]] += len(orbit)
    seams, sides = [], []
    for a in sorted(inside):
        for slot in range(3):
            peer = int(graph[a, slot])
            if seam(a, slot) and a < peer:
                seams.append((a, peer))
                sides.append(((number[find(face_of[a, slot])], 1), (number[find(face_of[across(a, slot)])], -1)))
    return Chart(name, kind, sorted(inside), seams, sides, [Fraction(c, 6) for c in corners], True)


def archive(level):
    """Wiring and enrollment of the registered complete sphere of a level."""
    runs = json.loads((ROOT / RUNS / "manifest.json").read_text())["runs"]
    run = next(r for r in runs if r["level"] == level and r["seed"] == SEED)
    path = ROOT / RUNS / run["archive"]
    require(digest(path) == run["archive_sha256"], "The archived sphere differs from the run manifest")
    with np.load(path, allow_pickle=False) as data:
        graph, reverse, rows = (data[key] for key in ("neighbors", "reverse", "primary_rows"))
    ports, _ = native_inputs(graph, reverse, rows)
    enrolled = np.zeros(graph.shape, dtype=bool)
    for owner, row in enumerate(ports):
        for slot, _ in row:
            enrolled[owner, slot] = True
    return graph, reverse, enrolled


def enrollment_word(enrolled):
    """One digit per owner: the sum of 1 << slot over its enrolled gateways."""
    return "".join(str(sum(1 << slot for slot in range(3) if row[slot])) for row in enrolled)


def island_enrollment(graph, reverse, observer=0):
    """Every gateway enrolled except five of the six that leave the ring of one native hexagon.

    The ring hangs on the rest of the sphere by one bridge, so the face around it has two boundary cycles. The
    hexagon is the first in dart order that holds neither the observer nor one of its three neighbours.
    """
    _, natives = native_faces(graph, reverse)
    near = {observer, *(int(peer) for peer in graph[observer])}
    ring = next(orbit for orbit in natives if len(orbit) == 6 and near.isdisjoint(a for a, _ in orbit))
    members = {a for a, _ in ring}
    leaving = sorted((a, slot) for a in members for slot in range(3) if int(graph[a, slot]) not in members)
    require(len(leaving) == 6, "A hexagon ring has six gateways that leave it")
    enrolled = np.ones(graph.shape, dtype=bool)
    for a, slot in leaving[1:]:
        enrolled[a, slot] = enrolled[int(graph[a, slot]), int(reverse[a, slot])] = False
    return enrolled


def figure_eight():
    """Two triangles that share owner 0, drawn on a sphere: the outer face pinches at that owner."""
    seams = ((0, 1), (0, 2), (0, 3), (0, 4), (1, 2), (3, 4))
    inner_a, inner_b, outer = 0, 1, 2
    plus = (inner_a, outer, inner_b, outer, inner_a, inner_b)      # 0→1→2→0 and 0→3→4→0 bound the triangles
    minus = (outer, inner_a, outer, inner_b, outer, outer)
    return Chart("figure-eight", "two triangles sharing one owner, unit areas", range(5), seams,
                 [((p, 1), (m, -1)) for p, m in zip(plus, minus, strict=True)], [Fraction(1)] * 3, True)


def camera_chart():
    """The Level 202 camera of the row 29 record: every enrolled six-seam face, unit areas.

    Each face keeps the direction of its canonical ring in the record, so two faces can read a shared seam
    with the same sign.
    """
    _, edges, faces, launch = camera_pulse.load_chart()
    incidence = camera_pulse.signed_incidence(faces)
    owners = sorted({owner for seam in edges for owner in seam})
    chart = Chart("level202-camera", "row 29 camera, enrolled six-seam faces, unit areas", owners, edges,
                  [incidence.get(seam, ()) for seam in edges], [Fraction(1)] * len(faces), False)
    return chart, faces, launch


def cohort():
    """Enrollment words of the sixteen Level 1 seeds, as the registered kernel settles them."""
    return json.loads(COHORT.read_text())


def kernel_cohort():
    """Settle the sixteen Level 1 seeds with the registered kernel. Compiles the kernel once per seed."""
    from ....coupled.native import KERNEL_HASH, prepared_sphere

    graph, reverse, registered = archive(1)
    seeds = {}
    for seed in (SEED, *COHORT_SEEDS):
        sphere = prepared_sphere(1, seed)
        require(np.array_equal(sphere.graph, graph) and np.array_equal(sphere.reverse, reverse),
                "The kernel settles another wiring")
        ports, _ = native_inputs(sphere.graph, sphere.reverse, sphere.rows)
        word = "".join(str(sum(1 << slot for slot, _ in row)) for row in ports)
        if seed == SEED:
            require(word == enrollment_word(registered), "The kernel and the archive enrol different gateways")
        else:
            seeds[str(seed)] = {"enrolled": word, "primary_rows_sha256": sphere.provenance["rows_sha256"]}
    return {"level": 1, "kernel_sha256": KERNEL_HASH,
            "enrolled": "one digit per owner, the sum of 1 << slot over its mutually enrolled gateways",
            "seeds": seeds}


def sphere_charts():
    """The declared chart on the registered spheres, with every gateway enrolled, and on the Level 1 cohort."""
    for level in LEVELS:
        graph, reverse, enrolled = archive(level)
        yield sphere_chart(f"level{level}-full", "declared chart, every gateway enrolled", graph, reverse,
                           np.ones(graph.shape, dtype=bool))
        yield sphere_chart(f"level{level}-seed{SEED}", "declared chart, registered seed", graph, reverse, enrolled)
    graph, reverse, _ = archive(1)
    for seed, entry in cohort()["seeds"].items():
        enrolled = np.array([[int(digit) >> slot & 1 for slot in range(3)] for digit in entry["enrolled"]], dtype=bool)
        yield sphere_chart(f"level1-seed{seed}", "declared chart, cohort seed", graph, reverse, enrolled)


def control_charts():
    graph, reverse, _ = archive(1)
    yield sphere_chart("level1-island", "declared chart, supplied enrollment with one hexagon ring on a bridge",
                       graph, reverse, island_enrollment(graph, reverse))
    yield figure_eight()


# ---------- Solution spaces ----------

def exact_rank(rows):
    """Rank over the rationals of sparse integer rows, by fraction-free elimination."""
    pivots = {}
    for row in rows:
        row = {column: value for column, value in row.items() if value}
        while row:
            column = min(row)
            pivot = pivots.get(column)
            if pivot is None:
                pivots[column] = row
                break
            a, b = row[column], pivot[column]
            row = {k: v for k in row.keys() | pivot.keys() if (v := b * row.get(k, 0) - a * pivot.get(k, 0))}
            if row:
                common = gcd(*row.values())
                row = {k: v // common for k, v in row.items()}
    return len(pivots)


def equations(chart, requirement, faces=None):
    """The linear equations of (G) or of (S) on the entries that (L) admits.

    (G): (D M)[v, f] = sum over s of D[v, s] M[s, f] = 0 with unknowns M[s, f].
    (S): (N D^T)[f, v] = sum over s of N[f, s] D[v, s] = 0 with unknowns N[f, s].
    """
    unknowns, rows = {}, {}
    for f in range(chart.faces) if faces is None else faces:
        for i in chart.boundary[f]:
            unknown = unknowns.setdefault((i, f) if requirement == "G" else (f, i), len(unknowns))
            tail, head = chart.seams[i]
            for owner, sign in ((tail, 1), (head, -1)):
                rows.setdefault((owner, f) if requirement == "G" else (f, owner), {})[unknown] = sign
    return len(unknowns), list(rows.values())


def solution_space(chart, requirement, faces=None):
    unknowns, rows = equations(chart, requirement, faces)
    rank = exact_rank(rows)
    return {"unknowns": unknowns, "equations": len(rows), "rank": rank, "dimension": unknowns - rank}


def boundary_structure(chart, f):
    """Blocks of the graph of the boundary seams of a face: bridges and cycles."""
    graph = nx.Graph()
    graph.add_edges_from(chart.seams[i] for i in chart.boundary[f])
    parts = nx.number_connected_components(graph) if graph.number_of_nodes() else 0
    bridges, cycles, other = 0, [], 0
    for block in nx.biconnected_component_edges(graph):
        block = sorted(chart.index[finite_pulse.edge(a, b)] for a, b in block)
        if len(block) == 1:
            bridges += 1
        elif len(block) == len({owner for i in block for owner in chart.seams[i]}):
            cycles.append(block)                 # a two-connected block with as many seams as owners is one cycle
        else:
            other += 1
    return {"seams": graph.number_of_edges(), "owners": graph.number_of_nodes(), "parts": parts,
            "bridges": bridges, "cycles": sorted(cycles), "other_blocks": other,
            "cycle_rank": graph.number_of_edges() - graph.number_of_nodes() + parts,
            "two_sided": sum(1 for i in chart.boundary[f] if chart.bridge(i))}


def nonzero_entries_of_d_c(chart):
    count = 0
    for column in chart.curl:
        sums = {}
        for i, sign in column.items():
            tail, head = chart.seams[i]
            sums[tail] = sums.get(tail, 0) + sign
            sums[head] = sums.get(head, 0) - sign
        count += sum(1 for value in sums.values() if value)
    return count


def chart_report(chart):
    """Dimensions by elimination, boundary cycles by the block structure, and the registered step."""
    gauss, rest = solution_space(chart, "G"), solution_space(chart, "S")
    kinds = {"one_simple_cycle": 0, "one_cycle_with_bridges": 0, "several_cycles": 0, "no_cycle": 0}
    cycles, forced, other_faces = 0, 0, []
    for f in range(chart.faces):
        shape = boundary_structure(chart, f)
        own = [solution_space(chart, requirement, [f])["dimension"] for requirement in "GS"]
        count = len(shape["cycles"])
        require(shape["other_blocks"] == 0 and shape["parts"] == 1, "A face boundary is no tree of cycles and bridges")
        require(own == [count, count] and shape["cycle_rank"] == count, "A face holds another number of solutions")
        require(not chart.closed or shape["two_sided"] == shape["bridges"], "A bridge of a face has two faces")
        column = {i: sign for i, sign in chart.curl[f].items() if sign}
        require(set(column) == set().union(*shape["cycles"]) and all(abs(sign) == 1 for sign in column.values()),
                "The curl column of a face is no signed sum of its boundary cycles")
        cycles += count
        forced += shape["bridges"]
        kind = ("no_cycle" if count == 0 else "several_cycles" if count > 1
                else "one_cycle_with_bridges" if shape["bridges"] else "one_simple_cycle")
        kinds[kind] += 1
        if count != 1:
            other_faces.append({"face": f, "area": str(chart.areas[f]), "boundary_seams": shape["seams"],
                                "bridges": shape["bridges"], "cycles": [len(cycle) for cycle in shape["cycles"]],
                                "dimension": count})
    require(gauss["dimension"] == rest["dimension"] == cycles, "The elimination and the cycle count disagree")
    report = {"chart": chart.name, "kind": chart.kind, "owners": len(chart.owners), "seams": len(chart.seams),
              "faces": chart.faces, "bridges": chart.bridges,
              "seams_on_no_face": sum(1 for entries in chart.sides if not entries),
              "gauss_and_locality": gauss, "rest_and_locality": rest, "boundary_cycles": cycles,
              "dimension_minus_faces": gauss["dimension"] - chart.faces,
              "faces_by_boundary": kinds, "bridge_entries_forced_to_zero": forced,
              "faces_with_another_dimension": other_faces,
              "nonzero_entries_of_D_C": nonzero_entries_of_d_c(chart),
              "registered_step_failures": failures(chart, face_step(chart))}
    if chart.closed:
        report["euler_characteristic"] = len(chart.owners) - len(chart.seams) + chart.faces
        require(report["euler_characteristic"] == 2, "The chart is no connected graph on a sphere")
    if chart.name in COLLIDER:
        require(COLLIDER[chart.name] == (len(chart.owners), len(chart.seams), chart.faces, chart.bridges),
                "The chart differs from the Collider's chart")
        report["equals_the_collider_chart_in_owners_seams_faces_bridges"] = True
    return report


# ---------- Laws ----------

def face_step(chart, read=None, write=None, h=STEP):
    """N = diag(h / A_f) read^T and M = h write, each table held by face. The default tables are C."""
    read = chart.curl if read is None else read
    write = chart.curl if write is None else write
    n = [{i: h / area * c for i, c in row.items() if c} for row, area in zip(read, chart.areas, strict=True)]
    m = [{i: h * c for i, c in column.items() if c} for column in write]
    return n, m


def seam_weights(chart):
    """Half the summed area of the faces on the sides of each seam."""
    return [sum((chart.areas[face] for face, _ in entries), Fraction(0)) / 2 for entries in chart.sides]


def laws(chart):
    """The registered step and the changed laws, each keyed by the name used in BREAKS."""
    curl, weight = chart.curl, seam_weights(chart)
    unsigned = [{i: abs(c) for i, c in column.items()} for column in curl]
    weighted = [{i: weight[i] * c for i, c in column.items()} for column in curl]
    gram = [{} for _ in curl]                          # C^T C by face
    for g, column in enumerate(curl):
        for i, sign in column.items():
            for f in {face for face, _ in chart.sides[i]}:
                gram[g][f] = gram[g].get(f, 0) + sign * curl[f][i]
    wider = [{} for _ in curl]                         # C C^T C / 9: a face writes one ring beyond its boundary
    for g, row in enumerate(gram):
        for f, value in row.items():
            for i, sign in curl[f].items():
                wider[g][i] = wider[g].get(i, 0) + Fraction(value * sign, 9)
    out = {
        "registered": face_step(chart),
        "unsigned_face_read": face_step(chart, read=unsigned),
        "weighted_face_read": face_step(chart, read=weighted),
        "unsigned_seam_write": face_step(chart, write=unsigned),
        "weighted_seam_write": face_step(chart, write=weighted),
        "wider_seam_write": face_step(chart, write=wider),
        "other_time_unit": face_step(chart, h=OTHER_STEP),
    }
    lobed = several_cycles(chart)
    if lobed:
        face, shape = lobed
        doubled = list(curl)                           # one face reads and writes its first cycle twice
        doubled[face] = {i: c * (2 if i in shape["cycles"][0] else 1) for i, c in curl[face].items()}
        out["lobe_weighted"] = face_step(chart, read=doubled, write=doubled)
    return out


def several_cycles(chart):
    """The first face whose boundary holds more than one cycle, with its block structure."""
    return next(((f, shape) for f, shape in ((f, boundary_structure(chart, f)) for f in range(chart.faces))
                 if len(shape["cycles"]) > 1), None)


def failures(chart, law):
    """Nonzero entries of D M (G), entries off the boundary of their face (L) and nonzero entries of N D^T (S)."""
    n, m = law
    out = {"G": 0, "L": 0, "S": 0}
    for f in range(chart.faces):
        border = set(chart.boundary[f])
        for table, key in ((m[f], "G"), (n[f], "S")):
            sums = {}
            for i, value in table.items():
                tail, head = chart.seams[i]
                sums[tail] = sums.get(tail, 0) + value
                sums[head] = sums.get(head, 0) - value
                out["L"] += i not in border
            out[key] += sum(1 for value in sums.values() if value)
    return out


def a_multiple_of_the_curl(chart, law):
    """Whether M = C diag(lambda) and N = diag(nu) C^T for some numbers lambda and nu."""
    for table in law:
        for row, column in zip(table, chart.curl, strict=True):
            if row and (set(row) != set(column) or len({value / column[i] for i, value in row.items()}) != 1):
                return False
    return True


def advance(law, electric, magnetic):
    n, m = law
    magnetic = [b - sum(c * electric[i] for i, c in row.items()) for b, row in zip(magnetic, n, strict=True)]
    electric = list(electric)
    for b, column in zip(magnetic, m, strict=True):
        if b:
            for i, c in column.items():
                electric[i] += c * b
    return electric, magnetic


# ---------- Preparations and receivers ----------

def potential_field(chart, charge):
    """The potential field of resting charges: E = D^T phi with D D^T phi = charge, by exact elimination."""
    owners = chart.owners
    place = {owner: k for k, owner in enumerate(owners)}
    require(sum(charge.values()) == 0, "A closed chart holds no net charge")
    rows = [{} for _ in owners]
    for a, b in chart.seams:
        i, j = place[a], place[b]
        for p, q, value in ((i, i, 1), (j, j, 1), (i, j, -1), (j, i, -1)):
            rows[p][q] = rows[p].get(q, Fraction(0)) + value
    right = [Fraction(charge.get(owner, 0)) for owner in owners]
    ground = len(owners) - 1                       # the last owner holds potential zero
    for row in rows:
        row.pop(ground, None)
    for k in range(ground):
        pivot = rows[k][k]
        for j in [j for j in range(ground) if j != k and k in rows[j]]:
            factor = rows[j].pop(k) / pivot
            for q, value in rows[k].items():
                if q != k:
                    rows[j][q] = rows[j].get(q, Fraction(0)) - factor * value
            right[j] -= factor * right[k]
    potential = {owners[k]: right[k] / rows[k][k] for k in range(ground)}
    field = chart.gradient(potential)
    require(chart.divergence(field) == {owner: Fraction(charge.get(owner, 0)) for owner in owners},
            "The potential field has another divergence")
    return field


def camera_setup():
    """The camera chart, its three receivers and three preparations.

    rest: a negative unit rests at one owner of each receiver seam with one third on each of its three
    neighbours; the potential is -1 at the three unit owners, so one third stands on each of their seams.
    receiver_circuits: one unit circuit on each receiver face, released together.
    birth_circuit: the unit circuit on the launch face of the rank-49 record of row 29.
    """
    chart, faces, launch = camera_chart()
    degree = {}
    for seam in chart.seams:
        for owner in seam:
            degree[owner] = degree.get(owner, 0) + 1
    receivers, units = [], []
    for face in RECEIVERS:
        a, b = private_seam(faces, face)
        receivers.append({"face": face, "seam": (a, b)})
        units.append(next(owner for owner in (a, b) if degree[owner] == 3))
    rest = chart.gradient(dict.fromkeys(units, -1))
    charge = {owner: value for owner, value in chart.divergence(rest).items() if value}
    require(sorted(charge.values()) == [-3] * 3 + [1] * 9, "The three resting units overlap")
    preparations = {
        "rest": {"field": rest, "resting_units_at": units,
                 "charges_in_thirds": [[owner, str(value)] for owner, value in sorted(charge.items())]},
        "receiver_circuits": {"field": chart.circuit(dict.fromkeys(RECEIVERS, 3)), "faces": list(RECEIVERS)},
        "birth_circuit": {"field": chart.circuit({launch: 3}), "faces": [launch]},
    }
    return chart, receivers, preparations


def level1_setup():
    """The declared chart of the registered Level 1 sphere with the stations of the row 29 Level 1 record.

    rest: the charges of that record, a negative unit at the charged station and three thirds at its
    compensators, with their exact potential field. birth_circuit: the unit circuit on its booked route.
    """
    graph, reverse, enrolled = archive(1)
    chart = sphere_chart(f"level1-seed{SEED}", "declared chart, registered seed", graph, reverse, enrolled)
    _, ports, wiring = finite_pulse.level_1_chart()
    donor, loop = finite_pulse.SOURCE_LEVEL_1
    references, _ = finite_pulse.charge_reference(ports, donor, loop)
    seams = {finite_pulse.edge(a, b) for a, links in ports.items() for _, b in links}
    require(sorted(seams) == sorted(chart.seams), "The two readers enrol different seams")
    elementary = finite_pulse.enrolled_faces(wiring, seams)
    receivers = [{"face": None, "seam": tuple(seam)}
                 for seam in finite_pulse.pick_receivers(elementary, loop, {donor, *loop, *references})]
    charge = {loop[0]: -3, **dict.fromkeys(references, 1)}
    launch = chart.face_of_route(loop)
    preparations = {
        "rest": {"field": potential_field(chart, charge),
                 "charges_in_thirds": [[owner, str(value)] for owner, value in sorted(charge.items())]},
        "birth_circuit": {"field": chart.circuit({launch: 3}), "faces": [launch]},
    }
    return chart, receivers, preparations


def trace(chart, law_table, field, receivers, ticks=TICKS):
    """Run every law from one preparation and return what all readers and the named receivers record.

    A reading is in thirds of e. The Gauss comparison of an owner is its outward sum less its value at
    release. Every law is compared with the registered step at the same tick.
    """
    charge = chart.divergence(field)
    histories = {}
    for name, law in law_table.items():
        electric, magnetic, history = list(field), [Fraction(0)] * chart.faces, []
        for _ in range(ticks):
            electric, magnetic = advance(law, electric, magnetic)
            gauss = {owner: value - charge[owner] for owner, value in chart.divergence(electric).items()}
            history.append((electric, magnetic, gauss))
        histories[name] = history
    reference = histories["registered"]
    out = {}
    for name, history in histories.items():
        record = {
            "faces_with_a_nonzero_reading_by_tick": [sum(1 for b in magnetic if b) for _, magnetic, _ in history],
            "seams_changed_since_release_by_tick": [sum(1 for x, y in zip(electric, field) if x != y)
                                                    for electric, _, _ in history],
            "seams_that_differ_from_the_registered_step_by_tick": [
                sum(1 for x, y in zip(electric, registered) if x != y)
                for (electric, _, _), (registered, _, _) in zip(history, reference)],
            "owners_with_a_changed_gauss_comparison_by_tick": [sum(1 for value in gauss.values() if value)
                                                               for _, _, gauss in history],
            "largest_face_reading_at_tick_1": str(max(abs(b) for b in history[0][1])),
            "largest_gauss_comparison_at_tick_1": str(max(abs(value) for value in history[0][2].values())),
            "receivers": [],
        }
        for receiver in receivers:
            a, b = receiver["seam"]
            entry = {"seam": [a, b], "released_reading": str(chart.reading(field, a, b))}
            if receiver["face"] is not None:
                entry["face"] = receiver["face"]
            differs = next((t for t in range(ticks) if chart.reading(history[t][0], a, b)
                            != chart.reading(reference[t][0], a, b)), None)
            entry["first_tick_the_reading_differs_from_the_registered_step"] = None if differs is None else differs + 1
            if differs is not None:
                entry["reading"] = str(chart.reading(history[differs][0], a, b))
                entry["registered_reading"] = str(chart.reading(reference[differs][0], a, b))
            changed = next((t for t in range(ticks) if history[t][2][a] or history[t][2][b]), None)
            entry["first_tick_a_gauss_comparison_changes"] = None if changed is None else changed + 1
            if changed is not None:
                entry["gauss_comparisons"] = [[owner, str(history[changed][2][owner])] for owner in (a, b)]
            record["receivers"].append(entry)
        out[name] = record
    return out


def control(setup):
    chart, receivers, preparations = setup
    law_table = laws(chart)
    requirement_failures = {name: failures(chart, law) for name, law in law_table.items()}
    for name, failed in requirement_failures.items():
        require({key for key, count in failed.items() if count} == set(BREAKS[name]),
                f"{name} breaks another set of requirements")
    out = {"chart": chart.name, "ticks": TICKS, "reading_unit": "e/3",
           "receivers": [{key: value for key, value in receiver.items() if value is not None}
                         for receiver in receivers],
           "laws": {name: {"breaks": BREAKS[name], "failures": requirement_failures[name],
                           "a_multiple_of_the_curl": a_multiple_of_the_curl(chart, law_table[name])}
                    for name in law_table},
           "preparations": {}}
    for name, preparation in preparations.items():
        field = preparation.pop("field")
        out["preparations"][name] = {**preparation, "laws": trace(chart, law_table, field, receivers)}
    return json.loads(json.dumps(out))


def lobe_freedom(chart):
    """A step with two weights on one face that keeps (G), (L) and (S) and is no multiple of the curl."""
    law = laws(chart)["lobe_weighted"]
    face, shape = several_cycles(chart)
    record = {"chart": chart.name, "face": face, "cycles": [len(cycle) for cycle in shape["cycles"]],
              "bridges": shape["bridges"], "weight_on_the_first_cycle": 2, "weight_on_the_other_cycles": 1,
              "failures": failures(chart, law), "a_multiple_of_the_curl": a_multiple_of_the_curl(chart, law)}
    require(not any(record["failures"].values()) and not record["a_multiple_of_the_curl"],
            "The two-weight step breaks a requirement or is a multiple of the curl")
    return record


def result():
    inputs = [f"{RUNS}/manifest.json", *(f"{RUNS}/level{level}-seed{SEED}.npz" for level in LEVELS), APERTURE,
              str(COHORT.relative_to(ROOT))]
    charts = [chart_report(chart) for chart in sphere_charts()]
    camera = camera_setup()
    charts.append(chart_report(camera[0]))
    controls = list(control_charts())
    charts += [chart_report(chart) for chart in controls]
    return {**header(inputs, SEED), "step": str(STEP), "other_step": str(OTHER_STEP),
            "charts": charts,
            "lobe_freedom": [lobe_freedom(chart) for chart in controls],
            "controls": [control(camera), control(level1_setup())]}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    actions = parser.add_mutually_exclusive_group()
    actions.add_argument("--verify", action="store_true", help="compare with forced-step.json")
    actions.add_argument("--write", action="store_true", help="write forced-step.json")
    parser.add_argument("--cohort", action="store_true",
                        help="settle the sixteen Level 1 seeds with the registered kernel and compare with, "
                             "or with --write replace, level1-cohort.json")
    args = parser.parse_args()
    if args.cohort:
        settled = kernel_cohort()
        if args.write:
            COHORT.write_text(compact(settled) + "\n")
        elif not matches(COHORT, settled):
            parser.exit(1, "The kernel settles another cohort.\n")
        else:
            print("Verified the sixteen enrollments against the registered kernel.")
        return
    record = result()
    if args.write:
        OUT.write_text(compact(record) + "\n")
    elif args.verify:
        if not matches(OUT, record):
            parser.exit(1, "The forced-step record differs from forced-step.json.\n")
        print("Verified the dimensions on every chart, the registered step and the changed laws.")
    else:
        print(compact(record))


if __name__ == "__main__":
    main()
