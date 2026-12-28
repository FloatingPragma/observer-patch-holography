"""Check the three-colour witnesses, native comparisons and actual oriented cell exactly."""

import ast
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, permutations, product
import json
from math import prod
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PERMS = tuple(permutations(range(3)))
CHOICES = tuple(product(range(2), repeat=3))
OUTCOMES = tuple(product(range(3), repeat=3))


@dataclass(frozen=True)
class Golden:
    """a+bφ with φ²=1+φ. All divisions in the calculation have rational divisors."""

    a: F = F(0)
    b: F = F(0)

    def __add__(self, other):
        if not isinstance(other, Golden):
            other = Golden(other)
        return Golden(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Golden(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        if not isinstance(other, Golden):
            return Golden(self.a * other, self.b * other)
        return Golden(
            self.a * other.a + self.b * other.b,
            self.a * other.b + self.b * other.a + self.b * other.b,
        )

    __rmul__ = __mul__

    def __truediv__(self, scalar):
        return self * F(1, scalar)


PHI = Golden(0, 1)
ZERO = Golden()
ONE = Golden(1)
R = tuple(
    tuple(x / 2 for x in row)
    for row in ((PHI - 1, -PHI, ONE), (PHI, ONE, PHI - 1), (-ONE, PHI - 1, PHI))
)
C = ((ZERO, ZERO, ONE), (ONE, ZERO, ZERO), (ZERO, ONE, ZERO))
IDENTITY = tuple(tuple(Golden(int(i == j)) for j in range(3)) for i in range(3))
WEIGHTS = ((PHI - 1) * (PHI - 1) / 4, PHI * PHI / 4, ONE / 4)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def apply(m, v):
    return tuple(dot(row, v) for row in m)


def multiply(a, b):
    columns = tuple(zip(*b, strict=True))
    return tuple(tuple(dot(row, col) for col in columns) for row in a)


def sign(p):
    return (-1) ** sum(x > y for x, y in combinations(p, 2))


def det(matrix):
    return sum(sign(p) * prod(matrix[i][j] for i, j in enumerate(p)) for p in PERMS)


def oriented_cell():
    # Use the actual face labels without importing screen.py's NumPy dependency.
    tree = ast.parse((HERE.parents[2] / "screen.py").read_text())
    faces = next(
        ast.literal_eval(node.value)
        for node in tree.body
        if isinstance(node, ast.Assign)
        and any(isinstance(t, ast.Name) and t.id == "FACES" for t in node.targets)
    )
    vertices = []
    for a, b in product((-1, 1), repeat=2):
        v = (ZERO, ONE * a, PHI * b)
        vertices += [v, v[1:] + v[:1], v[2:] + v[:2]]
    neighbours = {
        a: {
            b
            for b in vertices
            if dot(
                tuple(x - y for x, y in zip(a, b)), tuple(x - y for x, y in zip(a, b))
            )
            == Golden(4)
        }
        for a in vertices
    }
    # Fix a chart by one triangular face. The other triangle on a shared
    # edge determines the adjacent chart's third vertex uniquely.
    seed = next(
        t
        for t in combinations(vertices, 3)
        if all(b in neighbours[a] for a, b in combinations(t, 2))
    )
    coords = dict(zip(faces[0], seed, strict=True))
    while len(coords) < 12:
        before = len(coords)
        for face in faces:
            missing = [u for u in face if u not in coords]
            if len(missing) == 1:
                a, b = (coords[u] for u in face if u in coords)
                common = (neighbours[a] & neighbours[b]) - set(coords.values())
                if len(common) == 1:
                    coords[missing[0]] = common.pop()
        assert before < len(coords)
    by_vertex = {v: k for k, v in coords.items()}
    assert len(by_vertex) == 12
    oriented = {t[j:] + t[:j] for t in faces for j in range(3)}
    for t in faces:
        assert all(coords[b] in neighbours[coords[a]] for a, b in combinations(t, 2))
    generators = []
    for op in (R, C):
        assert det(op) == ONE and multiply(op, tuple(zip(*op))) == IDENTITY
        perm = tuple(by_vertex[apply(op, coords[i])] for i in range(12))
        assert all(tuple(perm[i] for i in t) in oriented for t in faces)
        generators.append(perm)
    identity = tuple(range(12))
    group = {identity}
    todo = [identity]
    while todo:
        state = todo.pop()
        for table in generators:
            moved = tuple(table[i] for i in state)
            if moved not in group:
                group.add(moved)
                todo.append(moved)
    assert (
        len(group) == 60 and {tuple(g[i] for i in faces[0]) for g in group} == oriented
    )
    return len(group)


def spectra():
    overlap = tuple(
        tuple(prod(R[i][j] for i, j in zip(p, q)) for q in PERMS) for p in PERMS
    )
    rotation = multiply(overlap, tuple(zip(*overlap)))
    # Each Fourier entry is ω^(p·q)/(3√3). In the row Gram matrix the
    # conjugate phases occur equally often; ω+ω²=−1.
    fourier = []
    for p in PERMS:
        row = []
        for q in PERMS:
            phases = Counter((dot(p, k) - dot(q, k)) % 3 for k in PERMS)
            assert phases[1] == phases[2]
            row.append(Golden(F(phases[0] - phases[1], 27)))
        fourier.append(row)
    signs = tuple(Golden(sign(p)) for p in PERMS)
    for gram, multiplicities in (
        (rotation, {F(1): 1, F(1, 4): 4, F(1, 16): 1}),
        (fourier, {F(1): 1, F(1, 3): 1, F(0): 4}),
    ):
        assert apply(gram, signs) == signs
        # Diagonalizability follows from Gram symmetry. Polynomial projectors
        # verify each eigenvalue and its rank without numerical diagonalization.
        ident = tuple(tuple(Golden(int(i == j)) for j in range(6)) for i in range(6))
        for val, rank in multiplicities.items():
            proj = ident
            for other in multiplicities:
                if other != val:
                    shifted = tuple(
                        tuple(
                            (x - other * ident[i][j]) / (val - other)
                            for j, x in enumerate(row)
                        )
                        for i, row in enumerate(gram)
                    )
                    proj = multiply(proj, shifted)
            assert multiply(gram, proj) == tuple(
                tuple(val * x for x in row) for row in proj
            )
            assert sum(proj[i][i] for i in range(6)) == Golden(rank)


def permutation_vertices():
    """Certify all six vertices of the two-common-basis comparison.

    If two sites use the same orthonormal basis, one determinant minor
    leaves the squared overlap between its missing axis and the other
    site's observed axis, divided by six. This mixed cell depends linearly
    on the doubly stochastic overlap matrix. Every such matrix is a mixture
    of these permutation vertices (Birkhoff). A different measurement basis
    at each of the three sites is outside this two-common-basis result.
    """
    for relabel in PERMS:
        for settings in CHOICES:
            paid = Counter()
            for z in PERMS:
                outcome = tuple(
                    relabel[slot] if choice else slot
                    for slot, choice in zip(z, settings)
                )
                paid[outcome] += 1
            for outcome in OUTCOMES:
                if len(set(settings)) == 1:
                    expected = int(outcome in PERMS)
                else:
                    odd = next(
                        i for i, s in enumerate(settings) if settings.count(s) == 1
                    )
                    shared = [slot for i, slot in enumerate(outcome) if i != odd]
                    expected = 0
                    if len(set(shared)) == 2:
                        missing = 3 - sum(shared)
                        first, second = (
                            (missing, outcome[odd])
                            if settings[odd]
                            else (outcome[odd], missing)
                        )
                        expected = int(relabel[first] == second)
                assert paid[outcome] == expected


def full_tables(records):
    reader = runpy.run_path(str(HERE / "read.py"))
    assert sum(WEIGHTS) == ONE
    choices = (IDENTITY, R)
    for panel in reader["load"]("books.json.gz").values():
        counts = {s: Counter() for s in CHOICES}
        for z in PERMS:
            for k, w in enumerate(WEIGHTS):
                f = tuple((k - i) % 3 for i in z)
                label = "".join(map(str, z)) + "/" + "".join(map(str, f))
                native = panel["cases"][label]
                for settings in CHOICES:
                    name = "".join(map(str, settings))
                    slots = reader["read_window"](
                        panel,
                        native["settings"][name],
                        settings,
                        (0, 1, 2),
                        [native["prep"]],
                    )
                    counts[settings][slots] += w / 6
        for settings in CHOICES:
            name = "".join(map(str, settings))
            for index, outcome in enumerate(OUTCOMES):
                axes = tuple(
                    tuple(choices[s][i][j] for i in range(3))
                    for s, j in zip(settings, outcome)
                )
                amplitude = det(axes)
                assert amplitude * amplitude / 6 == counts[settings].get(outcome, ZERO)
                # In the Fourier run a mixed selection fixes two same-basis
                # labels and leaves a flat single-axis probability 1/3.
                if len(set(settings)) == 1:
                    expected = 6 * int(len(set(outcome)) == 3)
                else:
                    pair = [i for i, s in enumerate(settings) if settings.count(s) == 2]
                    expected = 2 * int(outcome[pair[0]] != outcome[pair[1]])
                assert records["countsInLexicographicOrder"][name][index] == expected


def herald(records):
    x = (ONE, ZERO, ZERO)
    alice = apply(R, (ZERO, ONE, ZERO))
    bob = apply(C, apply(R, (ZERO, ZERO, ONE)))
    assert alice == (-PHI / 2, ONE / 2, (PHI - 1) / 2) and bob == (
        PHI / 2,
        ONE / 2,
        (PHI - 1) / 2,
    )
    # Effects on the even/odd superpositions of x,y require no irrational
    # normalization in the squared probabilities. The incoherent control is
    # their equal mixture and has identical readout for both axes.
    low = (PHI - 1) * (PHI - 1) / 8
    high = (PHI + 1) * (PHI + 1) / 8
    for sense, expected in ((1, (low, high)), (-1, (high, low))):
        assert (
            tuple(
                (v[0] + sense * v[1]) * (v[0] + sense * v[1]) / 2 for v in (alice, bob)
            )
            == expected
        )
    assert (low + high) / 2 == (PHI * PHI + 1) / 8
    assert high - low == PHI / 2
    assert 2 * (bob[0] * bob[1] - alice[0] * alice[1]) == PHI
    assert 2 * (bob[0] * bob[2] - alice[0] * alice[2]) == ONE
    coherent = {}
    native = {}
    for a, b in product(range(2), repeat=2):
        key = f"{a}{b}"
        # Compress IDENTITY−2|axis><axis| to the two surviving levels *after*
        # the z herald. The truncated axis retains its original norm.
        p, q = (x, alice)[a][:2], (x, bob)[b][:2]
        wedge = p[0] * q[1] - p[1] * q[0]
        coherent[key] = ONE - dot(p, p) - dot(q, q) + 2 * wedge * wedge
        native[key] = dot(WEIGHTS, records["heraldedCorrelationByRelabelling"][key])
    assert coherent == {"00": -ONE, "01": -PHI / 4, "10": -PHI / 4, "11": ONE / 2}
    assert native == {**coherent, "11": -PHI / 2}
    bob_basis = multiply(C, multiply(R, C))
    assert all(
        bob_basis[i][j] * bob_basis[i][j] == R[i][j] * R[i][j]
        for i, j in product(range(3), repeat=2)
    )
    reader = runpy.run_path(str(HERE / "read.py"))
    for panel in reader["load"]("herald.json.gz").values():
        means = Counter()
        marginals = Counter()
        for case_name, case in panel["cases"].items():
            k = int(case_name.split("/")[1])
            (mark,) = reader["read_window"](
                panel, case["first"], (0, 0, 0), (2,), [case["prep"]]
            )
            if mark != 2:
                continue
            for name, win in case["choices"].items():
                a, b = map(int, name)
                u, v = reader["read_window"](
                    panel,
                    win,
                    (a, b, 0),
                    (0, 1),
                    [case["prep"], case["first"]["books"]],
                )
                w = (
                    WEIGHTS[k] / 2
                )  # Exactly two retained first-slot permutations per relabelling.
                marginals[name, 0, u] += w
                marginals[name, 1, v] += w
                means[name] += w * (1 - 2 * (u == a)) * (1 - 2 * (v == b))
        assert means == native
        for a, b in product(range(2), repeat=2):
            for site, basis in enumerate(((IDENTITY, R)[a], (IDENTITY, bob_basis)[b])):
                for slot in range(3):
                    axis = tuple(row[slot] for row in basis)
                    assert (
                        marginals.get((f"{a}{b}", site, slot), ZERO)
                        == dot(axis[:2], axis[:2]) / 2
                    )
    return coherent, native


def check():
    assert oriented_cell() == 60
    spectra()
    permutation_vertices()
    raw = json.loads((HERE / "readings.json").read_bytes())
    full_tables(raw)
    return herald(raw)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
    print(
        "60 proper turns, both six-dimensional overlap spectra and all 216 common-turn probabilities verified."
    )
    print(
        "Heralded E00, E01, E10 agree at −1, −φ/4, −φ/4. E11 is 1/2 coherently and −φ/2 on the paid records."
    )
