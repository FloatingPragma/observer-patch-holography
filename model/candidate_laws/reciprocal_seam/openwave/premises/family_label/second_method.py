"""Family label premise: second method, exact, in plain Python.

From the RER root, after transport_test.py and collar_exchange.py:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/family_label/second_method.py

Shares no code with the other two scripts and imports nothing from the model package, NumPy or SymPy. It reads
registered data only: the seam list and the fixture of the registered Level 202 tile, the 84-contact route as
recorded in model/experiments/joined_seam/current_epoch_records.json, and the Level 1 arrays of the release. The
register is the twelve-port address of one load-one stock, a commissioned construction (a settled single holds a
sharp mouth pointer at the terminal cut, and primary settlement has no port frame).

Different routes to the same numbers:
  * the oriented frame is rebuilt from icosahedron coordinates in the registered vertex order;
  * receiver laws come from moving exact amplitudes in Q(sqrt 5) contact by contact;
  * the count of operators that commute with the closed-cell exchange and the route comes from joint spectral
    projectors (the two operations commute, so the count is the sum of squared joint multiplicities);
  * the rank of the map from the band of S to the ports of R under the collar exchange comes from stacked integer
    moments (2H)^j, which covers every exposure at once;
  * the largest total variation of collar-exchange.json is recomputed by a scaled Taylor series and squaring;
  * multiplicities of the levels of S with three held receivers come from an exact characteristic polynomial and
    its square-free decomposition, and the port maps that cycle three mouths from all 120 maps of the seam graph.
The last block compares every number with transport-test.json and collar-exchange.json. Writes second-method.json
beside this file.
"""
import ast
import gzip
import json
import os
import re
import struct
import sys
import zipfile
from fractions import Fraction
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
RER = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])

RELEASE = "20261203-electric-seams-v1"
SEED = {"level1": 2026120113, "level202": 2026120202}
LAW = RER / "model/candidate_laws/reciprocal_seam"
TILE = LAW / "openwave/row_12/submission_preparation/source/compact-cells.json.gz"
LEVEL1 = LAW / "runs/level1-seed2026120113.npz"
ROUTE = RER / "model/experiments/joined_seam/current_epoch_records.json"
COMPONENT = 4293383343
S_OWNER, R_OWNER, P_OWNER, Q_OWNER = 1431127786, 1431127787, 1431127797, 1431127789
FACE = (37, 39, 38, 77, 79, 78)
NAMES = ("x", "y", "z")
PAIRS = (("x", "y"), ("x", "z"), ("y", "z"))


# ---------------------------------------------------------------- arithmetic in Q(sqrt 5)
class Q5:
    """a + b sqrt 5 with rational a and b."""
    __slots__ = ("a", "b")

    def __init__(self, a=0, b=0):
        self.a, self.b = Fraction(a), Fraction(b)

    def __add__(self, other):
        other = lift(other)
        return Q5(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self):
        return Q5(-self.a, -self.b)

    def __sub__(self, other):
        return self + (-lift(other))

    def __mul__(self, other):
        other = lift(other)
        return Q5(self.a * other.a + 5 * self.b * other.b, self.a * other.b + self.b * other.a)

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = lift(other)
        norm = other.a * other.a - 5 * other.b * other.b
        return self * Q5(other.a / norm, -other.b / norm)

    def __eq__(self, other):
        other = lift(other)
        return self.a == other.a and self.b == other.b

    def __bool__(self):
        return bool(self.a) or bool(self.b)

    def sign(self):
        if self.a >= 0 and self.b >= 0:
            return int(bool(self))
        if self.a <= 0 and self.b <= 0:
            return -1
        larger = self.a * self.a > 5 * self.b * self.b
        return (1 if larger else -1) if self.a > 0 else (-1 if larger else 1)

    def __abs__(self):
        return -self if self.sign() < 0 else self

    def __float__(self):
        return float(self.a) + float(self.b) * 5 ** 0.5

    def text(self):
        if not self.b:
            return str(self.a)
        surd = ("" if abs(self.b) == 1 else f"{abs(self.b)}*") + "sqrt(5)"
        if not self.a:
            return ("-" if self.b < 0 else "") + surd
        return f"{self.a} {'-' if self.b < 0 else '+'} {surd}"


def lift(value):
    return value if isinstance(value, Q5) else Q5(value)


ROOT5 = Q5(0, 1)


def shown(value):
    return [value.text(), round(float(value), 6)]


def parsed(text):
    """An element of Q(sqrt 5) from the notation of transport-test.json, such as 'sqrt(5)/40 + 1/8'."""
    total = Q5(0)
    for sign, term in re.findall(r"([+-]?)([^+-]+)", text.replace(" ", "")):
        surd = re.fullmatch(r"(?:(\d+)\*)?sqrt\(5\)(?:/(\d+))?", term)
        plain = re.fullmatch(r"(\d+)(?:/(\d+))?", term)
        if surd:
            piece = Q5(0, Fraction(int(surd.group(1) or 1), int(surd.group(2) or 1)))
        elif plain:
            piece = Q5(Fraction(int(plain.group(1)), int(plain.group(2) or 1)))
        else:
            raise SystemExit(f"Unreadable number {text!r}")
        total = total - piece if sign == "-" else total + piece
    return total


def product(left, right):
    columns = list(zip(*right))
    return [[sum((a * b for a, b in zip(row, column) if a and b), 0) for column in columns] for row in left]


def combine(alpha, left, beta, right):
    return [[alpha * a + beta * b for a, b in zip(r1, r2)] for r1, r2 in zip(left, right)]


def identity(size):
    return [[int(i == j) for j in range(size)] for i in range(size)]


def same(left, right):
    return all(lift(a) == lift(b) for r1, r2 in zip(left, right) for a, b in zip(r1, r2))


def trace(matrix):
    return sum((matrix[i][i] for i in range(len(matrix))), 0)


def blocks(block):
    """diag(block, block)."""
    size = len(block)
    return [list(row) + [0] * size for row in block] + [[0] * size + list(row) for row in block]


def rank(rows):
    """Rank over Q(sqrt 5) by elimination."""
    pivots = []
    for row in rows:
        row = [lift(v) for v in row]
        for column, pivot in pivots:
            if row[column]:
                factor = row[column] / pivot[column]
                row = [v - factor * p for v, p in zip(row, pivot)]
        column = next((c for c, v in enumerate(row) if v), None)
        if column is not None:
            pivots.append((column, row))
    return len(pivots)


# ---------------------------------------------------------------- registered data
def digest(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def read_arrays(path, names):
    """Integer arrays of an .npz file as nested lists."""
    codes = {"|u1": "B", "<u2": "H", "<u4": "I", "<u8": "Q", "|i1": "b", "<i2": "h", "<i4": "i"}
    out = {}
    with zipfile.ZipFile(path) as archive:
        for name in names:
            raw = archive.read(name + ".npy")
            if raw[:6] != b"\x93NUMPY":
                raise SystemExit(f"{name} is no array file")
            start = 10 if raw[6] == 1 else 12              # format 1 stores the header length in two bytes
            length = int.from_bytes(raw[8:start], "little")
            header = ast.literal_eval(raw[start:start + length].decode("latin1"))
            if header["fortran_order"]:
                raise SystemExit(f"{name} is stored column by column")
            shape = header["shape"]
            count = 1
            for extent in shape:
                count *= extent
            flat = struct.unpack(f"<{count}{codes[header['descr']]}", raw[start + length:])
            out[name] = flat[0] if not shape else (list(flat) if len(shape) == 1 else
                                                   [list(flat[i * shape[1]:(i + 1) * shape[1]]) for i in range(shape[0])])
    return out


def registered_fixture():
    tile = json.loads(gzip.decompress(TILE.read_bytes()))
    case = [c for c in tile["cases"] if c["board"] == "l202" and c["formation"]["component_id"] == COMPONENT][0]
    position = {cell["offset"]: n for n, cell in enumerate(case["cells"])}
    joins = {}
    for i, a, j, b in case["gateways"]:
        joins[i, j] = (a, b)
        joins[j, i] = (b, a)

    def ports(first, second):
        return joins[position[first], position[second]]

    return [tuple(seam) for seam in tile["internal"]], ports, case["cells"][position[S_OWNER]]["mouths"]


# ---------------------------------------------------------------- the cell and its oriented frame
def oriented_frame(seams):
    """Port coordinates on the icosahedron (0, +-1, +-phi) and cyclic shifts, in the registered vertex order,
    under the first graph isomorphism in lexicographic order."""
    phi = Q5(Fraction(1, 2), Fraction(1, 2))
    vertices = []
    for a in (Q5(1), Q5(-1)):
        for b in (phi, -phi):
            vertices += [(Q5(0), a, b), (a, b, Q5(0)), (b, Q5(0), a)]
    near = [{w for w in range(12) if w != v and
             sum(((p - q) * (p - q) for p, q in zip(vertices[v], vertices[w])), Q5(0)) == 4} for v in range(12)]
    joined = [set() for _ in range(12)]
    for a, b in seams:
        joined[a].add(b)
        joined[b].add(a)
    image = []

    def extend():
        port = len(image)
        if port == 12:
            return True
        for vertex in range(12):
            if vertex not in image and all((earlier in joined[port]) == (image[earlier] in near[vertex])
                                           for earlier in range(port)):
                image.append(vertex)
                if extend():
                    return True
                image.pop()
        return False

    if not extend():
        raise SystemExit("The seam list is no icosahedron")
    return [[vertices[image[port]][k] for port in range(12)] for k in range(3)]


def port_maps(seams):
    """Every map of the twelve ports onto themselves that carries seams to seams."""
    joined = [set() for _ in range(12)]
    for a, b in seams:
        joined[a].add(b)
        joined[b].add(a)
    found, image = [], []

    def extend():
        port = len(image)
        if port == 12:
            found.append(tuple(image))
            return
        for target in range(12):
            if target not in image and all((earlier in joined[port]) == (image[earlier] in joined[target])
                                           for earlier in range(port)):
                image.append(target)
                extend()
                image.pop()

    extend()
    return found


def adjacency(seams, cells=1, gates=(), held=0):
    size = 12 * cells + held
    out = [[0] * size for _ in range(size)]
    for cell in range(cells):
        for a, b in seams:
            out[12 * cell + a][12 * cell + b] = out[12 * cell + b][12 * cell + a] = 1
    for a, b in gates:
        out[a][b] = out[b][a] = 1
    return out


def exchange(adjacent):
    """2H = 17 D - A."""
    return [[(17 * sum(row) if i == j else 0) - value for j, value in enumerate(row)] for i, row in enumerate(adjacent)]


# ---------------------------------------------------------------- transports on the pair S, R
def receiver_record(amplitudes, norm):
    weights = [a * a / norm for a in amplitudes]
    arrival = sum(weights, Q5(0))
    return arrival, ([w / arrival for w in weights] if arrival else None)


def distance(first, second):
    return sum((abs(a - b) for a, b in zip(first, second)), Q5(0)) / 2


def carry(frame, norm, contacts):
    """Move each band value prepared at S (sites 0..11) through a list of pi contacts; read R (sites 12..23)."""
    arrivals, laws, received = {}, {}, []
    for name, coordinates in zip(NAMES, frame):
        sites = list(coordinates) + [Q5(0)] * 12
        for a, b in contacts:
            sites[a], sites[b] = sites[b], sites[a]
        received.append(sites[12:])
        arrivals[name], laws[name] = receiver_record(sites[12:], norm)
    port = {a + b: distance(laws[a], laws[b]) for a, b in PAIRS if laws[a] is not None and laws[b] is not None}
    home = {a + b: abs(arrivals[a] - arrivals[b]) for a, b in PAIRS}
    exact = {"arrival": arrivals, "home": home, "port": port, "law": laws}
    return exact, {"load_one_at_R": {name: shown(v) for name, v in arrivals.items()},
                   "home_load_reader_total_variation": {pair: shown(v) for pair, v in home.items()},
                   "rank_band_of_S_to_ports_of_R": rank(list(zip(*received))),
                   "port_law_at_R_given_arrival": {name: None if law is None else [v.text() for v in law]
                                                   for name, law in laws.items()},
                   "port_reader_total_variation": {pair: shown(v) for pair, v in port.items()}}


def joint_multiplicities(seams, frame, norm, contacts):
    """Operators commuting with the closed-cell exchange of each cell and the route, by joint spectral projectors."""
    a = adjacency(seams)
    one = identity(12)
    a2 = product(a, a)
    minus5, plus1, square5 = combine(1, a, -5, one), combine(1, a, 1, one), combine(1, a2, -5, one)
    if any(v for row in product(product(minus5, plus1), square5) for v in row):
        raise SystemExit("The cell adjacency has levels other than 5, -1 and +-sqrt 5")
    lower = product(minus5, plus1)
    projector = {
        "5": combine(Fraction(1, 120), product(plus1, square5), 0, one),
        "-1": combine(Fraction(1, 24), product(minus5, square5), 0, one),
        "sqrt(5)": combine(Q5(1) / ((ROOT5 - 5) * (ROOT5 + 1) * (2 * ROOT5)), product(lower, combine(1, a, ROOT5, one)), 0, one),
        "-sqrt(5)": combine(Q5(1) / ((-ROOT5 - 5) * (-ROOT5 + 1) * (-2 * ROOT5)), product(lower, combine(1, a, -ROOT5, one)), 0, one),
    }
    level = {"5": Q5(5), "-1": Q5(-1), "sqrt(5)": ROOT5, "-sqrt(5)": -ROOT5}
    total = [[0] * 12 for _ in range(12)]
    sound = True
    for name, e in projector.items():
        sound &= same(product(e, e), e) and same(product(a, e), combine(level[name], e, 0, e))
        total = combine(1, total, 1, e)
    sound &= same(total, one)
    cell = {name: int(lift(trace(e)).a) for name, e in projector.items()}

    arrangement = list(range(24))
    for p, q in contacts:
        arrangement[p], arrangement[q] = arrangement[q], arrangement[p]
    word = [[int(arrangement[i] == j) for j in range(24)] for i in range(24)]
    closed = exchange(adjacency(seams, cells=2))
    commute = same(product(closed, word), product(word, closed)) and same(product(word, word), identity(24))
    joint, everything = {}, [[0] * 24 for _ in range(24)]
    for name, e in projector.items():
        for sign in (1, -1):
            half = combine(Fraction(1, 2), identity(24), Fraction(sign, 2), word)
            both = product(blocks(e), half)
            sound &= same(product(both, both), both)
            sound &= same(product(closed, both), combine(Q5(85) - level[name], both, 0, both))
            sound &= same(product(word, both), combine(sign, both, 0, both))
            joint[f"level {(Q5(85) - level[name]).text()} of 2H, route sign {sign:+d}"] = int(lift(trace(both)).a)
            everything = combine(1, everything, 1, both)
    sound &= same(everything, identity(24))

    values, band = [], [[0] * 24 for _ in range(24)]
    conserved = True
    for coordinates in frame:
        on_cell = [[p * q / norm for q in coordinates] for p in coordinates]
        both = blocks(on_cell)
        conserved &= same(product(both, closed), product(closed, both)) and same(product(both, word), product(word, both))
        values.append(both)
        band = combine(1, band, 1, both)
    orthogonal = all(same(product(values[i], values[j]), values[i] if i == j else [[0] * 24] * 24)
                     for i in range(3) for j in range(3))
    band_level = all(lift(sum(r * c for r, c in zip(row, coordinates))) == (Q5(85) - ROOT5) * c0
                     for coordinates in frame for row, c0 in zip(exchange(a), coordinates))
    if not (sound and commute):
        raise SystemExit("The joint spectral projectors of the exchange and the route failed their checks")
    return {"cell_multiplicities_of_adjacency_levels": cell,
            "one_closed_cell_commuting_operators": sum(m * m for m in cell.values()),
            "exchange_and_route_commute_and_route_is_an_involution": bool(commute),
            "spectral_projectors_verified": bool(sound),
            "joint_multiplicities": joint,
            "commuting_operators": sum(m * m for m in joint.values()),
            "value_projectors_on_S_and_R_commute_with_exchange_and_route": bool(conserved),
            "value_projectors_are_orthogonal_and_sum_to_the_band": bool(orthogonal and same(band, blocks(projector["sqrt(5)"]))),
            "band_level_of_2H": (Q5(85) - ROOT5).text(), "band_level_multiplicity": cell["sqrt(5)"],
            "every_band_value_has_that_level": bool(band_level)}


# ---------------------------------------------------------------- collar exchange alone
def moment_rank(twice_h, frame, source, receiver):
    """Rank of the stacked maps E_R (2H)^j V for j below the number of sites: the band directions of S that reach
    the ports of R at some exposure. Integer vectors for the rational and the sqrt 5 part of twice the frame."""
    size = len(twice_h)
    sparse = [[(j, v) for j, v in enumerate(row) if v] for row in twice_h]
    current = []
    for coordinates in frame:
        rational, surd = [0] * size, [0] * size
        for port, value in enumerate(coordinates):
            rational[12 * source + port], surd[12 * source + port] = int(2 * value.a), int(2 * value.b)
        current.append((rational, surd))
    rows = []
    for _ in range(size):
        rows += [[Q5(rational[12 * receiver + port], surd[12 * receiver + port]) for rational, surd in current]
                 for port in range(12)]
        current = [tuple([sum(v * part[j] for j, v in row) for row in sparse] for part in parts) for parts in current]
    return rank(rows)


def propagate(twice_h, exposure):
    """exp(-i H t) by a scaled Taylor series and repeated squaring, up to a common phase."""
    size = len(twice_h)
    centre = sum(twice_h[i][i] for i in range(size)) / (2 * size)
    h = [[value / 2 - (centre if i == j else 0) for j, value in enumerate(row)] for i, row in enumerate(twice_h)]
    bound = max(sum(abs(v) for v in row) for row in h) * exposure
    squarings = 0
    while bound / 2 ** squarings > 0.5:
        squarings += 1
    step = [[(row_index, -1j * exposure / 2 ** squarings * h[row_index][column]) for row_index in range(size)
             if h[row_index][column]] for column in range(size)]     # nonzero entries of each column of -iHt/2^s
    total = [[complex(i == j) for j in range(size)] for i in range(size)]
    term = [row[:] for row in total]
    for order in range(1, 21):
        term = [[sum(row[k] * v for k, v in column) / order for column in step] for row in term]
        total = [[a + b for a, b in zip(r1, r2)] for r1, r2 in zip(total, term)]
    for _ in range(squarings):
        columns = list(zip(*total))
        total = [[sum(a * b for a, b in zip(row, column)) for column in columns] for row in total]
    return total


def largest_variation(twice_h, frame, norm, source, receiver, exposure, pair):
    unitary = propagate(twice_h, exposure)
    scale = float(norm) ** 0.5
    laws, arrivals = {}, []
    for name, coordinates in zip(NAMES, frame):
        amplitudes = [sum(unitary[12 * receiver + port][12 * source + q] * float(coordinates[q]) / scale for q in range(12))
                      for port in range(12)]
        weights = [abs(v) ** 2 for v in amplitudes]
        arrivals.append(sum(weights))
        laws[name] = [w / arrivals[-1] for w in weights] if arrivals[-1] > 1e-9 else None
    first, second = laws[pair[0]], laws[pair[1]]
    return round(sum(abs(a - b) for a, b in zip(first, second)) / 2, 6), [round(v, 6) for v in arrivals]


# ---------------------------------------------------------------- levels of S with three held receivers
def characteristic_polynomial(matrix):
    """Coefficients, leading first, by the Faddeev-LeVerrier recursion on integers."""
    size = len(matrix)
    coefficients, carried = [1], identity(size)
    for order in range(1, size + 1):
        moved = product(matrix, carried)
        top = -trace(moved)
        if top % order:
            raise SystemExit("The recursion left the integers")
        coefficients.append(top // order)
        carried = [[value + (coefficients[-1] if i == j else 0) for j, value in enumerate(row)] for i, row in enumerate(moved)]
    return [Fraction(c) for c in coefficients]


def trimmed(poly):
    while len(poly) > 1 and not poly[0]:
        poly = poly[1:]
    return poly


def remainder(numerator, denominator, want_quotient=False):
    numerator, quotient = list(numerator), []
    while len(numerator) >= len(denominator):
        factor = numerator[0] / denominator[0]
        quotient.append(factor)
        numerator = [n - factor * d for n, d in zip(numerator, denominator + [Fraction(0)] * len(numerator))][1:]
    rest = trimmed(numerator) if numerator else [Fraction(0)]
    return (quotient or [Fraction(0)], rest) if want_quotient else rest


def common_divisor(first, second):
    while any(second):
        first, second = second, remainder(first, second)
    return [c / first[0] for c in first]


def derivative(poly):
    degree = len(poly) - 1
    return [c * (degree - k) for k, c in enumerate(poly[:-1])] or [Fraction(0)]


def difference(first, second):
    width = max(len(first), len(second))
    first, second = [Fraction(0)] * (width - len(first)) + first, [Fraction(0)] * (width - len(second)) + second
    return trimmed([a - b for a, b in zip(first, second)])


def square_free_factors(poly):
    """Yun's algorithm: monic factors a_1, a_2, ... with poly = prod a_m^m and every a_m square-free."""
    shared = common_divisor(poly, derivative(poly))
    reduced = remainder(poly, shared, True)[0]
    slope = remainder(derivative(poly), shared, True)[0]
    factors = []
    while len(reduced) > 1:
        rest = difference(slope, derivative(reduced))
        factor = common_divisor(reduced, rest) if any(rest) else [c / reduced[0] for c in reduced]
        factors.append(factor)
        reduced = remainder(reduced, factor, True)[0]
        slope = remainder(rest, factor, True)[0]
    return factors


def value_at(poly, point):
    out = point * 0
    for coefficient in poly:
        out = out * point + coefficient
    return out


def held_receiver_levels(seams, triple, reported):
    twice_h = exchange(adjacency(seams, gates=[(mouth, 12 + k) for k, mouth in enumerate(triple)], held=3))
    poly = characteristic_polynomial(twice_h)
    factors = square_free_factors(poly)
    multiplicity = []
    for level in reported:
        centre = Fraction(round(level * 10 ** 6), 10 ** 6)
        low, high = centre - Fraction(1, 10 ** 6), centre + Fraction(1, 10 ** 6)
        found = [m for m, factor in enumerate(factors, start=1)
                 if len(factor) > 1 and value_at(factor, low) * value_at(factor, high) < 0]
        multiplicity.append(found[0] if len(found) == 1 else None)
    return {"distinct_levels_of_the_15": sum(len(f) - 1 for f in factors),
            "square_free_factors_degree_and_multiplicity": sorted([len(f) - 1, m] for m, f in enumerate(factors, start=1) if len(f) > 1),
            "multiplicity_of_each_reported_band_derived_level": multiplicity,
            "closed_cell_band_level_is_an_exact_level": not value_at([Q5(c) for c in poly], Q5(85) - ROOT5)}


# ---------------------------------------------------------------- output
def close(first, second, tolerance=1e-9):
    return abs(first - second) <= tolerance


def written(result):
    text = json.dumps(result, indent=1)
    return re.sub(r"\[\n\s+([^\[\]{}]*?)\n\s+\]", lambda found: "[" + " ".join(found.group(1).split()) + "]", text) + "\n"


def main():
    seams, ports, mouths = registered_fixture()
    frame = oriented_frame(seams)
    norm = sum((v * v for v in frame[0]), Q5(0))
    cell = adjacency(seams)
    in_band = all(lift(sum(r * c for r, c in zip(row, coordinates))) == ROOT5 * c0
                  for coordinates in frame for row, c0 in zip(cell, coordinates))
    orthogonal = all(sum((p * q for p, q in zip(frame[i], frame[j])), Q5(0)) == (norm if i == j else 0)
                     for i in range(3) for j in range(3))
    if not (in_band and orthogonal):
        raise SystemExit("The rebuilt frame is no orthogonal basis of the band")

    record = json.loads(ROUTE.read_text())["gateway_clock_custody"]
    contacts = [tuple(c) for c in record["isolated_seam_dwell_order"]]
    pair_seams = {frozenset((12 * c + a, 12 * c + b)) for c in range(2) for a, b in seams} | {frozenset(record["gateway"])}
    arrangement = list(range(24))
    for a, b in contacts:
        arrangement[a], arrangement[b] = arrangement[b], arrangement[a]
    booked = ports(S_OWNER, R_OWNER)

    carried = {"one_contact_on_the_fixture_gateway": carry(frame, norm, [(booked[0], 12 + booked[1])]),
               "one_contact_first_of_the_route": carry(frame, norm, contacts[:1]),
               "whole_stock_route": carry(frame, norm, contacts)}
    result = {
        "release": RELEASE, "seed": SEED,
        "inputs": {"level202_tile_sha256": digest(TILE), "level1_arrays_sha256": digest(LEVEL1),
                   "current_epoch_records_sha256": digest(ROUTE)},
        "register": "twelve-port address of one load-one stock: a commissioned construction",
        "frame": {"squared_norm_of_each_coordinate": norm.text(), "in_the_band_and_orthogonal": bool(in_band and orthogonal),
                  "weight_at_the_mouths_of_S": {str(m): [(frame[k][m] * frame[k][m] / norm).text() for k in range(3)]
                                                for m in mouths}},
        "one_contact_on_the_fixture_gateway": {"gateway_seam_S_port_R_port": list(booked),
                                               **carried["one_contact_on_the_fixture_gateway"][1]},
        "one_contact_first_of_the_route": {"gateway_seam_S_port_R_port": [0, 0],
                                           **carried["one_contact_first_of_the_route"][1]},
        "whole_stock_route": {"contacts": len(contacts),
                              "every_contact_is_a_seam_of_the_joined_pair": all(frozenset(c) in pair_seams for c in contacts),
                              "word_is_the_exchange_of_corresponding_addresses":
                                  arrangement == list(range(12, 24)) + list(range(12)),
                              **carried["whole_stock_route"][1]},
        "closed_cell_exchange_and_route": joint_multiplicities(seams, frame, norm, contacts),
    }

    first = json.loads((HERE / "transport-test.json").read_text())
    second = json.loads((HERE / "collar-exchange.json").read_text())

    # collar exchange alone: the constructions of collar-exchange.json, rebuilt from the registered data
    arrays = read_arrays(LEVEL1, ("neighbors", "reverse", "mouths", "primary_rows"))
    face_gates = []
    for place, owner in enumerate(FACE):
        peer = FACE[(place + 1) % 6]
        slot = arrays["neighbors"][owner].index(peer)
        back = arrays["reverse"][owner][slot]
        face_gates.append((12 * place + arrays["mouths"][owner][slot], 12 * ((place + 1) % 6) + arrays["mouths"][peer][back]))
    s_r, s_p, s_q = ports(S_OWNER, R_OWNER), ports(S_OWNER, P_OWNER), ports(S_OWNER, Q_OWNER)
    builds = {
        "two_cells_S_R": (2, [(s_r[0], 12 + s_r[1])], 0, 1),
        "guide_P_S_R": (3, [(s_p[1], 12 + s_p[0]), (12 + s_r[0], 24 + s_r[1])], 1, 2),
        "S_with_three_full_peers": (4, [(s_p[1], 12 + s_p[0]), (12 + s_r[0], 24 + s_r[1]), (12 + s_q[0], 36 + s_q[1])], 1, 2),
        "level1_hexagon": (6, face_gates, 0, 1),
    }
    result["collar_exchange_alone"] = {}
    agree = {}
    for name, (cells, gates, source, receiver) in builds.items():
        twice_h = exchange(adjacency(seams, cells=cells, gates=gates))
        band = [[0] * (12 * cells) for _ in range(12 * cells)]
        for cell_index in range(cells):
            for i in range(12):
                for j in range(12):
                    band[12 * cell_index + i][12 * cell_index + j] = sum((c[i] * c[j] for c in frame), Q5(0)) / norm
        entry = {"gates": [list(g) for g in gates],
                 "band_projector_of_the_cells_commutes_with_the_generator": same(product(band, twice_h), product(twice_h, band)),
                 "band_directions_of_S_that_reach_R_at_some_exposure": moment_rank(twice_h, frame, source, receiver)}
        reported = second["collar_exchange_as_transport"][name]
        best = reported["largest_total_variation_between_arriving_values"]
        if best["total_variation"] > 0:
            entry["total_variation_at_the_reported_exposure"], entry["arrival_probability_xyz"] = largest_variation(
                twice_h, frame, norm, source, receiver, best["exposure"], best["values"])
            entry["exposure"], entry["values"] = best["exposure"], best["values"]
            agree[f"collar exchange, {name}: total variation and arrival"] = (
                close(entry["total_variation_at_the_reported_exposure"], best["total_variation"], 2e-6)
                and all(close(a, b, 2e-6) for a, b in zip(entry["arrival_probability_xyz"], best["arrival_probability_xyz"])))
        agree[f"collar exchange, {name}: gates, rank and band projector"] = (
            entry["gates"] == reported["gates"]
            and entry["band_directions_of_S_that_reach_R_at_some_exposure"] == reported["largest_rank_on_the_exposures"]
            and entry["band_projector_of_the_cells_commutes_with_the_generator"]
            == reported["band_projector_of_the_cells_commutes_with_the_generator"])
        result["collar_exchange_alone"][name] = entry

    result["levels_of_S_with_three_held_receivers"] = {}
    counted = {}
    for row in arrays["mouths"]:
        key = "-".join(map(str, sorted(row)))
        counted[key] = counted.get(key, 0) + 1
    maps = port_maps(seams)
    for key, reported in second["band_levels_by_mouth_triple"]["by_triple"].items():
        triple = tuple(int(v) for v in key.split("-"))
        entry = held_receiver_levels(seams, triple, reported["band_derived_levels_of_2H"])
        entry["level1_owners"] = counted[key]
        entry["port_maps_of_the_cell_that_cycle_the_mouths"] = sum(
            tuple(m[v] for v in triple) in ((triple[1], triple[2], triple[0]), (triple[2], triple[0], triple[1])) for m in maps)
        result["levels_of_S_with_three_held_receivers"][key] = entry
        found = entry["multiplicity_of_each_reported_band_derived_level"]
        entry["distinct_band_derived_levels"] = None if None in found else int(sum(Fraction(1, m) for m in found))
        lowest_is_closed_cell_level = reported["band_derived_levels_of_2H"][0] == round(float(Q5(85) - ROOT5), 6)
        agree[f"mouth triple {key}"] = (
            len(maps) == 120
            and entry["port_maps_of_the_cell_that_cycle_the_mouths"] == reported["rotations_of_the_cell_that_cycle_the_mouths"]
            and entry["level1_owners"] == reported["level1_owners"]
            and entry["distinct_levels_of_the_15"] == reported["distinct_levels_of_the_15"]
            and entry["square_free_factors_degree_and_multiplicity"] == reported["square_free_factors_degree_and_multiplicity"]
            and entry["distinct_band_derived_levels"] == reported["distinct_band_derived_levels"]
            and entry["closed_cell_band_level_is_an_exact_level"] == lowest_is_closed_cell_level == (not reported["regular"]))

    # comparison with transport-test.json, exact in Q(sqrt 5)
    for block, (exact, summary) in carried.items():
        theirs = first[block]
        agree[f"{block}: home-load reader"] = (
            all(exact["arrival"][n] == parsed(theirs["home_load_reader_probability_of_load_one_at_R"][n][0]) for n in NAMES)
            and all(v == parsed(theirs["home_load_reader_total_variation_between_values"][k][0])
                    for k, v in exact["home"].items()))
        laws = theirs["port_reader_law_at_R_given_arrival"]
        agree[f"{block}: port reader"] = (
            summary["rank_band_of_S_to_ports_of_R"] == theirs["rank_of_the_map_from_the_band_of_S_to_the_ports_of_R"]
            and set(exact["port"]) == set(theirs["port_reader_total_variation_between_arriving_values"])
            and all(v == parsed(theirs["port_reader_total_variation_between_arriving_values"][k][0])
                    for k, v in exact["port"].items())
            and all((exact["law"][n] is None) == (laws[n] is None) for n in NAMES)
            and all(mine == parsed(text) for n in NAMES if laws[n] is not None
                    for mine, text in zip(exact["law"][n], laws[n])))
    joint = result["closed_cell_exchange_and_route"]
    operators = first["commuting_operators"]
    agree["commuting operators of the closed-cell exchange and the route"] = (
        joint["commuting_operators"] == operators["closed_cell_exchange_of_each_cell_and_route"]["dimension_by_exact_integer_rank"]
        and joint["one_closed_cell_commuting_operators"] == operators["one_closed_cell"]["dimension_by_exact_integer_rank"]
        and joint["value_projectors_on_S_and_R_commute_with_exchange_and_route"]
        and all(operators["closed_cell_exchange_of_each_cell_and_route"]["value_projectors_on_S_and_R_commute_with_every_operation"].values()))
    agree["band level and its multiplicity"] = (
        joint["band_level_multiplicity"] == first["closed_cell_levels"]["band_level_multiplicity"]
        and joint["band_level_of_2H"] == first["closed_cell_levels"]["band_level_of_2H"])
    result["agrees_with_the_first_method"] = agree
    result["all_agree"] = all(agree.values())

    text = written(result)
    (HERE / "second-method.json").write_text(text)
    print(text, end="")
    if not result["all_agree"]:
        raise SystemExit("The two methods disagree")


if __name__ == "__main__":
    main()
