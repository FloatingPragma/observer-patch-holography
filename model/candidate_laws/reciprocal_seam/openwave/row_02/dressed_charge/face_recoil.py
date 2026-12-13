"""Two strict Level 202 sources, an enrolled mutual contact and a bounded field replay."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
import json
from math import log, sqrt
from pathlib import Path
import sys

import numpy as np

from ....electric import ElectricField, repair_terms, swap_term
from . import frame_camera as cam

A = (1597173462, 1597173463)
B = (1597173417, 1597173422)
CONTACT = (A[0], B[0])
READERS = (A, B, CONTACT)
SHOTS = 2**22


def hexagon(nodes, i, j):
    """Trace the positive boundary from one directed seam through six corners."""
    first = i, j
    result = []
    for _ in range(6):
        result.append(i)
        r, p = nodes[i], nodes[j]
        s = r[4].index(j)
        t, w = r[5][s], r[6][s]
        mirror = (w & 240) | (w & 3) << 2 | (w >> 2 & 3)
        back = p[4][t], p[5][t], p[6][t], p[7][t], p[8][t]
        if w >> 4 == 3 or back != (i, s, mirror, r[7][s], -r[8][s]):
            raise ValueError("Unenrolled or nonreciprocal boundary")
        i, j = j, p[4][(t+1) % 3]
    if (i, j) != first or len(set(result)) != 6:
        raise ValueError("Incomplete native hexagon")
    return tuple(result)


def survey(nodes):
    faces = tuple(hexagon(nodes, a, b) for i, j in (A, B) for a, b in ((i, j), (j, i)))
    for (a, b), rank, word, flux in ((A, 10, 24, -3), (B, 20, 24, -3), (CONTACT, 29, 5, 0)):
        r = nodes[a]
        s = r[4].index(b)
        if (r[7][s], r[6][s], r[8][s]) != (rank, word, flux):
            raise ValueError("Wrong service on the active contact")
    for a, b in (A, B):
        if (nodes[a][8][5:7] != [0, -3] or nodes[b][8][5:7] != [-3, 0]
                or any(cam.end_load(nodes[i]) != 1 for i in (a, b))):
            raise ValueError("Missing sharp source")
        for i, j in ((a, b), (b, a)):
            row = nodes[i]
            birth = row[7][row[4].index(j)]
            for rank, s in cam.contacts(row):
                if rank > birth and (row[6][s] >> 4, row[6][s] & 3, row[8][s]) != (0, 1, 0):
                    raise ValueError("Changed source after the strict service")
    return faces


def checks():
    """All sixteen strict outcomes. Compare the next ordinary contact with exchange."""
    terms = repair_terms(0, 6, 0)
    if {(u.collar, u.left) for u in terms} != set(product(((0, -2), (1, -2)), (4, 5))):
        raise ValueError("Missing collar or placement")
    weights = Counter()
    control = {}
    for u, v in product(terms, repeat=2):
        bits = []
        for term in (u, v):
            flag = int(term.left == 5)
            if ((term.left, term.right, term.flux) != (4+flag, 5-flag, -3*flag)
                    or F(term.amplitude) != F(1-2*flag, 2)):
                raise ValueError("Wrong strict output or phase")
            bits.append(flag)
        key = tuple(bits)
        weights[key] += F(u.amplitude * v.amplitude)**2
        quiet, = repair_terms(u.left, v.left)
        if ((quiet.left, quiet.right) != (u.left, v.left) or quiet.flux or quiet.collar
                or quiet.amplitude != 1):
            raise ValueError("Unexpected primary impulse")
        control[key] = swap_term(u.left, v.left).flux
    if len(weights) != 4 or set(weights.values()) != {F(1, 4)}:
        raise ValueError("Missing sharp alternatives")
    return control


def geometry(faces):
    """Orient the three outputs as read at the first owner of each pair."""
    seams = list(READERS)
    columns = []
    for face in faces:
        col = {}
        for i, j in zip(face, face[1:]+face[:1]):
            e = (j, i) if (j, i) in seams else (i, j)
            if e not in seams:
                seams.append(e)
            col[e] = 1 if e == (i, j) else -1
        columns.append(col)
    c = np.array([[col.get(e, 0) for col in columns] for e in seams], dtype=int)
    if c.shape != (19, 4) or np.any(np.sort(c[:3], axis=1) != [-1, 0, 0, 1]):
        raise ValueError("The four complete faces do not cover the detector")
    return tuple(seams), c


def bounds():
    # 18 differences, six independent settings, four herald counts per setting.
    radius = sqrt(4*18*sqrt(3)*log(36/.009)/SHOTS)
    if radius >= 1/54 or log(24)-SHOTS/4 >= log(.001):
        raise ArithmeticError("Insufficient sampling budget")
    return dict(trials_per_setting=8*SHOTS, per_branch=SHOTS, radius=radius)


def predictions(faces):
    seams, c = geometry(faces)
    # Complete rows, including all their columns. No exterior data in either product.
    l = c[:3] @ c.T
    square = l @ l.T
    np.testing.assert_array_equal(l[:, :3], [[2, 0, -1], [0, 2, 1], [-1, 1, 2]])
    np.testing.assert_array_equal(square, [[14, 1, -7], [1, 14, 7], [-7, 7, 14]])
    out = {}
    for (a, b), swap in checks().items():
        kick = np.array([-3*a, -3*b, 0])
        field = ElectricField(seams, dict(zip(READERS, map(int, kick))), faces=faces)
        first = 9*kick-l[:, :3]@kick
        second = 81*kick-27*(l[:, :3]@kick)+square@kick
        for expected, den in ((first, 9), (second, 81)):
            field.step()
            if [field.read(*e)*den for e in READERS] != expected.tolist():
                raise ArithmeticError("The exact field step disagrees with the transfer")
        out[f"{a}{b}"] = dict(contrast9=first.tolist(), contrast81=second.tolist(),
                               ordinary_current=0, exchange_current=swap)
    return dict(faces=faces, means=out, forecast=bounds())


def boundary_control(faces):
    """Matched B-only injection. Compare the four-face chart and an added neighbour."""
    links = [e for face in faces for e in zip(face, face[1:]+face[:1])]
    field = ElectricField(links, {B: -3}, faces=faces)
    values = []
    for _ in range(3):
        field.step()
        values.append(field.read(*A))
    return tuple(values)


def replay(folder):
    nodes = cam.camera(folder, "face")
    faces = survey(nodes)
    extra = hexagon(nodes, 1597173419, 1597173416)
    records = [boundary_control(faces), boundary_control(faces+(extra,))]
    if any(v != (0, F(-1, 27), F(-k, 243)) for v, k in zip(records, (31, 32))):
        raise ArithmeticError("Wrong boundary comparison")
    return dict(predictions(faces), extra_face=extra, boundary=[[str(x) for x in v] for v in records])


if __name__ == "__main__":
    print(json.dumps(replay(Path(sys.argv[1])), indent=2))
