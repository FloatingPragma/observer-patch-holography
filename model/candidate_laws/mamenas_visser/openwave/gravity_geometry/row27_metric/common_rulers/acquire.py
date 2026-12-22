"""Acquire the native diamond word, two clock calibrations and terminal qutrit process tables."""

import argparse
from functools import lru_cache
import gzip
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
from scipy.spatial.transform import Rotation

HERE = Path(__file__).resolve().parent
RER = next(p for p in HERE.parents if (p / "Lean/lean-toolchain").is_file())
sys.path.insert(0, str(RER))
sys.path.insert(0, str(HERE.parents[1] / "native_signal"))
from apparatus import SEAMS, energy_lines, rotations  # noqa:E402
import formation  # noqa:E402
from model.candidate_laws.mamenas_visser import candidate as law  # noqa:E402

EXPECTED = "499979ba8f8dbacf6882fd120df9cf9f4c4d0c74e49041d98f37405a6a2a09d1"
ROUTES = {
    "A": ((0, 1), (0, 11)),
    "AB": ((0, 1), (1, 5), (0, 11), (5, 11)),
    "B": ((1, 5), (5, 11)),
    "BA": ((1, 5), (0, 1), (5, 11), (0, 11)),
}
PORTS = [0, 1, 5, 11]
PAIRS = [(0, 1), (0, 2), (1, 1), (1, 2)]
SOURCES = {
    "high": np.array([35, 13, 13, 11]) / 72,
    "low": np.array([29, 19, 19, 5]) / 72,
    **{f"p{i}": np.eye(4)[i] for i in range(4)},
}
EYE = np.eye(3)
PROBES = [
    *EYE.astype(complex),
    *[
        (EYE[i] + phase * EYE[j]) / np.sqrt(2)
        for phase in (1, 1j)
        for i, j in ((0, 1), (0, 2), (1, 2))
    ],
]
NWORD, NLITERAL, NTOMO, NCLICK = 2**36, 8192, 2**42, 2**16


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def real_imag(v):
    return np.stack((np.asarray(v).real, np.asarray(v).imag), axis=-1).tolist()


@lru_cache(None)
def lines(sector):
    if sector == 0:
        return energy_lines((0, 5))[1]
    v = Rotation.from_matrix(rotations(0, 5)[8, sector]).as_rotvec()
    e = v / np.linalg.norm(v)
    x = np.cross(e, np.eye(3)[np.argmin(abs(e))])
    x /= np.linalg.norm(x)
    lower = (x - 1j * np.cross(e, x)) / np.sqrt(2)
    return np.array([lower, e, lower.conj()])


def active_turn(edge, sector, kernel):
    if kernel == "still":
        return EYE
    if kernel == "aligned" and 11 in edge:
        edge = (0, 11)
    return rotations(*edge)[8, sector]


def preparation(label, release, sector, clock_stock):
    a, b = PAIRS[label]
    return np.array([lines(0)[a], lines(0)[1], lines(0)[b], clock_stock]), np.array(
        [0, release, 0, sector], dtype="u1"
    )


def enumerate_words(route, case, release, sector, kernel):
    psi, sectors = preparation(case, release, sector, lines(sector)[1])
    bank = [(1.0, psi)]
    for edge in ROUTES[route]:
        a, b = (PORTS.index(j) for j in edge)
        nexts = [None] * (len(bank) * 2)
        for k, (weight, stock) in enumerate(bank):
            p = (
                0.5
                if sectors[a] != sectors[b]
                else min(0.5, max(0.0, (1 - abs(np.vdot(stock[a], stock[b])) ** 2) / 2))
            )
            if p < 2e-13:
                p = 0.0
            changed = stock.copy()
            for i in (a, b):
                changed[i] = active_turn(edge, sectors[i], kernel) @ stock[i]
            nexts[k] = (weight * (1 - p), stock)
            nexts[k + len(bank)] = (weight * p, changed)
        bank = nexts
    return np.array([x[0] for x in bank])


def literal(rng, n, route, source, release, sector, kernel, probe=None):
    case = rng.choice(4, n, p=SOURCES[source])
    stocks = np.array(
        [
            preparation(
                i, release, sector, lines(sector)[1] if probe is None else PROBES[probe]
            )[0]
            for i in range(4)
        ]
    )
    state = stocks[case].reshape(4 * n, 3)
    sectors = np.tile(np.array([0, release, 0, sector], dtype=np.uint8), n)
    offsets = 4 * np.arange(n)
    words = np.zeros(n, dtype=np.uint8)
    for j, edge in enumerate(ROUTES[route]):
        a, b = (offsets + PORTS.index(i) for i in edge)
        p = formation.one_shot(state, sectors, a, b)
        marks = rng.random(n) < p
        words |= marks.astype(np.uint8) << j
        if kernel != "still":
            p1, p2 = (0, 11) if kernel == "aligned" and 11 in edge else edge
            formation.apply_turn(
                state, sectors, p1, p2, a, b, 8 * marks.astype(np.uint8)
            )
    width = 2 ** len(ROUTES[route])
    if probe is not None:
        delivered = state[offsets + 3]
        yes = rng.random(n) < abs(delivered @ PROBES[probe].conj()) ** 2
        return (
            np.bincount(2 * words + yes.astype(np.uint8), minlength=2 * width)
            .reshape(width, 2)
            .tolist()
        )
    return np.bincount(words, minlength=width).tolist()


def normalize(v):
    p = np.asarray(v, dtype=float)
    p = np.maximum(p, 0)
    return p / p.sum()


def measured_rotation_banks(rng):
    table = {}
    for station in ("east", "west"):
        for side in (0, 5):
            for species in (0, 1):
                turn = active_turn((side, 11), species, "native")
                counts = []
                for x in range(3):
                    row = []
                    for y in range(3):
                        bins = []
                        for arm in (EYE, turn):
                            s = np.clip(arm[y, x], -1, 1)
                            bins.extend(
                                [
                                    ((1 - s) / 2) ** 2 / 2,
                                    (1 - s * s) / 4,
                                    ((1 + s) / 2) ** 2 / 2,
                                ]
                            )
                        row.append(rng.multinomial(NTOMO, normalize(bins)).tolist())
                    counts.append(row)
                table[f"{station}-{side}-{species}"] = counts
    return table


def outcomes(route, kernel, p, j):
    out = np.zeros((len(p), 2, 9))
    # Every probed D stock is in the second triplet. Its incoming peers remain in the first.
    # Consequently the public word probabilities apply to every tomography input.
    for w, pr in enumerate(p):
        u = EYE
        for bit, edge in enumerate(ROUTES[route]):
            if 11 in edge and (w >> bit) & 1:
                u = active_turn(edge, 1, kernel) @ u
        yes = abs(np.asarray(PROBES).conj() @ (u @ PROBES[j])) ** 2
        yes = np.clip(yes, 0, 1)
        out[w, 0] = pr * (1 - yes)
        out[w, 1] = pr * yes
    return out


def produce():
    if sha(HERE / "DESIGN.md") != EXPECTED:
        raise ValueError("Changed diamond protocol")
    edges = set(tuple(sorted(e)) for e in SEAMS)
    assert (1, 11) not in edges and all(
        edge in edges for row in ROUTES.values() for edge in row
    )
    common = {
        v
        for v in range(12)
        if tuple(sorted((v, 0))) in edges and tuple(sorted((v, 5))) in edges
    }
    assert common == {1, 11}
    rw, rl, rt, rc = [
        np.random.default_rng(i) for i in (27141003, 91381647, 54331019, 19370503)
    ]
    tables = {}
    exact = {}
    for route in sorted(ROUTES):
        for kernel in ("aligned", "native", "still"):
            for species in (0, 1):
                for release in (0, 1):
                    pure = np.array(
                        [
                            enumerate_words(route, k, release, species, kernel)
                            for k in range(4)
                        ]
                    )
                    for src in sorted(SOURCES):
                        key = f"{route}-{kernel}-{species}-{release}-{src}"
                        p = normalize(SOURCES[src] @ pure)
                        exact[key] = p
                        tables[key] = {
                            "grouped": rw.multinomial(NWORD, p).tolist(),
                            "direct": literal(
                                rl, NLITERAL, route, src, release, species, kernel
                            ),
                        }
    spin = measured_rotation_banks(rt)
    settings = [(route, "native", "p1", 1) for route in sorted(ROUTES)]
    settings += [("AB", "native", src, 0) for src in ("high", "low")]
    settings += [
        (route, kernel, "p1", 1)
        for route in ("AB", "BA")
        for kernel in ("aligned", "still")
    ]
    tomo = {}
    for route, kernel, src, release in sorted(settings):
        group = f"{route}-{kernel}-{src}-{release}"
        p = exact[f"{route}-{kernel}-1-{release}-{src}"]
        rows = []
        for j in range(9):
            distribution = outcomes(route, kernel, p, j)
            cols = []
            for detector in range(9):
                counts = rt.multinomial(
                    NTOMO, normalize(distribution[:, :, detector].ravel())
                )
                cols.append(counts.reshape(len(p), 2).tolist())
            rows.append(cols)
        tomo[group] = rows
    literal_tests = {}
    for route in ("AB", "BA"):
        for j in range(3):
            literal_tests[f"{route}-{j}"] = literal(
                rc, NCLICK, route, "p1", 1, 1, "native", probe=j
            )
    geometry = {
        "seams": [list(e) for e in sorted(edges)],
        "ports": PORTS,
        "vectors": np.asarray(law.port_vectors()).tolist(),
        "rotations": {
            f"{a}-{b}-{s}": rotations(a, b)[8, s].tolist()
            for a, b in sorted(set(e for x in ROUTES.values() for e in x) | {(0, 5)})
            for s in (0, 1)
        },
        "lines": [real_imag(lines(i)) for i in (0, 1)],
        "design_sha256": EXPECTED,
        "native_formation_sha256": sha(Path(formation.__file__)),
        "candidate_sha256": sha(Path(law.__file__)),
    }
    return {
        "geometry": geometry,
        "routes": ROUTES,
        "words": tables,
        "spin": spin,
        "tomography": tomo,
        "literal_tomography": literal_tests,
        "word_starts": NWORD,
        "direct_starts": NLITERAL,
        "tomography_starts": NTOMO,
        "direct_tomography_starts": NCLICK,
    }


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    data = (
        json.dumps(
            produce(), sort_keys=True, separators=(",", ":"), allow_nan=False
        ).encode()
        + b"\n"
    )
    path = HERE / "records.json.gz"
    if a.write:
        path.write_bytes(gzip.compress(data, mtime=0))
    elif gzip.decompress(path.read_bytes()) != data:
        raise ValueError("Native counts changed")
    print(path.name, hashlib.sha256(data).hexdigest())
