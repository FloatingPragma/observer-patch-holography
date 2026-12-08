"""Certify the static electric work of identified source contrasts for every exterior completion."""

import argparse
from collections import deque
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve


HERE = Path(__file__).resolve().parent
SCALE = 10**8
RADII = (4, 8, 16, 32)


class Book:
    def __init__(self, folder, replay):
        raw = (folder / "manifest.json").read_bytes()
        self.digest = sha256(raw).hexdigest()
        data = json.loads(raw)
        assert (
            self.digest == replay["manifest_sha256"]
            and data["release"] == replay["release"]
        )
        self.rows = {}
        for name, width, dtype in (
            ("rows.u8", 48, "u1"),
            ("neighbors.u32", 3, "<u4"),
            ("reverse.u8", 3, "u1"),
            ("core-mask.u8", 1, "u1"),
            ("electric.i8", 8, "i1"),
        ):
            self.rows[name] = np.memmap(
                folder / "material" / name,
                mode="r",
                dtype=dtype,
                shape=(data["owners"], width),
            )
        self.n = data["owners"]

    def survey(self, anchors, radius):
        distance = dict.fromkeys(anchors, 0)
        boundary = set()
        edges = set()
        queue = deque(anchors)
        while queue:
            u = queue.popleft()
            if distance[u] == radius or not self.rows["core-mask.u8"][u, 0]:
                boundary.add(u)
                continue
            for s, peer in enumerate(self.rows["neighbors.u32"][u]):
                if self.rows["rows.u8"][u, 4 + s] >> 4 == 3:
                    continue
                v = int(peer)
                if v >= self.n:
                    boundary.add(u)
                    continue
                t = self.rows["reverse.u8"][u, s]
                assert (
                    self.rows["neighbors.u32"][v, t] == u
                    and self.rows["reverse.u8"][v, t] == s
                )
                assert self.rows["rows.u8"][v, 4 + t] >> 4 != 3
                f, g = (
                    int(self.rows["electric.i8"][x, y]) for x, y in ((u, s), (v, t))
                )
                assert f != -128 and f == -g
                edges.add(tuple(sorted((u, v))))
                if v not in distance:
                    distance[v] = distance[u] + 1
                    queue.append(v)
        return sorted(distance), sorted(edges), boundary


def bracket(book, charge, radius):
    # Enroll all reference and source stations even when the contrast sums to zero locally.
    sites, bonds, boundary = book.survey(list(charge), radius)
    index = {u: i for i, u in enumerate(sites)}
    matrix_edges = [(index[a], index[b]) for a, b in bonds]
    columns = np.asarray(matrix_edges).ravel()
    rows = np.repeat(np.arange(len(bonds)), 2)
    entries = np.tile([1, -1], len(bonds))
    incidence = coo_matrix(
        (entries, (rows, columns)), shape=(len(bonds), len(sites))
    ).tocsc()
    laplacian = (incidence.T @ incidence).tocsc()
    q = [charge.get(u, 0) for u in sites]
    assert sum(q) == 0

    def solve(ground):
        mask = np.array([u not in ground for u in sites])
        x = np.zeros(len(sites))
        x[mask] = spsolve(laplacian[mask][:, mask], np.array(q)[mask])
        return x

    # Any potential with a constant boundary extends unchanged to every unseen edge.
    voltage = np.rint(SCALE * solve(boundary or {sites[0]})).astype(np.int64).tolist()
    power = sum((voltage[a] - voltage[b]) ** 2 for a, b in matrix_edges)
    drive = sum(a * b for a, b in zip(voltage, q, strict=True))
    lower = Fraction(drive**2, power) if power else Fraction(0)

    # Construct an exactly conservative trial flow. Correct all rounding deficits on one tree.
    flux = np.rint(SCALE * (incidence @ solve({sites[0]}))).astype(np.int64).tolist()
    adjacency = [[] for _ in sites]
    residual = [SCALE * x for x in q]
    for j, (a, b) in enumerate(matrix_edges):
        adjacency[a].append((b, j, 1))
        adjacency[b].append((a, j, -1))
        residual[a] -= flux[j]
        residual[b] += flux[j]
    parent = {0: None}
    order = [0]
    for u in order:
        for v, j, sign in adjacency[u]:
            if v not in parent:
                parent[v] = (u, j, -sign)
                order.append(v)
    assert len(order) == len(sites)
    for v in reversed(order[1:]):
        u, j, sign = parent[v]
        flux[j] += sign * residual[v]
        residual[u] += residual[v]
    assert residual[0] == 0
    realized = [0] * len(sites)
    for (a, b), current in zip(matrix_edges, flux, strict=True):
        realized[a] += current
        realized[b] -= current
    assert realized == [SCALE * v for v in q]
    upper = Fraction(sum(v * v for v in flux), SCALE**2)
    assert lower <= upper
    # Round the interval outwards only for printing; keep both exact rational endpoints.
    return {
        "radius": radius,
        "reporting_stations_and_frontier": len(sites),
        "enrolled_bonds": len(bonds),
        "frontier": len(boundary),
        "normalized_energy_bounds": list(map(str, (lower / 18, upper / 18))),
        "survey_sha256": sha256(
            json.dumps([bonds, sorted(boundary)]).encode()
        ).hexdigest(),
    }


def run(folder):
    replay = json.loads((HERE / "readings.json").read_bytes())
    book = Book(folder, replay)
    cases = {}
    for c in replay["cases"]:
        a, b = c["source"]["row"], c["peer"]["row"]
        q = c["transferThirds"]
        cases[c["label"]] = {a: -q, b: q}
    cases["shared-weak-interchange"] = {52: -3, 40: 3}
    # These two same-material aperture choices are counterfactual electric contrast standards.
    for ref in (251, 23):
        for role, sites in (
            ("lower", (40, 228, 248)),
            ("upper", (52, 20, 200)),
            ("whole", (40, 228, 248, 52, 20, 200)),
        ):
            charges = {s: int(book.rows["electric.i8"][s, 6]) for s in sites}
            assert sum(charges.values()) == {"lower": -1, "upper": 2, "whole": 1}[role]
            charges[ref] = -sum(charges.values())
            cases[f"compensated-{role}-return-{ref}"] = charges

    out = {}
    for name, q in cases.items():
        surveys = [bracket(book, q, r) for r in RADII]
        out[name] = {"contrast_thirds": q, "surveys": surveys}

    def energy(name):
        return list(map(Fraction, out[name]["surveys"][-1]["normalized_energy_bounds"]))

    charged = [
        c["label"]
        for c in replay["cases"]
        if c["label"].startswith("weak-") and c["transferThirds"]
    ]
    ranked = sorted(charged, key=lambda n: energy(n)[0])
    for low, high in zip(ranked, ranked[1:]):
        assert energy(low)[1] < energy(high)[0]
    return {
        "manifest_sha256": book.digest,
        "radii": RADII,
        "unit": "sum squared charge-third flux divided by 18",
        "charging_contrasts": out,
        "ascending_charged_displacements": ranked,
        "largest_to_smallest_electric_ratio_bounds": list(
            map(
                str,
                (
                    energy(ranked[-1])[0] / energy(ranked[0])[1],
                    energy(ranked[-1])[1] / energy(ranked[0])[0],
                ),
            )
        ),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("archive", type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    data = json.dumps(run(args.archive), indent=2) + "\n"
    receipt = HERE / "static-field.json"
    if args.write:
        receipt.write_text(data)
    else:
        assert receipt.read_text() == data
    report = json.loads(data)
    for case, v in report["charging_contrasts"].items():
        print(
            case,
            [
                round(float(Fraction(x)), 7)
                for x in v["surveys"][-1]["normalized_energy_bounds"]
            ],
        )
    print(
        "Largest/smallest:",
        [
            float(Fraction(x))
            for x in report["largest_to_smallest_electric_ratio_bounds"]
        ],
    )
