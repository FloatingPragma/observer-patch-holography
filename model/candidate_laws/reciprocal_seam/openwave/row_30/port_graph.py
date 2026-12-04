"""Reconstruct neutral propagation on the physical Level 1 sphere using one frequency-dependent scalar per owner."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from math import ceil, log, sqrt
from pathlib import Path
from urllib.request import urlopen

import numpy as np
from scipy.linalg import lu_factor, lu_solve
from scipy.sparse import block_diag, coo_matrix, csr_matrix
from scipy.sparse.linalg import expm_multiply

from ...engine import native_inputs
from ..receipts import matches
from .cell_spectrum import polynomials
from .port_transfer import RELEASE, generator, port_board


OUT = Path(__file__).with_name("port-graph.json")
RUNS = OUT.parents[2] / "runs"
SPHERE_MANIFEST = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
OBJECTS = {"neighbors.u32": "neighbors", "reverse.u8": "reverse", "ports.u8": "mouths",
           "rows.u8": "primary_rows"}
CELL_SIZE = 12
COUNT_EDGES = (40.57, 40.62, 41.53, 42.37, 46.25, 50.71, 51.27, 52.43)


def sphere_records(live=False):
    register = json.loads((RUNS / "manifest.json").read_bytes())
    run, = (r for r in register["runs"] if r["level"] == 1 and r["seed"] == 2026120113)
    path = RUNS / run["archive"]
    if register["release"] != RELEASE or sha256(path.read_bytes()).hexdigest() != run["archive_sha256"]:
        raise ValueError("Unexpected complete sphere archive")
    with np.load(path, allow_pickle=False) as archive:
        arrays = {key: archive[key] for key in OBJECTS.values()}
    if live:
        base = f"https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/{RELEASE}/observations/level1/"
        with urlopen(base + "manifest.json", timeout=45) as src:
            raw = src.read()
        if sha256(raw).hexdigest() != SPHERE_MANIFEST:
            raise ValueError("Unexpected public sphere manifest")
        files = json.loads(raw)["files"]
        for name, key in OBJECTS.items():
            with urlopen(base + "material/" + name, timeout=45) as src:
                body = src.read()
            if (sha256(body).hexdigest() != files["level1/material/" + name]["sha256"]
                    or body != arrays[key].tobytes()):
                raise ValueError("Public object differs from the native sphere " + name)
    return arrays, run["archive_sha256"]


def sphere_gateways(arrays, enroll_only):
    graph, reverse, mouths, rows = (arrays[k] for k in ("neighbors", "reverse", "mouths", "primary_rows"))
    enrolled, _ = native_inputs(graph, reverse, rows)
    gates = []
    for i, owner_mouths in enumerate(mouths):
        if len(set(owner_mouths)) != 3 or max(owner_mouths) >= CELL_SIZE:
            raise ValueError("A sphere owner repeats a mouth or admits an unknown one")
        for s, neighbor in enumerate(graph[i]):
            j = int(neighbor)
            if i < j and (not enroll_only or (s, j) in enrolled[i]):
                t = reverse[i, s]
                gates.append((i, int(owner_mouths[s]), j, int(mouths[j, t])))
    return gates


def local_factor(schur):
    """Generic symmetric d-mouth Schur block, d<=3, as diagonal plus b*v*v.T."""
    d = len(schur)
    v = np.ones(d, dtype=schur.dtype)
    if d == 3:
        s01, s02, s12 = schur[0, 1], schur[0, 2], schur[1, 2]
        if min(abs(s01), abs(s02), abs(s12)) == 0:
            raise ValueError("This resolvent setting needs a different local pivot")
        strength = s01 * s02 / s12
        v[1:] = [s12 / s02, s12 / s01]
    elif d == 2:
        strength = schur[0, 1]
    elif d == 1:
        strength = 1.
    else:
        raise ValueError("The acquired board must have one to three enrolled mouths per owner")
    if strength == 0:
        raise ValueError("Singular local scalar pivot")
    diagonal = np.diag(schur) - strength * v**2
    if not np.allclose(schur, np.diag(diagonal) + strength * np.outer(v, v), atol=1e-11):
        raise ValueError("Local response cannot be compressed with the chosen pivot")
    return diagonal, strength, v


class SphereResolvent:
    """Eliminate internal ports, then the two ends of each gateway, at one specified energy."""

    def __init__(self, size, internal, gates, energy):
        mouths_by_owner = [[] for _ in range(size)]
        for i, p, j, q in gates:
            mouths_by_owner[i].append(p)
            mouths_by_owner[j].append(q)
        mouths_by_owner = [sorted(mouths) for mouths in mouths_by_owner]
        mouth_ports, interior_ports = [], []
        incident_cells, weights, strengths, diagonals = [], [], [], []
        inverses, couplings = [], []
        self.negative_interior = 0
        self.negative_pairs = 0
        real = np.isrealobj(energy)
        local = generator(CELL_SIZE, internal).toarray()
        for i, mouths in enumerate(mouths_by_owner):
            interior = sorted(set(range(CELL_SIZE)) - set(mouths))
            interior_ports.extend(CELL_SIZE * i + p for p in interior)
            mouth_ports.extend(CELL_SIZE * i + p for p in mouths)
            # Opening one intercell bond adds the same contrast and half-swap cost as an internal one.
            h = local - energy * np.eye(CELL_SIZE)
            h[mouths, mouths] += 8.5
            u = h[np.ix_(interior, interior)]
            link = h[np.ix_(interior, mouths)]
            u_inverse = np.linalg.inv(u)
            schur = h[np.ix_(mouths, mouths)] - link.T @ u_inverse @ link
            diagonal, b, v = local_factor(schur)
            diagonals.extend(diagonal)
            strengths.append(b)
            weights.extend(v)
            incident_cells.extend([i] * len(mouths))
            inverses.append(csr_matrix(u_inverse))
            couplings.append(csr_matrix(link))
            if real:
                self.negative_interior += count_negative(u)
        self.mouth = np.array(mouth_ports)
        self.inside = np.array(interior_ports)
        self.interior_inverse = block_diag(inverses, format="csr")
        self.coupling = block_diag(couplings, format="csr")
        ids = {p: k for k, p in enumerate(mouth_ports)}
        left = np.array([ids[CELL_SIZE*i+p] for i, p, _, _ in gates])
        right = np.array([ids[CELL_SIZE*j+q] for _, _, j, q in gates])
        diagonal = np.array(diagonals)
        a, b = diagonal[left], diagonal[right]
        det = a*b - .25
        if np.min(abs(det)) < 1e-12:
            raise ValueError("The isolated gateway inverse is singular")
        self.pair_inverse = coo_matrix((np.r_[b/det, a/det, .5/det, .5/det],
                                        (np.r_[left, right, left, right], np.r_[left, right, right, left])),
                                       shape=(len(ids), len(ids))).tocsr()
        self.vertices = csr_matrix((weights, (np.arange(len(ids)), incident_cells)), shape=(len(ids), size))
        self.scalar = np.diag(1 / np.array(strengths)) + (self.vertices.T @ self.pair_inverse @ self.vertices).toarray()
        self.factor = lu_factor(self.scalar)
        if real:
            self.negative_pairs = sum(count_negative(np.array([[x, -.5], [-.5, y]])) for x, y in zip(a,b, strict=True))
            # Two ways of eliminating the extended block [[D-P,V],[V.T,-1/b]].
            self.count_below = (self.negative_interior + self.negative_pairs + count_negative(-self.scalar)
                                - np.count_nonzero(np.array(strengths) > 0))

    def solve(self, rhs):
        inside_drive = self.interior_inverse @ rhs[self.inside]
        pair_drive = self.pair_inverse @ (rhs[self.mouth] - self.coupling.T @ inside_drive)
        scalar = lu_solve(self.factor, self.vertices.T @ pair_drive)
        mouth_value = pair_drive - self.pair_inverse @ (self.vertices @ scalar)
        result = np.empty(rhs.shape, dtype=np.result_type(rhs, self.scalar))
        result[self.mouth] = mouth_value
        result[self.inside] = inside_drive - self.interior_inverse @ (self.coupling @ mouth_value)
        return result


def count_negative(matrix):
    eigenvalues = np.linalg.eigvalsh(matrix)
    if np.min(abs(eigenvalues)) < 1e-10:
        raise ValueError("A spectral-count endpoint is at a local or global pole")
    return int(np.count_nonzero(eigenvalues < 0))


def physical_generator(size, internal, gates):
    edges = [(CELL_SIZE*i+p, CELL_SIZE*i+q) for i in range(size) for p,q in internal]
    edges += [(CELL_SIZE*i+p, CELL_SIZE*j+q) for i,p,j,q in gates]
    return generator(CELL_SIZE*size, edges)


def congruent_spectrum(size, gates):
    """All native energy predictions when the three mouths at each owner are congruent."""
    adjacency = np.zeros((size, size))
    for i, _, j, _ in gates:
        adjacency[i, j] = adjacency[j, i] = 1
    if not np.all(adjacency.sum(axis=1) == 3):
        raise ValueError("The congruent polynomial requires a closed trivalent support")
    p, q, flat = polynomials()
    numerator, denominator = (np.array(poly.all_coeffs(), dtype=float) for poly in (p, q))
    lines = []
    for mu in np.linalg.eigvalsh(adjacency):
        lines.extend(np.roots(np.polyadd(numerator, mu * denominator)))
    for factor, multiplicity in flat.factor_list()[1]:
        roots = np.roots(np.array(factor.all_coeffs(), dtype=float))
        lines.extend(np.repeat(roots, size // 2 * multiplicity))
    if len(lines) != 12 * size or max(abs(np.imag(lines))) > 1e-8:
        raise ValueError("Incomplete real congruent-mouth spectrum")
    return np.sort((85 + np.real(lines)) / 2)


def held_read(size, internal, gates, physical, trials, shots, rng):
    source = np.zeros((size * CELL_SIZE, len(trials)))
    for column, (i, p, _, _) in enumerate(trials):
        source[CELL_SIZE * i + p, column] = 1
    t, n = 2., 256
    delta = t / n
    system = SphereResolvent(size, internal, gates, 47 + 2j/delta)
    forecast = source.astype(complex)
    for _ in range(n):
        forecast = (-4j/delta) * system.solve(forecast) - forecast
    # Gershgorin on degree five or six gives ||H-47I|| <= 7. A single Cayley
    # eigenphase differs from delta*E by at most |delta*E|^3/12.
    prob_error = 2 * t**3 * 7**3 / (12 * n**2)
    native = expm_multiply(-1j*t*physical, source)
    radius = sqrt(log(2 * 2 * len(trials) / .01) / (2 * shots)) + 2**-33
    reads = []
    for column, (owner, mouth, peer, port) in enumerate(trials):
        group = slice(CELL_SIZE * peer, CELL_SIZE * (peer + 1))
        expected = float(np.sum(abs(forecast[group, column])**2))
        actual = float(np.sum(abs(native[group, column])**2))
        residual = np.exp(-1j * 47 * t) * forecast[:, column] - native[:, column]
        if abs(expected - actual) > prob_error or np.linalg.norm(residual) > prob_error / 2:
            raise ValueError("The owner forecast misses the free native arrival")
        threshold = round(actual * 2**32)
        clicks = int(np.count_nonzero(rng.integers(2**32, size=shots, dtype=np.int64) < threshold))
        if abs(clicks / shots - expected) > radius + prob_error:
            raise ValueError("Held cell counts miss the scalar transfer")
        reads.append({"source_owner_port": [owner, mouth], "target_owner_and_entry_port": [peer, port],
                      "elapsed_exchange_exposure": t, "cayley_steps": n, "issued": shots, "arrived": clicks,
                      "scalar_forecast_probability": float(f"{expected:.6g}"),
                      "direct_port_probability": float(f"{actual:.6g}"),
                      "forecast_error_upper": ceil(prob_error*1e9)/1e9,
                      "simultaneous_99_sampling_radius": ceil(radius*1e9)/1e9})
    return reads


def report():
    arrays, digest = sphere_records()
    internal = port_board().internal_edges
    size = len(arrays["mouths"])
    listed = {tuple(sorted(pair)) for pair in internal}
    shape_counts = Counter(sum(tuple(sorted((p, q))) in listed for k, p in enumerate(row) for q in row[k+1:])
                           for row in arrays["mouths"])
    admitted = sphere_gateways(arrays, True)
    geometric = sphere_gateways(arrays, False)
    # First admitted and first abstaining pair in owner address order.
    # Their physical sources and peer load meters stay fixed on both wirings.
    order = lambda g: (g[0], g[2])
    trials = [min(admitted, key=order), min(set(geometric) - set(admitted), key=order)]
    rng = np.random.default_rng(300801)
    modes = []
    for name, gates in (("archived_enrollment", admitted), ("rebook_all_geometric_gateways", geometric)):
        h = physical_generator(size, internal, gates)
        degrees = np.zeros(size, dtype=int)
        for i, _, j, _ in gates:
            degrees[[i,j]] += 1
        # Endpoints lie inside several different material bands and away from any elimination poles.
        counts = []
        for energy in COUNT_EDGES:
            reduction = SphereResolvent(size, internal, gates, energy)
            counts.append([energy, int(reduction.count_below)])
        modes.append({"wiring": name,
                      "active_gateway_count": len(gates),
                      "owners_by_active_degree": {str(k): int(n) for k,n in sorted(Counter(degrees).items())},
                      "states_below_exchange_energy": counts,
                      "held_loads": held_read(size, internal, gates, h, trials, 1 << 19, rng)})
    homogeneous = congruent_spectrum(size, geometric)
    return {"run": "level1", "release": RELEASE, "public_manifest_sha256": SPHERE_MANIFEST,
            "local_complete_archive_sha256": digest, "owner_count": size, "port_count": size*CELL_SIZE,
            "owners_by_internal_edges_between_their_three_physical_mouths": {str(k):n for k,n in sorted(shape_counts.items())},
            "rebooked_congruent_mouth_control_counts":
                [[e, int(np.count_nonzero(homogeneous < e))] for e in COUNT_EDGES],
            "records": modes}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    cli.add_argument("--verify-archive", action="store_true")
    args = cli.parse_args()
    if args.verify_archive:
        sphere_records(live=True)
        print("Matched the complete sphere geometry, mouths and primary records to its public manifest.")
    elif args.verify:
        if not matches(OUT, report()):
            raise SystemExit("Different complete-sphere port results")
        print("Verified the sphere spectral counts and both held free-time arrivals.")
    else:
        print(json.dumps(report(), indent=2))
