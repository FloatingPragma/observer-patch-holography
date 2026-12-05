"""Charge content of the spinor-type components and of the radial band (float diagnostic).

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/spin_and_exchange/isotypic.py

For each joint record space (weak block x A) under the declared recharting on the code together with the port map on
A, project onto the isotypic components of 2, 2', 4', 6 and give the spectrum of the registered code charge -e
projector (WEAK_DOWN, CHARGE_THIRDS = -3) compressed to that component. Also the radial band
sum_p |p><p| x (I - Q_p) built from the registered port projector Q_p = (I + w_p.sigma)/2, and the planted geometric
version with v_p and the planted type-2 lift. Float arithmetic, rounded to 12 digits. Writes isotypic.json beside
this file.
"""
import hashlib
import json
import os
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))
import lifts as L  # noqa: E402
from model.executable_model.carrier import CELL_SEAMS, cell  # noqa: E402

RELEASE = "20261203-electric-seams-v1"
INPUTS = ["model/candidate_laws/reciprocal_seam/coupled/gauge/atomic-rechart.json",
          "model/candidate_laws/reciprocal_seam/coupled/make_tables.py",
          "model/experiments/joined_seam/current_epoch.py",
          "model/executable_model/carrier.py"]
PAULI = np.array([np.array(m, dtype=complex) for m in L.PAULI])


def npm(m):
    return np.array(m.evalf(), dtype=complex)


def main():
    v, w, rot, lifts = L.lifts()
    faces = cell().faces()
    G = []
    for e in lifts:
        uw = npm(e["weak"])
        planted = npm(e["weak"].applyfunc(L.galois))
        G.append((e["map"], uw, planted, npm(e["colour"])))
    chi = {
        "2'": [np.trace(uw).real for _, uw, _, _ in G],
        "2": [np.trace(pl).real for _, _, pl, _ in G],
        "3": [np.trace(c).real for *_, c in G],
    }
    chi["3'"] = [x * x - 1 for x in chi["2'"]]
    chi["4'"] = [a * b - a for a, b in zip(chi["2"], chi["3"])]
    chi["6"] = [a * b for a, b in zip(chi["2"], chi["3'"])]
    dims = {"2": 2, "2'": 2, "4'": 4, "6": 6}

    def perm_ports(g):
        m = np.zeros((12, 12)); m[list(g), range(12)] = 1; return m

    seams = sorted(CELL_SEAMS)
    sidx = {s: i for i, s in enumerate(seams)}

    def perm_signed(g):
        m = np.zeros((30, 30))
        for j, (a, b) in enumerate(seams):
            x, y = g[a], g[b]
            m[sidx[tuple(sorted((x, y)))], j] = 1 if x < y else -1
        return m
    fidx = {f: i for i, f in enumerate(faces)}

    def perm_faces(g):
        m = np.zeros((20, 20))
        for j, f in enumerate(faces):
            t = tuple(g[p] for p in f)
            inv = sum(x > y for i, x in enumerate(t) for y in t[i + 1:])
            m[fidx[tuple(sorted(t))], j] = (-1) ** inv
        return m
    directed = [(a, b) for a, b in seams] + [(b, a) for a, b in seams]
    didx = {d: i for i, d in enumerate(directed)}

    def perm_directed(g):
        m = np.zeros((60, 60))
        for j, (a, b) in enumerate(directed):
            m[didx[(g[a], g[b])], j] = 1
        return m

    down = np.diag([0.0, 1.0])
    out = {"release": RELEASE, "release_data_read": False, "seed": None,
           "inputs_sha256": {p: hashlib.sha256((ROOT / p).read_bytes()).hexdigest() for p in INPUTS}}
    for name, rep in (("port address", perm_ports), ("signed seams", perm_signed), ("oriented faces", perm_faces),
                      ("directed collars", perm_directed)):
        D = [np.kron(uw, rep(g)) for g, uw, _, _ in G]
        n = D[0].shape[0]
        charge = np.kron(down, np.eye(n // 2))
        comp = {}
        for irrep, d in dims.items():
            E = d / 120 * sum(c * M for c, M in zip(chi[irrep], D))
            assert np.allclose(E @ E, E, atol=1e-9)
            rank = int(round(np.trace(E).real))
            if rank == 0:
                continue
            vals, vecs = np.linalg.eigh(E)
            basis = vecs[:, vals > 0.5]
            spec = np.linalg.eigvalsh(basis.conj().T @ charge @ basis)
            comp[irrep] = {"dimension": rank, "charge_minus_e_probability_min": round(float(spec.min()), 12) + 0.0,
                           "charge_minus_e_probability_max": round(float(spec.max()), 12) + 0.0,
                           "mean": round(float(spec.mean()), 12) + 0.0}
        out["weak levels x " + name] = comp

    # radial bands
    def radial(frame, lift_index):
        fr = np.array(frame.evalf(), dtype=float)
        fr /= np.linalg.norm(fr, axis=0)
        bands = {}
        for label, sgn in (("lower along the port frame", -1), ("upper along the port frame", +1)):
            R = sum(np.kron((np.eye(2) + sgn * np.einsum('i,ijk->jk', fr[:, p], PAULI)) / 2,
                            np.outer(np.eye(12)[p], np.eye(12)[p])) for p in range(12))
            D = [np.kron(el[lift_index], perm_ports(el[0])) for el in G]
            assert all(np.allclose(M @ R, R @ M, atol=1e-10) for M in D)
            charge = np.kron(down, np.eye(12))
            comp = {}
            for irrep, d in dims.items():
                E = d / 120 * sum(c * M for c, M in zip(chi[irrep], D)) @ R
                rank = int(round(np.trace(E).real))
                if rank == 0:
                    continue
                vals, vecs = np.linalg.eigh((E + E.conj().T) / 2)
                basis = vecs[:, vals > 0.5]
                spec = np.linalg.eigvalsh(basis.conj().T @ charge @ basis)
                comp[irrep] = {"dimension": rank, "charge_minus_e_probability_min": round(float(spec.min()), 12) + 0.0,
                               "charge_minus_e_probability_max": round(float(spec.max()), 12) + 0.0}
            ray = [float((1 + sgn * (-fr[2, p])) / 2) for p in range(12)]
            bands[label] = {"components": comp, "registered_charge_minus_e_probability_on_single_rays_min_max":
                            [round(min(ray), 12), round(max(ray), 12)]}
        return bands
    out["radial band, registered weak lift and conjugate frame w_p (Q_p of H_p)"] = radial(w, 1)
    out["radial band, planted type-2 lift and geometric frame v_p"] = radial(v, 2)
    (HERE / "isotypic.json").write_text(json.dumps(out, indent=1) + "\n")
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
