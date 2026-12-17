"""Compute the signed detector tables from the cell geometry, the port pulses and the registered chart words.

    python -m model.candidate_laws.reciprocal_seam_v5.base.make_tables --out FOLDER

``test_tables.py`` compares the result with the stored tables.
"""

import argparse
import json
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path

import numpy as np

from .archive import TABLES, digest
from .cell import PAULI, oriented_cell_frames, port_projectors, probe_blades

ANGLE = np.pi / 6
LAYOUT = ("frame", "product", "inverse", "length", "permutation", "code", "pair")


def choose_frame(group, mouths, pointer):
    """The rotation that brings the pointed mouth to port zero, if the three mouths single one out."""
    by_key = {}
    for g in group:
        if g[pointer] == 0:
            by_key.setdefault(tuple(sorted(g[p] for p in mouths)), []).append(g)
    lowest = by_key[min(by_key)]
    return lowest[0] if len(lowest) == 1 else None


def build():
    """Frames, chart group, pulse counts, port maps, code probabilities and pair correlations."""
    real, other = (np.array(x.evalf(), dtype=float).T for x in oriented_cell_frames())
    real /= np.linalg.norm(real, axis=1)[:, None]
    other /= np.linalg.norm(other, axis=1)[:, None]
    projectors = []
    for v, w in zip(real, other, strict=True):
        colour, weak = port_projectors(v, w)
        p, q = np.zeros((2, 5, 5), complex)
        p[:3, :3], q[3:, 3:] = colour, weak
        projectors.append((p, q))

    def pulse(port, t):
        p, q = projectors[port]
        return np.eye(5) + np.expm1(1j * t) * p + np.expm1(-1j * t) * q

    h = np.array([p - q for p, q in projectors])
    if np.linalg.matrix_rank(h.reshape(12, 25)) != 12:
        raise ValueError("Port generators lost rank")
    opposite = [int(np.argmin(np.linalg.norm(real + v, axis=1))) for v in real]
    turn = [pulse(opposite[p], -2 * np.pi / 5) @ pulse(p, 2 * np.pi / 5) for p in range(12)]
    rows = json.loads((TABLES / "atomic-rechart.json").read_bytes())[
        "port_maps_and_native_word_witnesses"
    ]
    proper = [tuple(x["map"]) for x in rows]
    inverse = [tuple(m.index(p) for p in range(12)) for m in proper]
    result = {
        "product": np.array(
            [[proper.index(tuple(i[p] for p in j)) for j in proper] for i in proper], dtype="u1"
        ),
        "inverse": np.array([proper.index(i) for i in inverse], dtype="u1"),
        "frame": np.full((12,) * 4, 255, dtype="u1"),
    }
    for mouths in combinations(range(12), 3):
        for p in mouths:
            g = choose_frame(proper, mouths, p)
            if g is not None:
                result["frame"][(*mouths, p)] = proper.index(g)
    charts, sizes, maps, errors = [], [], [], []
    for row, back in zip(rows, inverse, strict=True):
        word = min(row["vertex_generator_words"], key=lambda w: (len(w), w))
        u = np.eye(5, dtype=complex)
        for p in word:
            u = turn[p] @ u
        for v, m in ((u, tuple(row["map"])), (u.conj().T, back)):
            charts.append(v)
            sizes.append(len(word))
            maps.append(m)
            errors.append(float(np.max(abs(v @ h @ v.conj().T - h[list(m)]))))
    if max(errors) > 1e-10:
        raise ValueError("A pulse word does not implement its chart")
    result["length"] = np.array(sizes, dtype="u1")
    result["permutation"] = np.array(maps, dtype="u1")
    # Every arm uses the same held reference, finite signed response and both physical orders.
    trials = [[]] + [[(p, s)] for p in range(12) for s in (1, -1)]
    trials += [[(a, 1), (b, 1)] for a, b in permutations(range(12), 2)]
    analyzer = np.array([np.array(b.evalf(), dtype=complex) for _, b in probe_blades()])
    currents = []
    for trial in trials:
        u = np.eye(5, dtype=complex)
        for port, sign in trial:
            u = pulse(port, ANGLE * sign) @ u
        currents.append(u)
    currents = np.array(currents)

    def code(mats):
        # Effect (I + |iB><I|/5 + |I><iB|/5)/2 on normalized vectorized U.
        identity = np.trace(mats, axis1=1, axis2=2) / 5
        blades = -1j * np.einsum("bij,kji->kb", analyzer, mats) / 5
        return 0.5 + (identity[:, None].conj() * blades).real

    def pair(mats):
        # On a newly formed weak pair the detector product expectation equals -R_ij.
        w = mats[:, 3:, 3:]
        back = w.conj().transpose(0, 2, 1)
        return -np.einsum("aij,kjl,blm,kmi->kab", PAULI, w, PAULI, back).real / 2

    for name, read in (("code", code), ("pair", pair)):
        arms = []
        for chart in charts:
            outward = currents @ chart
            returned = chart.conj().T @ outward
            arms.append(np.stack((read(outward), read(returned)), axis=-1))
        result[name] = np.array(arms)
    if not (
        result["code"].min() >= -1e-12
        and result["code"].max() <= 1 + 1e-12
        and abs(result["pair"]).max() < 1 + 1e-12
    ):
        raise ValueError("Invalid detector probabilities or pair correlations")
    # Reversal test, normalized probabilities and nontrivial signed slopes.
    ident = 2 * proper.index(tuple(range(12)))
    held = result["code"][ident, :, :, 1]
    signed = held[1:25:2] - held[2:25:2]
    if np.linalg.matrix_rank(signed) != 12 or not np.allclose(result["code"][:, 0, :, 1], 0.5):
        raise ValueError("Held-code response lost rank or the idle return changed")
    ordered = {tuple(t): held[k] for k, t in enumerate(trials) if len(t) == 2}
    gaps = [
        np.linalg.norm(ordered[(a, 1), (b, 1)] - ordered[(b, 1), (a, 1)])
        for a, b in combinations(range(12), 2)
    ]
    if max(gaps) <= 0.01:
        raise ValueError("Missing predicted ordering response")
    report = {
        "chart_action_order": [list(m) for m in maps],
        "pulse_count_per_chart": [2 * k for k in sizes],
        "receipt_source_sha256": digest(TABLES / "atomic-rechart.json"),
        "trials": [[list(step) for step in t] for t in trials],
        "analyzers": [n for n, _ in probe_blades()],
        "positive_held_code_response_rank": int(np.linalg.matrix_rank(signed)),
        "order_controls": len(gaps),
        "maximum_absolute_chart_covariance_error": max(errors[::2]),
    }
    return result, report


def encode(arrays):
    """The stored byte layout."""
    kinds = {"code": "<f8", "pair": "<f8"}
    return b"RSCPv2\0\0" + b"".join(
        arrays[name].astype(kinds.get(name, "u1")).tobytes() for name in LAYOUT
    )


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    arrays, report = build()
    data = encode(arrays)
    args.out.mkdir(parents=True, exist_ok=True)
    (args.out / "tables.bin").write_bytes(data)
    report["tables_sha256"] = sha256(data).hexdigest()
    (args.out / "table-contract.json").write_text(json.dumps(report, indent=2) + "\n")
    print("Compiled 120 signed chart words and 157 finite detector trials.")


if __name__ == "__main__":
    main()
