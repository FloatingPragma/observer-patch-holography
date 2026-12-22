"""Compare two incident native services in both orders on held native sharp-sector ports."""

import json
from itertools import combinations
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv
from model.experiments.mamenas_visser_formation import reader

HERE = Path(__file__).resolve().parent
RAW = HERE / "held_cells.json"
N = 2**22
CAP = 32768
R = float(np.sqrt(np.log(2 * CAP / .01) / (2 * N)))


def extract(folder):
    samples = []
    for level in (12, 13):
        address = 20 * 4**level - 1
        samples.append({"level": level, "cell": address,
                        "internal": reader.row(folder, level, address, "internal", 9).hex(),
                        "internal2": reader.row(folder, level, address, "internal2", 7).hex()})
    return samples


def settings(cells):
    for row in cells:
        first, second = (bytes.fromhex(row[k]) for k in ("internal", "internal2"))
        sectors = int.from_bytes(first[:2], "little")
        for cut, signs in enumerate([first[2:6], second[:4]]):
            bits = int.from_bytes(signs, "little")
            for p in range(12):
                s = (sectors >> p) & 1
                b = slice(3*s, 3*s+3)
                edges = [(i, (bits >> i) & 1) for i, edge in enumerate(mv.LABELLING) if p in edge]
                for (i, left), (j, right) in combinations(edges, 2):
                    gates = [mv.seam_kraus(mv.LABELLING[k], np.sqrt(2.0)*fire)[s][b, b]
                             for k, fire in ((i, left), (j, right))]
                    yield [row["level"], cut, p, s, i, j, left, right], gates


def table(a, b, frame, rng):
    # The enrolled basis and terminal analyzer share the same measured physical rays.
    la, lb = (frame @ u @ frame.conj().T for u in (a, b))
    output = frame.conj().T @ lb @ la @ frame
    raw = []
    for probabilities in (abs(output)**2).T:
        prob = np.maximum(probabilities.round(12), 0)
        if abs(prob.sum() - 1) > 1e-10:
            raise ArithmeticError("Native one-port analyzer incomplete")
        raw.append(rng.multinomial(N, prob / prob.sum()).tolist())
    return raw


def study(frames):
    held = json.loads(RAW.read_bytes())
    rngs = [np.random.default_rng(seed) for seed in (624941, 624947)]
    rows = []
    peaks, cell_summaries = [], {}
    for index, gates in settings(held):
        level, _, port, _, _, _, lx, rx = index
        samples = []
        for f, rng in zip(frames, rngs, strict=True):
            a, b = gates
            samples.append([table(a, b, f[port], rng), table(b, a, f[port], rng)])
        d = (np.array(samples)[:, 0] - np.array(samples)[:, 1]) / N
        margin = np.where(d[0]*d[1] > 0, np.minimum(abs(d[0]), abs(d[1])), 0.)
        i, j = np.unravel_index(np.argmax(margin), margin.shape)
        matched = bool(margin[i, j] > 2*R)
        summary = cell_summaries.setdefault(str(level), {"pairs": 0, "both_booked": 0, "resolved": 0})
        summary["pairs"] += 1
        summary["both_booked"] += int(lx * rx)
        summary["resolved"] += int(matched)
        rows.append({"setting": index, "station_order_input_output": samples, "resolved": matched})
        peaks.append((margin[i, j], [int(i), int(j)], index, d[:, i, j].tolist()))
    _, read, src, delta = max(peaks)
    total = len(rows) * 2 * 2 * 3 * 3
    if total > CAP:
        raise ValueError("Held single-port allowance exceeded")
    return {"sources": held, "station_seeds": [624941, 624947], "source_starts_per_input_and_order": N,
            "probability_radius_simultaneous_99pct": R, "frequencies": total,
            "setting_order": ["level", "cut", "port", "sector", "edge1", "edge2", "fired1", "fired2"],
            "peak_input_output": read, "peak_setting": src, "peak_signed_forward_minus_back": delta,
            "by_level": cell_summaries, "readings": rows}

