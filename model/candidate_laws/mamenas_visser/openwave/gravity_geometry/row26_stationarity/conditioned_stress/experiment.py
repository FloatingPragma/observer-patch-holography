"""Read signed native action on retained, conditioned ordinary and pair-source stocks."""

import argparse
import gzip
import hashlib
import json
from math import asin, atan2, log, sqrt
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
REFERENCE = HERE.parent.parent / "row19_overlap/equilibrium_charge"
sys.path.insert(0, str(HERE.parent / "ordinary_equilibrium"))
from surface import EDGES, MATCH, VECTORS, candidate
from sector_words import SPINS

# Reconstruct the named source and attach fresh independent readout stocks to
# the enrolled twelve-tag word. One nominated left endpoint for each ordered seam.
SAMPLES = 2**35
CAL = 2**25
FAMILY_LOG = log(2 * 2**15 / 0.005)


def sharp(edge, sector):
    gamma, delta = candidate.cell_seam_terms(edge)
    sl = slice(3 * sector, 3 * sector + 3)
    h = (1j * sqrt(2) * gamma + 2 * delta)[sl, sl]
    eig, basis = np.linalg.eigh(h)
    turn = candidate.seam_unitary((gamma, delta), sqrt(2))[sl, sl]
    # Independently check the phase against the actual ordinary native turn.
    overlaps = np.diag(basis.conj().T @ turn @ basis)
    assert np.max(abs(abs(overlaps) - 1)) < 1e-13
    assert abs(eig[1]) < 1e-13 and abs(eig[2] + eig[0]) < 1e-13
    # The source uses the exact angular stock from the conditioned ranging instrument.
    axis = np.argmin(abs(VECTORS[edge[0]]))
    angular = 2 * np.eye(3) / 9
    angular[axis, axis] += 1 / 3
    line = np.diag(basis.conj().T @ angular @ basis).real
    assert abs(line[0] - line[2]) < 1e-13
    return line, overlaps


def native_activation(i, j, rel):
    blocks = []
    for port, sector in [(i, 0), (j, rel)]:
        vec = np.eye(6)[3 * sector + np.argmin(abs(VECTORS[port]))]
        blocks.append(2 * candidate.SECTORS[sector] / 9 + np.outer(vec, vec) / 3)
    a, b = blocks
    aa, bb, ab = [
        (1 - candidate.probability(u, v)) / 2 for u, v in [(a, a), (b, b), (a, b)]
    ]
    return (1 - aa * bb) * ab


def calibrate(rng, overlaps):
    # Phase between zero and each circular line, after one registered turn.
    # Ordered +/- references set the phase sign; both quadratures are recorded.
    bins = []
    for s in (0, 2):
        z = overlaps[s] * overlaps[1].conjugate()
        bins.append([int(rng.binomial(CAL, (1 + q) / 2)) for q in (z.real, z.imag)])
    return bins


def normalized(bins):
    bounds = []
    for n, m in bins:
        x, y = 2 * n / CAL - 1, 2 * m / CAL - 1
        center = atan2(y, x)
        radius = asin(sqrt(4 * FAMILY_LOG / CAL) / np.hypot(x, y))
        bounds.append([center - radius, center + radius])
    assert bounds[0][1] < 0 < bounds[1][0]
    # Charge-conjugate signed generator levels are symmetric about zero.
    low = max(-bounds[0][1], bounds[1][0])
    high = min(-bounds[0][0], bounds[1][1])
    assert low <= high
    return low, high


def acquire():
    raw_bytes = (REFERENCE / "records.json.gz").read_bytes()
    raw = json.loads(gzip.decompress(raw_bytes))
    cell = json.loads((HERE.parent / "conditioned_equilibrium/cell.json").read_text())
    assert np.array_equal(cell["edges"], EDGES) and np.array_equal(
        cell["matched"], MATCH
    )
    word = np.arange(4096)
    gate = raw["panels"][0]["ordinary"]
    ordinary_starts = sum(gate)
    pair_score = (SPINS[:, EDGES[MATCH, 0]] * SPINS[:, EDGES[MATCH, 1]]).mean(axis=1)
    rho = np.dot(gate, pair_score) / ordinary_starts
    rho_error = sqrt(2 * FAMILY_LOG / ordinary_starts)
    J = np.arctanh([rho - rho_error, rho + rho_error])
    selected = [
        p
        for p in raw["panels"]
        if p["source"] in ("ordinary", "fixed_volume", "fair_sign")
        and abs(p["a"]) in (0, 1 / 32, 1 / 64)
    ]
    tables, results = [], []
    for seed in (260791, 260793):
        rng = np.random.default_rng(seed)
        standards, line_probs, activation, scales = [], [], [], []
        for edge in EDGES:
            i, j = edge
            activation.append([native_activation(i, j, rel) for rel in range(2)])
            lines, banks, ranges = [], [], []
            for sector in range(2):
                line, overlaps = sharp(tuple(edge), sector)
                bank = calibrate(rng, overlaps)
                lines.append(line)
                banks.append(bank)
                ranges.append(normalized(bank))
            standards.append(banks)
            scales.append(ranges)
            line_probs.append(lines)
        # Hold out a fresh two-turn reading on edge 0 in both sectors. It
        # uses the same supplied clock and frozen one-turn calibration.
        two_turn_controls = []
        for sector in (0, 1):
            _, overlaps = sharp(tuple(EDGES[0]), sector)
            counts = calibrate(rng, overlaps**2)
            observed = normalized(counts)
            lo, hi = scales[0][sector]
            assert observed[1] >= 2 * lo and observed[0] <= 2 * hi
            two_turn_controls.append(
                {
                    "counts": counts,
                    "observed": list(observed),
                    "predicted": [2 * lo, 2 * hi],
                }
            )
        measured, panels = [], []
        for arm in selected:
            counts = np.array(arm["retained"])
            n = int(counts.sum())
            M = counts @ pair_score / n
            err = sqrt(2 * FAMILY_LOG / n)
            action, radius = 0.0, 0.0
            rows = []
            for index, (i, j) in enumerate(EDGES):
                categories = 2 * ((word >> i) & 1) + ((word >> j) & 1)
                tag = np.bincount(categories, weights=counts, minlength=4) / n
                # One independent repeated-stock per read; the signs that open
                # the booking are obtained on sacrificial copies of these tags.
                prob = []
                for cls, weight in enumerate(tag):
                    sector, other = divmod(cls, 2)
                    q = activation[index][sector ^ other]
                    prob.extend(weight * np.r_[1 - q, q * line_probs[index][sector]])
                read = rng.multinomial(SAMPLES, prob).reshape(4, 4)
                assert read.sum() == SAMPLES
                rows.append(read.tolist())
                for sector in (0, 1):
                    lo, hi = scales[index][sector]
                    left = read[2 * sector : 2 * sector + 2]
                    diff = (int(left[:, 3].sum()) - int(left[:, 1].sum())) / SAMPLES
                    center = (hi + lo) / 2
                    action += center * diff / len(EDGES)
                    radius += (
                        abs(diff) * (hi - lo) / 2 + hi * sqrt(2 * FAMILY_LOG / SAMPLES)
                    ) / len(EDGES)
            measured.append((action, radius, M, err))
            panels.append({"name": arm["source"], "a": arm["a"], "counts": rows})
        ref, ref_err, ordinary_m, ordinary_err = measured[0]
        contrasts = []
        for p, (value, er, m, me) in zip(panels[1:], measured[1:], strict=True):
            dm = m - ordinary_m
            delta = [dm - me - ordinary_err, dm + me + ordinary_err]
            candidates = [-6 * j * d for j in J for d in delta]
            k = [min(candidates), max(candidates)]
            act = [value - ref - er - ref_err, value - ref + er + ref_err]
            assert act[0] <= 0 <= act[1]
            assert (k[0] <= 0 <= k[1]) == (p["name"] == "fair_sign")
            contrasts.append(
                {
                    "source": p["name"],
                    "a": p["a"],
                    "word_modular_nats": k,
                    "signed_action_radians_per_offer": act,
                }
            )
        tables.append(
            {
                "seed": seed,
                "standards": standards,
                "two_turn_controls": two_turn_controls,
                "panels": panels,
            }
        )
        results.append(
            {
                "seed": seed,
                "contrasts": contrasts,
                "calibrated_radian_ranges": np.array(scales).reshape(-1, 2).tolist(),
            }
        )
    return {
        "source_sha256": hashlib.sha256(raw_bytes).hexdigest(),
        "stations": tables,
    }, results


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    data, results = acquire()
    for name, obj in (("records.json.gz", data), ("results.json", results)):
        path = HERE / name
        b = json.dumps(obj, indent=None if name.endswith("gz") else 2).encode()
        if args.write:
            path.write_bytes(
                gzip.compress(b, mtime=0) if name.endswith("gz") else b + b"\n"
            )
        else:
            assert (
                json.loads(
                    gzip.decompress(path.read_bytes())
                    if name.endswith("gz")
                    else path.read_bytes()
                )
                == obj
            )
    for station in results:
        print(station["seed"], station["contrasts"][0])
