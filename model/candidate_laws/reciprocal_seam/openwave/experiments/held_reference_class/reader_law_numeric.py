"""Second method for the held-reference reader: a state vector with explicit seam registers, on the full menu.

Run from the RER root:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 -B \
        model/candidate_laws/reciprocal_seam/openwave/experiments/held_reference_class/reader_law_numeric.py

Shares no code with reader_law.py and uses neither `electric.py` nor `joint_structure.py`. It rebuilds the receiver
operations of all 120 signed charts and all 157 trials from the recipe of `coupled/make_tables.py` (floating point),
shows that the rebuilt pre-trace law equals the registered table, and then carries the state of stock, reference and
the three seams of the home through the booked round trip in its own flux arithmetic. The plus probability is the
expectation of the explicit 25 x 25 effect on stock and reference, summed over the final seam readings.
The arms are those of reader_law.py: C (reference of level i reads -q_i) and the uncharged arms Ua, Ub, Uc, each
on a balanced opening that the held-reference cohort shares. Arm C has one seam state for all levels, as the
registered derivation has, so its equality with the registered table checks this reader.
Writes reader-law-numeric.json beside this file. `arm_tables()` is imported by run_bits.py.
"""
import gzip
import hashlib
import itertools
import json
import os
import re
import sys
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))

from model.experiments.joined_seam.current_epoch import oriented_cell_frames, probe_blades  # noqa: E402

HERE = Path(__file__).resolve().parent
LAW = ROOT / "model/candidate_laws/reciprocal_seam"
OUT = HERE / "reader-law-numeric.json"
RELEASE = "20261203-electric-seams-v1"
TABLE_SHA256 = "7537d4f64fd7e4e39cc2ed1dc9587b0639efaa67f6c8f4ee206e61fcf82be13a"
OFFSET = 8 + 20736 + 3600 + 60 + 120 + 1440
Q = (1, 1, 1, 0, -3)  # SPEC.md, Electric seams: three colour levels, upper weak, lower weak, in e/3
ARMS = ("C", "Ua", "Ub", "Uc")


def compact(obj):
    """Indented JSON with every list of numbers or short strings on one line."""
    text = json.dumps(obj, indent=1)
    return re.sub(r"\[\s+([-\w.,\s\"/]+?)\s+\]", lambda m: "[" + re.sub(r",\s+", ", ", m.group(1)) + "]", text) + "\n"


def label(blocks):
    """A partition of the five levels as text: 012|3|4 groups the colour levels and keeps each weak level apart."""
    return "|".join("".join(str(level) for level in block) for block in sorted(map(sorted, blocks)))


def registered_table():
    raw = gzip.decompress((LAW / "coupled/tables.bin.gz").read_bytes())
    assert hashlib.sha256(raw).hexdigest() == TABLE_SHA256
    return np.frombuffer(raw, "<f8", count=120 * 157 * 24 * 2, offset=OFFSET).reshape(120, 157, 24, 2)


def operations():
    """Receiver operations U[chart, trial, arm] and the 24 blades, by the recipe of coupled/make_tables.py."""
    real, other = (np.array(x.evalf(), dtype=float).T for x in oriented_cell_frames())
    real /= np.linalg.norm(real, axis=1)[:, None]
    other /= np.linalg.norm(other, axis=1)[:, None]
    pauli = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)
    projectors = []
    for v, w in zip(real, other, strict=True):
        x, y, z = v
        cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        p = np.zeros((5, 5), complex)
        q = p.copy()
        p[:3, :3] = (np.eye(3) - np.outer(v, v) - 1j * cross) / 2
        q[3:, 3:] = (np.eye(2) + np.einsum("i,ijk->jk", w, pauli)) / 2
        projectors.append((p, q))

    def pulse(port, t):
        p, q = projectors[port]
        return np.eye(5) + np.expm1(1j * t) * p + np.expm1(-1j * t) * q

    opposite = [int(np.argmin(np.linalg.norm(real + v, axis=1))) for v in real]
    rot = [pulse(opposite[p], -2 * np.pi / 5) @ pulse(p, 2 * np.pi / 5) for p in range(12)]
    rows = json.loads((LAW / "coupled/gauge/atomic-rechart.json").read_text())["port_maps_and_native_word_witnesses"]
    charts = []
    for row in rows:
        word = min(row["vertex_generator_words"], key=lambda w: (len(w), w))
        u = np.eye(5, dtype=complex)
        for p in word:
            u = rot[p] @ u
        charts.extend((u, u.conj().T))
    trials = [[]] + [[(p, s)] for p in range(12) for s in (1, -1)]
    trials += [[(a, 1), (b, 1)] for a, b in itertools.permutations(range(12), 2)]
    currents = []
    for trial in trials:
        u = np.eye(5, dtype=complex)
        for port, sign in trial:
            u = pulse(port, np.pi / 6 * sign) @ u
        currents.append(u)
    currents = np.array(currents)
    ops = np.empty((120, 157, 2, 5, 5), complex)
    for c, chart in enumerate(charts):
        outward = currents @ chart
        ops[c, :, 0] = outward
        ops[c, :, 1] = chart.conj().T @ outward
    blades = np.array([np.array(b.evalf(), dtype=complex) for _, b in probe_blades()])
    names = [n for n, _ in probe_blades()]
    return ops, blades, names, trials


def final_flux(arm, i, k):
    """Readings of the three seams of the home (booked gateway first) after the round trip, own arithmetic."""
    q = Fraction(Q[i])
    flux = {"C": [0, 0, 0], "Ua": [0, q, 0], "Ub": [q, 0, 0], "Uc": [q / 3, q / 3, q / 3]}[arm]
    flux = [Fraction(x) for x in flux]
    lent = 0                      # the receiver lends a neutral stock
    flux[0] += lent - Q[i]        # the stock leaves: the home's charge changes by lent - q_i
    flux[0] += Q[k] - lent        # the stock returns at level k
    return tuple(flux)


def sector_masks(arm):
    sectors = sorted({final_flux(arm, i, k) for i in range(5) for k in range(5)})
    masks = np.zeros((len(sectors), 5, 5))  # masks[c, k, i]: term (reference level i, returned level k)
    for i in range(5):
        for k in range(5):
            masks[sectors.index(final_flux(arm, i, k)), k, i] = 1
    return masks


def partition_masks(blocks):
    """Seam sectors of a balanced opening that tells the levels of different blocks apart (booked seam as registered)."""
    block = {level: n for n, members in enumerate(blocks) for level in members}
    sectors = sorted({(block[i], Q[k] - Q[i]) for i in range(5) for k in range(5)})
    masks = np.zeros((len(sectors), 5, 5))
    for i in range(5):
        for k in range(5):
            masks[sectors.index((block[i], Q[k] - Q[i])), k, i] = 1
    return masks


def set_partitions(items):
    if not items:
        yield []
        return
    for smaller in set_partitions(items[1:]):
        for n, block in enumerate(smaller):
            yield smaller[:n] + [[items[0]] + block] + smaller[n + 1:]
        yield [[items[0]]] + smaller


def effects(blades):
    """Plus effects (I + (|iB><I| + |I><iB|)/5)/2 on stock (row index k) and reference (index i), as 25 x 25."""
    ident = np.eye(5).reshape(25).astype(complex)
    out = []
    for b in blades:
        ib = (1j * b).reshape(25)
        out.append((np.eye(25) + (np.outer(ib, ident.conj()) + np.outer(ident, ib.conj())) / 5) / 2)
    return np.array(out)


def brute_plus(u, effect, arm):
    """Explicit state on stock x reference x seam readings, then the expectation of the effect."""
    state = {}
    for i in range(5):
        for k in range(5):
            key = final_flux(arm, i, k)
            state.setdefault(key, np.zeros(25, complex))[5 * k + i] += u[k, i] / np.sqrt(5)
    norm = sum(float(np.vdot(v, v).real) for v in state.values())
    assert abs(norm - 1) < 1e-12
    return sum(float(np.vdot(v, effect @ v).real) for v in state.values())


def plus_table(ops, blades, arm, masks=None):
    """Plus probability for every chart, trial, blade and return arm (vectorised over the seam sectors)."""
    masks = sector_masks(arm) if masks is None else masks
    out = np.full((120, 157, 24, 2), 0.5)
    for mask in masks:
        psi = ops * mask / np.sqrt(5)                                # component of the state in this seam sector
        with_identity = np.einsum("ctakk->cta", psi)                 # <I|psi>
        with_blade = np.einsum("bki,ctaki->ctab", (1j * blades).conj(), psi)   # <iB|psi>
        out += (with_blade.conj() * with_identity[..., None]).real.transpose(0, 1, 3, 2) / 5
    return out


def arm_tables():
    ops, blades, names, trials = operations()
    return {arm: plus_table(ops, blades, arm) for arm in ARMS}, (ops, blades, names, trials)


def main():
    table = registered_table()
    tables, (ops, blades, names, trials) = arm_tables()
    pre_trace = 0.5 + (np.einsum("ctakk->cta", ops)[..., None].conj() / 5
                       * (-1j) * np.einsum("bij,ctaji->ctab", blades, ops) / 5).real
    pre_trace = pre_trace.transpose(0, 1, 3, 2)
    rebuilt_error = float(np.max(np.abs(pre_trace - table)))
    production = table.copy()
    production[:, :, 22:, :] = 0.5  # coupled_run.cpp L250: blades 22 and 23 read plus with probability one half

    rng = np.random.default_rng(20261206)
    eff = effects(blades)
    brute_error = {arm: 0.0 for arm in ARMS}
    for _ in range(400):
        c, t, b, a = int(rng.integers(120)), int(rng.integers(157)), int(rng.integers(24)), int(rng.integers(2))
        for arm in ARMS:
            brute_error[arm] = max(brute_error[arm], abs(brute_plus(ops[c, t, a], eff[b], arm) - tables[arm][c, t, b, a]))

    single = slice(1, 25)  # the 24 signed single-port trials

    def against(arm, selection, label):
        diff = np.abs(tables[arm][:, selection] - production[:, selection])
        where = np.unravel_index(int(np.argmax(diff)), diff.shape)
        return {"settings": int(diff.size), "settings_differing_by_more_than_1e-9": int((diff > 1e-9).sum()),
                "largest_difference": float(diff.max()),
                "mean_difference_over_differing_settings": float(diff[diff > 1e-9].mean()) if (diff > 1e-9).any() else 0.0,
                "largest_at": {"chart": int(where[0]), "trial_within_" + label: int(where[1]),
                               "blade": names[where[2]], "arm": ["raw", "corrected"][where[3]]}}

    sub = {}
    for arm in ARMS:
        d = np.abs(tables[arm][[30, 31], 1:25] - production[[30, 31], 1:25])
        sub[arm] = {"settings": int(d.size), "settings_differing_by_more_than_1e-9": int((d > 1e-9).sum()),
                    "largest_difference": float(d.max())}
    scan = []
    for blocks in set_partitions(list(range(5))):
        t = plus_table(ops, blades, None, partition_masks(blocks))
        scan.append({"blocks": sorted(map(sorted, blocks)),
                     "settings_that_differ_all_charts_and_trials": int((np.abs(t - production) > 1e-9).sum()),
                     "settings_that_differ_charts_30_31_single_port":
                         int((np.abs(t[[30, 31], 1:25] - production[[30, 31], 1:25]) > 1e-9).sum())})
    equal = [r["blocks"] for r in scan if r["settings_that_differ_all_charts_and_trials"] == 0]
    report = {
        "release": RELEASE, "seed": None,
        "note": "one-owner calculation on the registered instrument; no sphere and no seed enters",
        "partition_scan": {
            "partitions": len(scan), "partitions_equal_to_the_production_law": [label(b) for b in equal],
            "smallest_number_of_differing_settings_among_the_others_all_charts_and_trials":
                min(r["settings_that_differ_all_charts_and_trials"] for r in scan if r["blocks"] not in equal),
            "smallest_number_of_differing_settings_among_the_others_charts_30_31_single_port":
                min(r["settings_that_differ_charts_30_31_single_port"] for r in scan if r["blocks"] not in equal)},
        "inputs_sha256": {
            "tables.bin (decompressed)": TABLE_SHA256,
            "coupled/tables.bin.gz": hashlib.sha256((LAW / "coupled/tables.bin.gz").read_bytes()).hexdigest(),
            "coupled/gauge/atomic-rechart.json":
                hashlib.sha256((LAW / "coupled/gauge/atomic-rechart.json").read_bytes()).hexdigest(),
            "coupled/make_tables.py (recipe copied)":
                hashlib.sha256((LAW / "coupled/make_tables.py").read_bytes()).hexdigest(),
        },
        "rebuilt_pre_trace_law_largest_difference_from_registered_table": rebuilt_error,
        "brute_force_state_vector_against_vectorised_400_random_settings": brute_error,
        "seam_sectors": {arm: int(len(sector_masks(arm))) for arm in ARMS},
        "all_120_charts_157_trials": {arm: against(arm, slice(None), "157") for arm in ARMS},
        "all_120_charts_signed_single_port_trials": {arm: against(arm, single, "24") for arm in ARMS},
        "charts_30_31_signed_single_port_trials_as_first_method": sub,
        "Uc_equals_Ua_largest_difference": float(np.max(np.abs(tables["Uc"] - tables["Ua"]))),
    }
    OUT.write_text(compact(report))
    print("rebuilt table error", rebuilt_error, "; brute force", brute_error)
    print("partition scan", {k: v for k, v in report["partition_scan"].items()})
    for key in ("all_120_charts_157_trials", "all_120_charts_signed_single_port_trials",
                "charts_30_31_signed_single_port_trials_as_first_method"):
        for arm in ARMS:
            r = report[key][arm]
            print(key, arm, r["settings_differing_by_more_than_1e-9"], "of", r["settings"], "largest", r["largest_difference"])


if __name__ == "__main__":
    main()
