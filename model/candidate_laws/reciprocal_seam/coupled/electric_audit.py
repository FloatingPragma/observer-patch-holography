"""Independent charge-resolved amplitudes for every production terminal detector setting."""
import argparse
from collections import Counter
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from scipy.linalg import block_diag

from model.experiments.joined_seam.current_epoch import oriented_cell_frames, probe_blades
from ..electric import CHARGE_THIRDS, primary_comparisons, sharp_readings
from ..openwave.row_02.defect_comparison.blind_spectroscopy.phase_access import chart_operators, port_pulses
from .native import HERE, KERNEL_HASH, PILOT_SEED, calibrated_table, prepared_sphere
from .spin_test.archive import random_words
from .spin_test.native import NUMERIC_OFFSET, PROBABILITIES, SPIN_SHAPE


def operator_state_tables():
    frames = [np.array(frame.evalf(), dtype=float).T for frame in oriented_cell_frames()]
    frames = [frame / np.linalg.norm(frame, axis=1)[:, None] for frame in frames]
    rotations = json.loads((HERE / "gauge/atomic-rechart.json").read_bytes())["port_maps_and_native_word_witnesses"]
    charts = [block_diag(*blocks) for blocks in chart_operators(frames, rotations)]
    pulses = {key: block_diag(*blocks) for key, blocks in port_pulses(frames).items()}
    menu = [[]] + [[(p, s)] for p in range(12) for s in (1, -1)]
    menu += [[(a, 1), (b, 1)] for a,b in permutations(range(12), 2)]
    trials = []
    for word in menu:
        unitary = np.eye(5, dtype=complex)
        for step in word:
            unitary = pulses[step] @ unitary
        trials.append(unitary)
    return charts, np.array(trials)


def held_pointers(unitaries, blades):
    # Each i -> k amplitude is attached to its measured residual on the
    # return link. Sum expectations on the mutually orthogonal field sectors.
    q = np.array(CHARGE_THIRDS[1:6])
    residual = q[:, None] - q[None, :]
    plus = np.full((len(unitaries), len(blades)), 0.5)
    for flux in np.unique(residual):
        part = np.where(residual == flux, unitaries, 0)
        identity_overlap = np.trace(part, axis1=1, axis2=2) / 5
        blade_overlap = -1j * np.einsum("bij,tij->tb", blades.conj(), part) / 5
        plus += (identity_overlap[:, None].conj() * blade_overlap).real
    return plus


def weak_pointers(unitaries, effects, double_at_source, same_link):
    q = CHARGE_THIRDS[4:6]
    before = CHARGE_THIRDS[6 if double_at_source else 0]
    fields = {}
    for i in range(2):
        initial_flux = q[i] - before
        for k in range(2):
            transfer = q[k] - q[i]
            key = (initial_flux + transfer,) if same_link else (initial_flux, transfer)
            state = fields.setdefault(key, np.zeros((len(unitaries),4), dtype=complex))
            state[:, 2*k+1-i] += (1 if i==0 else -1) * unitaries[:, 3+k, 3+i] / np.sqrt(2)
    total = np.zeros((len(unitaries),9))
    for part in fields.values():
        total += np.einsum("ti,aij,tj->ta", part.conj(), effects, part).real
    return total.reshape(len(unitaries),3,3)


def run(table):
    charts, pulses = operator_state_tables()
    blades = np.array([np.asarray(b.evalf(), dtype=complex) for _,b in probe_blades()])
    pauli = np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
    effects = np.array([np.kron(a,b) for a in pauli for b in pauli])
    buf = table.read_bytes()
    from ..experiments.neutral_current.native_preparation import TABLE_HASH
    if sha256(buf).hexdigest() != TABLE_HASH:
        raise ValueError("Unexpected release calibration")
    held = np.frombuffer(buf, dtype="<f8", count=PROBABILITIES, offset=NUMERIC_OFFSET).reshape(120,157,24,2)
    spin = np.frombuffer(buf, dtype="<f8", offset=NUMERIC_OFFSET + 8*PROBABILITIES).reshape(SPIN_SHAPE)
    errors = dict.fromkeys(("held", "formed_same_seam", "formed_distinct_seams"), 0.0)
    signed = held[:, 1:25:2].copy() - held[:, 2:25:2]
    signed[:, :, 22:, :] = 0
    ranks = {}
    for arm, name in enumerate(("raw", "corrected")):
        panels = signed[:, :, :, arm]
        values = np.linalg.svd(panels, compute_uv=False)
        classified = Counter(map(int, (values > 1e-10).sum(axis=1)))
        all_charts = np.concatenate(panels, axis=1)
        ranks[name] = {"fixed_chart_rank_histogram": {str(k): v for k, v in sorted(classified.items())},
                       "combined_charts_rank": int(np.linalg.matrix_rank(all_charts, tol=1e-10))}
    for c, chart in enumerate(charts):
        raw = pulses @ chart
        for arm, turn in enumerate((raw, chart.conj().T @ raw)):
            expected = held[c, :, :, arm].copy()
            expected[:, 22:] = 0.5
            errors["held"] = max(errors["held"], float(np.max(np.abs(held_pointers(turn, blades)-expected))))
            for same,name in ((True,"formed_same_seam"),(False,"formed_distinct_seams")):
                expected = spin[c, :, :, :, arm].copy()
                expected[:, :2, :] = 0
                if not same:
                    expected[:, :, :2] = 0
                for double in (False,True):
                    dense = weak_pointers(turn, effects, double, same)
                    errors[name] = max(errors[name],float(np.max(np.abs(dense-expected))))
    if max(errors.values()) > 5e-12:
        raise ValueError(f"Terminal matter-and-link Born sum differs from release kernel: {errors}")
    # Reproduce every sampled draw and signed seam read on the native pilot.
    sphere = prepared_sphere(2, PILOT_SEED, table=table)
    for owner in range(len(sphere.rows)):
        primary, _, _ = primary_comparisons(sphere.graph, sphere.reverse, sphere.rows, observer=owner)
        read = sharp_readings(primary, PILOT_SEED, 0)
        observed = {s["slot"]:s["outward_flux_change"] for s in read["seams"]}
        expected = {slot:int(q) for slot,q in enumerate(sphere.electric[owner,:3]) if q!=-128}
        if observed!=expected:
            raise ValueError("Independent primary electric reader differs")
    counts = Counter()
    for a in np.flatnonzero(sphere.rows[:,22]==1):
        r=sphere.rows[a]
        c,t,blade=map(int,r[[24,29,30]])
        raw = pulses[t:t+1] @ charts[c]
        for arm, turn in enumerate((raw, charts[c].conj().T @ raw)):
            if r[2]==1:
                p = held_pointers(turn, blades)[0,blade]
                stream=50+arm
                recorded = r[31+arm]
            else:
                axes=(int(r[34])%4,int(r[34])//4)
                same = r[23]==r[3]
                p=(1+weak_pointers(turn,effects,r[0]==2,same)[0,axes[0],axes[1]])/2
                stream=55+2*arm
                bits=int(r[35+arm])
                recorded=(bits&1)==(bits>>1)
            word=int(random_words(PILOT_SEED,np.array([a],dtype=np.uint64),stream)[0])
            if bool(recorded) != ((word>>11)*2**-53 < p):
                raise ValueError("An archived draw disagrees with the dense matter-link detector")
            counts["terminal_draws"]+=1
    return {"held_signed_pulse_calibration": ranks, "material_rows_sha256": sphere.provenance["rows_sha256"], "material_kernel_sha256": KERNEL_HASH,
            "native_pilot_owners": len(sphere.rows), "seed": PILOT_SEED, "chart_trials": len(charts)*len(pulses),
            "arms_per_trial": 2, "weak_orientations": 2, "weak_route_cases": 2, "maximum_errors": errors,
            "terminal_draws_checked":counts["terminal_draws"],"electric_sha256":sphere.electric_summary["electric_sha256"],
            "pilot_counts":sphere.electric_summary["counts"]}


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path)
    parser.add_argument("--verify", action="store_true", help="compare fresh native results with the deposited audit")
    args=parser.parse_args()
    with TemporaryDirectory() as directory:
        result = run(args.table or calibrated_table(directory))
    if args.verify:
        expected = json.loads((HERE / "electric-audit.json").read_bytes())
        discrete = lambda report: {k: v for k, v in report.items() if k != "maximum_errors"}
        if discrete(result) != discrete(expected) or result["maximum_errors"].keys() != expected["maximum_errors"].keys():
            raise ValueError("Native rows, electric draws, producer, trial settings or comparison counts differ")
    print(json.dumps(result,indent=2))
