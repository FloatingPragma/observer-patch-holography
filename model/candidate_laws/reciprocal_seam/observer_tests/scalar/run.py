"""Test a singlet-angle prediction at one booked station on matched v3 preparations.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
from model.candidate_laws.reciprocal_seam_history.source import archived_run_path
import argparse
from collections import Counter
import hashlib
import json
from math import log, pi, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import LEGACY_KERNEL_HASH as KERNEL_HASH
from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import NativePreparation, build_table
from model.candidate_laws.reciprocal_seam.engine import native_inputs
from model.candidate_laws.reciprocal_seam.experiments.causal_order.versioned_repair import run as run_journal
from model.experiments.joined_seam.current_epoch import oriented_cell_frames


HERE = Path(__file__).resolve().parent
CANDIDATE = HERE.parents[1]
SOURCE, PARTNER, RECEIVER, CHART = 17, 28, 19, 112
FIRST_SEED, SEEDS = 20261202000000, 65536


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def rotation(v):
    # Adjoint action of exp(-i theta v.sigma/2) on the three measured weak axes.
    x, y, z = v
    cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0]])
    theta = pi/6
    return np.cos(theta)*np.eye(3) + (1-np.cos(theta))*np.outer(v, v) + np.sin(theta)*cross


def choose_words(contract):
    # Choose the lowest-ID word in each specified geometric class without reading any outcomes.
    weak = np.array(oriented_cell_frames()[1], dtype=float).T
    weak /= np.linalg.norm(weak, axis=1)[:, None]
    inverse = np.argsort(contract["chart_action_order"][CHART])
    result = [(0, "idle calibration", np.eye(3))]
    for cosine, label in [(-1, "opposite-axis calibration"), (-1/sqrt(5), "held-out obtuse angle"),
                           (1/sqrt(5), "held-out acute angle")]:
        for trial, word in enumerate(contract["trials"]):
            if len(word) != 2:
                continue
            (p, a), (q, b) = word
            if p == 0 and a == b == 1 and np.isclose(weak[p] @ weak[q], cosine):
                result.append((trial, label, rotation(weak[inverse[q]]) @ rotation(weak[inverse[p]])))
                break
        else:
            raise ValueError("Missing required angular class")
    return result


def panel(counts, equal, expected, intervals):
    if np.any(counts < 2):
        raise ValueError("Insufficient observations on a named station axis pair")
    correlations = 2*equal/counts - 1
    diag = np.diag(counts)
    fidelity = float((1-np.trace(correlations))/4)
    unbiased_squares = ((2*equal-counts)**2-counts)/(counts*(counts-1))
    strength = float(unbiased_squares.sum()/3)
    # A single changed equal-sign bit moves F by at most 1/(2 n_ii);
    # the square U-statistic moves M by at most 4/(3 n_ij).
    bound = log(2*intervals/.05)
    ferr = sqrt(bound*np.sum(1/diag)/8)
    merr = sqrt(bound*np.sum(1/counts)*8/9)
    correlation_halfwidth = np.sqrt(2*bound/counts)
    return dict(counts=counts.tolist(), equal_sign_counts=equal.tolist(), observed=correlations.tolist(),
                predicted=expected.tolist(), all_nine_in_simultaneous_95_bounds=bool(
                    np.all(np.abs(correlations-expected) <= correlation_halfwidth)),
                invariant_singlet_return=fidelity, singlet_return_halfwidth=ferr,
                predicted_singlet_return=float((1-np.trace(expected))/4),
                invariant_pair_strength=strength, pair_strength_halfwidth=merr,
                predicted_pair_strength=float(np.square(expected).sum()/3))


def audit(work, tables):
    runner = NativePreparation(work, tables/"tables.bin", release="20261201-coupled-v2")
    contract = json.loads((tables/"table-contract.json").read_text())
    if runner.kernel_hash != KERNEL_HASH or contract["tables_sha256"] != sha(tables/"tables.bin"):
        raise ValueError("Unexpected native material detector source")
    archive = archived_run_path("level2-seed2026120113.npz")
    with np.load(archive) as recorded:
        if not np.array_equal(runner.untreated, recorded["primary_rows"]):
            raise ValueError("Native starting sphere differs from registered v3 input")
    words = choose_words(contract)
    graph = runner.graph
    settings = np.full((len(graph), 4), -1, dtype="<i2")
    settings[:, 0] = 1
    settings[SOURCE, 0], settings[PARTNER, 0] = 2, 0
    output = np.empty((len(graph), 48), dtype="u1")
    counts = np.zeros((len(words), 3, 3), dtype="<i8")
    equal = np.zeros_like(counts)
    exposures = [set() for _ in words]
    copy_checks = 0
    refused = Counter()
    journal_control = None
    for seed in range(FIRST_SEED, FIRST_SEED+SEEDS):
        for index, (trial, label, predicted) in enumerate(words):
            settings[SOURCE, 1] = trial
            if runner.replay(runner.table_path, len(graph), seed, graph.ctypes.data,
                             runner.reverse.ctypes.data, runner.ports.ctypes.data,
                             settings.ctypes.data, output.ctypes.data):
                raise RuntimeError("Native replay failed")
            row = output[SOURCE]
            qualified = (row[2] == 2 and row[22] == 1 and graph[SOURCE, row[3]] == PARTNER
                         and graph[SOURCE, row[23]] == RECEIVER and row[24] == CHART)
            if not qualified:
                if index:
                    raise ValueError("Grant depended on the selected pulse")
                refused[(int(row[2]), int(row[22]))] += 1
                break
            if index == 0:
                baseline = output[:, :22].copy()
                if journal_control is None:
                    first_journal_seed = seed
            elif not np.array_equal(baseline, output[:, :22]):
                raise ValueError("Preceding agreed material records depend on the selected pulse")
            a, b = int(row[34]) % 4, int(row[34]) // 4
            bits = int(row[36])
            active, passive = bits & 1, bits >> 1
            slot = runner.reverse[SOURCE, row[23]]
            if (output[PARTNER,45] != b or output[PARTNER,46] >> 1 != passive
                    or output[RECEIVER,37+slot] & 1 != active or row[29] != trial):
                raise ValueError("Paired detector copy disagrees with the registered station")
            copy_checks += 1
            counts[index,a,b] += 1
            equal[index,a,b] += active == passive
            exposures[index].add((int(row[40])+256*int(row[41]), int(row[42])+256*int(row[43])))
            if journal_control is None:
                ports, loads = native_inputs(graph, runner.reverse, output)
                if index == 0:
                    journal_inputs = (ports, loads)
                    histories, _, _ = run_journal(ports, loads, "ascending")
                    trace = histories[SOURCE]
                elif (ports, loads) != journal_inputs:
                    raise ValueError("Underlying v3 journal inputs differ across controls")
                if index == len(words)-1:
                    journal_control = dict(seed=first_journal_seed, station=SOURCE,
                        productive_commits=len(trace)-1,
                        seal_version=len(trace), exact_journal_inputs_identical_in_all_four_arms=True)
    n = int(counts[0].sum())
    if n + sum(refused.values()) != SEEDS or np.any(counts != counts[0]):
        raise ValueError("Acquisition totals inconsistent")
    panels = {}
    for i,(trial, label, predicted) in enumerate(words):
        if len(exposures[i]) != 1:
            raise ValueError("The same appointment had different native exposure lengths")
        panels[label] = dict(trial=trial, port_word=contract["trials"][trial],
                             exposure_pi_over_six=list(next(iter(exposures[i]))),
                             **panel(counts[i], equal[i], -predicted, 11*len(words)))
    if not exposures[1] == exposures[2] == exposures[3]:
        raise ValueError("Two-pulse controls must share exposure")
    return dict(release="20261201-versioned-v3", material_base="20261201-coupled-v2", sphere_owners=320,
                named_source=SOURCE, actual_held_partner=PARTNER, booked_receiver=RECEIVER, signed_chart=CHART,
                archive_sha256=sha(archive), material_kernel_sha256=runner.kernel_hash, tables_sha256=contract["tables_sha256"],
                seeded_preparations=SEEDS, first_seed=FIRST_SEED, eligible_preparations_per_arm=n,
                rejected_by_stock_and_status={f"{k[0]},{k[1]}":v for k,v in sorted(refused.items())},
                verified_original_partner_and_receiver_copies=copy_checks, journal_control=journal_control, panels=panels,
                estimates="All outcomes are measured at address 17 on separately prepared native spheres. Seed, stock, partner, route, chart, axes and random draws match across each word contrast. Bounds condition on independently sampled native seed streams and axis/admission counts. Bonferroni over 44 correlations and invariant estimates.",
                scope="Hardware readback of a booked weak-pair instrument. The two held-out words are selected from geometry before acquiring records. No post-release field oscillation, radial amplitude drive or gauge-boson mass readout is implemented by these settings.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, help="Directory with pinned tables.bin and table-contract.json")
    parser.add_argument("--output", type=Path, default=HERE/"results.json")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="rs-scalar-") as temp:
        work = Path(temp)
        tables = args.tables if args.tables is not None else build_table(work).parent
        result = audit(work, tables)
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    print("Eligible per arm", result["eligible_preparations_per_arm"])
    for name, p in result["panels"].items():
        print(name, p["invariant_singlet_return"], p["invariant_pair_strength"],
              p["all_nine_in_simultaneous_95_bounds"])
