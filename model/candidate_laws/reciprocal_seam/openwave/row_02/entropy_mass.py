"""Test a localized modular-energy interpretation of successive sharp journal prefixes.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
from model.candidate_laws.reciprocal_seam_history.source import archived_run_path
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import product
import argparse
import json
import subprocess
from tempfile import TemporaryDirectory
from math import log
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RUNS = HERE.parents[1] / 'runs'
RESULT = HERE / 'entropy-mass.json'
OBSERVATIONS = HERE / 'entropy-mass-journals.npz'
ENTROPY_RECEIPT = HERE.parents[5] / 'experiment-atlas/data/rs3-fixed-route-entropy.json'


def prefix_histogram(signatures):
    # Different ordered lists of named measured load values define different
    # sharp outcomes. The four input preparations have weights p/2 or (1-p)/2.
    classes = {}
    for bits, values in zip(product((0, 1), repeat=2), signatures, strict=True):
        cell = classes.setdefault(values, Counter())
        cell['equal' if bits[0] == bits[1] else 'unequal'] += 1
    return sorted([cell['equal'], cell['unequal']] for cell in classes.values())


def response(groups, p):
    entropy = derivative = 0.0
    for equal, unequal in groups:
        probability = (equal * p + unequal * (1 - p)) / 2
        entropy -= probability * log(probability)
        derivative -= (equal - unequal) * log(probability) / 2
    return entropy, derivative


def acquire(receipt, table):
    from ...experiments.neutral_current.native_preparation import NativePreparation, build_table
    from ...particles.source_intervention import journals

    observed = {}
    with TemporaryDirectory() as directory:
        work = Path(directory)
        verified_table = table or build_table(work)
        if sha256(verified_table.read_bytes()).hexdigest() != receipt['inputs_sha256']['calibration_table.bin']:
            raise ValueError('The production calibration differs from the original experiment')
        executable = work / 'scheduled'
        subprocess.run(['c++', '-O3', '-std=c++17', RUNS / 'scheduled.cpp', '-o', executable], check=True)
        for run in receipt['full_spheres']:
            level = run['level']
            folder = work / str(level)
            folder.mkdir()
            native = NativePreparation(folder, verified_table, level=level, seed=run['seed'], release="20261201-coupled-v2")
            arms = []
            for bits in product((0, 1), repeat=2):
                interventions = {}
                for bit, (a, b) in zip(bits, run['seams'], strict=True):
                    interventions[a] = (2 * bit, -1, -1, -1)
                    interventions[b] = (2 - 2 * bit, -1, -1, -1)
                rows = native.run(interventions)
                history, commits = journals(native, rows, executable, folder)
                if commits != run['productive_commits_each_preparation']:
                    raise ValueError('Productive update count changed')
                arms.append(history[run['observer']].copy())
            observed[str(level)] = np.stack(arms)
    return observed


def measure(receipt, records):
    results = []
    for experiment in receipt['full_spheres']:
        level = experiment['level']
        archive = archived_run_path(f'level{level}-seed{experiment["seed"]}.npz')
        digest = sha256(archive.read_bytes()).hexdigest()
        if digest != receipt['inputs_sha256'][f'v3/runs/{archive.name}']:
            raise ValueError('Different native sphere archive')
        if not experiment['unchanged_origin_arrival_versions_and_ingress_slots']:
            raise ValueError('Deposited four preparations require different timing maps')
        with np.load(archive, allow_pickle=False) as data:
            baseline = data['first_receipts'][experiment['observer']]
        seen = baseline != 65535
        versions = baseline >> 4
        loads = ((baseline >> 2) & 3).astype(np.uint8)
        seams = experiment['seams']
        orientations = []
        for bits, arm in zip(product((0, 1), repeat=2), records[str(level)], strict=True):
            if not np.array_equal(arm & 0xfff3, baseline & 0xfff3):
                raise ValueError('Prefix membership or named supplier changed')
            expected = loads.copy()
            for bit, (a, b) in zip(bits, seams, strict=True):
                expected[a], expected[b] = 2 * bit, 2 - 2 * bit
            actual = ((arm >> 2) & 3).astype(np.uint8)
            if not np.array_equal(expected[seen], actual[seen]):
                raise ValueError('Measured source orientations disagree with preparation')
            orientations.append(actual)
        complete = max(int(versions[owner]) for pair in seams for owner in pair)
        if complete >= 4095:
            raise ValueError('A required source was unreachable')
        prefixes = []
        for version in range(int(versions[seen].max()) + 1):
            retained = seen & (versions <= version)
            hist = prefix_histogram([arm[retained].tobytes() for arm in orientations])
            ent, slope = response(hist, 0.75)
            fair, fair_slope = response(hist, 0.5)
            prefixes.append({'version': version, 'received_origins': int(retained.sum()),
                             'word_classes_equal_and_unequal_multiplicities': hist,
                             'entropy_three_quarters_nats': ent, 'entropy_fair_nats': fair,
                             'response_at_three_quarters_nats': slope,
                             'response_at_fair_nats': fair_slope})
        panel = [row for row in prefixes if row['version'] >= complete][:3]
        if len(panel) != 3 or any(abs(row['response_at_three_quarters_nats'] + log(3)) > 1e-12 for row in panel):
            raise ValueError('Three fully covered measured words do not show the expected entropy response')
        k1, k2, k3 = [row['version'] for row in panel]
        # Conditional on three equally spaced radii proportional to version:
        # for constant observed slope s, energy estimates are proportional to s/(k_i+k_j).
        ratio = Fraction(k1 + k2, k2 + k3)
        results.append({'level':level, 'observer':experiment['observer'],
                        'archive_sha256':digest, 'four_observer_journals_sha256':sha256(records[str(level)].tobytes()).hexdigest(), 'seam_endpoints':seams,
                        'first_four_endpoint_versions':[int(versions[o]) for pair in seams for o in pair],
                        'three_fully_covered_prefixes':[row['version'] for row in panel],
                        'third_prefix_energy_estimate_over_first_if_radius_proportional_to_version':str(ratio),
                        'prefixes':prefixes})
    return {'construction':'Reciprocal Seam v3. Observer 13. Four audited sharp preparations, and the experimenter-selected word mixtures. Unchanged sharp origins keep their measured value. The register is the named sharp reports accumulated by each local version.',
            'question':'Does the entropy response of this readout have the nested-ball dependence of a compact energy perturbation in the geometrically normalized leading small-ball modular kernel?',
            'mathematics':'For a centered nested family on a common rest slice, with the whole signed energy perturbation supported in every ball, R s(R) = pi [R^2 dE - dI2]/(hbar c), apart from finite modular and geometric errors. Here s is the dimensionless matter entropy derivative and dI2 is the second radial moment of the energy variation. Three equal nonzero derivatives at distinct proper radii cannot satisfy the exact identity. The fair reference has zero derivative for this register. No proper radii, physical vacuum or particle identity have been inferred.',
            'full_spheres':results}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--entropy-receipt', type=Path, default=ENTROPY_RECEIPT)
    parser.add_argument('--verify', action='store_true')
    parser.add_argument('--acquire', action='store_true', help='Rerun native preparations and save observer 13 journals, or compare them with --verify')
    parser.add_argument('--tables', type=Path, help='Reuse a checksum-verified native calibration during acquisition')
    args = parser.parse_args()
    receipt = json.loads(args.entropy_receipt.read_text())
    if args.acquire:
        measured = acquire(receipt, args.tables)
        if args.verify:
            with np.load(OBSERVATIONS, allow_pickle=False) as saved:
                if sorted(measured) != sorted(saved.files) or any(not np.array_equal(measured[k], saved[k]) for k in measured):
                    raise SystemExit('Native source replay differs from the deposited owner journals')
        else:
            np.savez_compressed(OBSERVATIONS, **measured)
    with np.load(OBSERVATIONS, allow_pickle=False) as saved:
        result = measure(receipt, saved)
    if args.verify:
        if result != json.loads(RESULT.read_text()):
            raise SystemExit('Nested-entropy results differ from the deposit')
        print('Verified nested sharp-prefix entropy and conditional compact-source test on both spheres.')
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
