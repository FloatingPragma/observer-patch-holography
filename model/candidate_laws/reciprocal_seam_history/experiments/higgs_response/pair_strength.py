"""Measure the rotation-invariant strength of the formed pair on Reciprocal Seam v2.

Use --tables for the frozen binary from the coupled source bundle, and optionally
--archive-root for the two local manifest, contract and detector-count bundles.
Use --output to save the result. The inputs and board names match native.py.
"""
import argparse
from hashlib import sha256
from io import BytesIO
import json
import math
from pathlib import Path

import numpy as np

from .native import CHART, MANIFEST_SHA, groups, input_bundle, weak_space


PANEL_COUNT = 5 * 2 * len(MANIFEST_SHA)


def strength(counts, equal, settings):
    # For distinct independent detector draws X,Y in one stratum,
    # E[X Y] = E[X]^2. Count every ordered distinct-draw pair algebraically.
    n = counts[settings].astype(np.float64)
    hits = equal[settings].astype(np.float64)
    if np.any(n < 2) or np.any(hits > n):
        raise ValueError("Missing or invalid pair-axis cohort")
    square = ((2*hits - n)**2 - n) / (n*(n-1))
    estimate = float(square.sum() / (3*len(settings)))
    # Replacing one binary product in a stratum changes its U-statistic
    # by at most 4/n. Axes and pulse words are separately prepared cohorts.
    squared_differences = float((1/n).sum()) * 16/(9*len(settings)**2)
    radius = math.sqrt(squared_differences * math.log(2*PANEL_COUNT/0.05)/2)
    return dict(settings=len(settings), joint_comparisons=int(n.sum()),
                strength=estimate, simultaneous_95_interval=[estimate-radius, estimate+radius])


def table_audit(raw, expected_hash):
    if sha256(raw).hexdigest() != expected_hash or raw[:8] != b'RSCPv2\0\0':
        raise ValueError("Acquisition table differs from the archived contract")
    # Arrays in the native RSCPv2 binary end with the formed-stock product
    # expectations, in chart, word, first axis, second axis, arm order.
    elements = 120*157*3*3*2
    correlations = np.frombuffer(raw, dtype='<f8', offset=len(raw)-8*elements)
    matrices = correlations.reshape(120,157,3,3,2).transpose(0,1,4,2,3)
    error = np.max(np.abs(matrices @ matrices.swapaxes(-1,-2) - np.eye(3)))
    invariant = (matrices**2).sum(axis=(-1,-2))/3
    if error > 1e-10:
        raise ValueError("A booked arm leaves the rotated singlet orbit")
    return dict(sha256=expected_hash, signed_charts=120, trials=157, arms=2,
                tested_matrices=int(invariant.size),
                maximum_entry_error_from_orthogonality=float(error),
                strength_range=[float(invariant.min()),float(invariant.max())])


def run(archive_root, tables):
    frame, norm_squared = weak_space()
    boards = {}
    raw = tables.read_bytes()
    table = None
    for board in MANIFEST_SHA:
        manifest, contract, measurements = input_bundle(archive_root, board)
        if table is None:
            table = table_audit(raw, contract['tables_sha256'])
        elif table['sha256'] != contract['tables_sha256']:
            raise ValueError("The boards have different acquisition tables")
        native_groups = groups(contract['trials'], frame, norm_squared)
        kinds = {'idle':'idle', 'single_both_signs':'single_port_rotation',
                 'two_pulses_axis_cosine_-1':'weak_block_phase_only',
                 'two_pulses_axis_cosine_-sqrt(5)/5':'rotation_obtuse_axes',
                 'two_pulses_axis_cosine_sqrt(5)/5':'rotation_acute_axes'}
        panels = {kinds[name]: settings for name, settings, _ in native_groups if name in kinds}
        if sorted(i for settings in panels.values() for i in settings) != list(range(157)):
            raise ValueError("Observer words must partition the native trial set")
        with np.load(BytesIO(measurements), allow_pickle=False) as data:
            counts = data['formed_n'][CHART]
            readouts = {
                arm: {name: strength(counts, data[key][CHART], settings)
                      for name, settings in panels.items()}
                for arm, key in [('raw','formed_open_equal'), ('corrected','formed_return_equal')]
            }
            boards[board] = dict(manifest_sha256=MANIFEST_SHA[board],
                counts_sha256=manifest['provenance']['metadata_sha256']['detector-counts.npz'],
                formed_comparisons=int(data['formed_n'].sum()),
                analyzed_comparisons_per_arm=int(counts.sum()), panels=readouts)
    return dict(release='20261201-coupled-v2', chart=CHART,
        observable="For each booked word and arm, C_ij is the mean product of the "
                   "observed signs on axes i and j, equal signs giving +1. Measure "
                   "M=sum(C_ij^2)/3, averaging the per-word estimates equally in each panel.",
        controls="The idle word applies no local turn. Opposite weak ports have "
                 "complementary rank-one projectors, so two positive pi/6 pulses "
                 "there multiply the weak block by exp(-i*pi/6). Other two-pulse "
                 "words rotate it at the same booked hand exposure.",
        invariant="A formed singlet has C=-I. Local weak unitaries act by real "
                  "orthogonal rotations on the two detector frames, preserving M=1. "
                  "If all correlations attenuate by v, M scales by v^2. The table "
                  "check covers both arms of every registered booking.",
        uncertainty="Unbiased distinct-draw products within each fixed chart, word and "
                    "axis pair. Two-sided McDiarmid bounds with Bonferroni over 20 "
                    "panels, conditional on the admissions, settings and independent "
                    "detector draws within each arm. The two arms may share primary "
                    "histories. Raw estimates and bounds are retained without clipping.",
        scope="This tests the strength of the two-stock correlation. Chart 30 has "
              "all nine calibrated axis comparisons for each word on both carriers. "
              "The records sample booked endpoints on matched preparations. They do "
              "not sample free post-release waits or supply an independently variable "
              "weak-field magnitude. A resonance frequency cannot be estimated here.",
        table=table,boards=boards)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive-root', type=Path)
    parser.add_argument('--tables', required=True, type=Path)
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    report = json.dumps(run(args.archive_root, args.tables), indent=2, allow_nan=False) + '\n'
    if args.output:
        args.output.write_text(report)
    else:
        print(report, end='')
