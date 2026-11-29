"""Bounded replay of the fixed parked reading and its selected native transport.

This checks an optional conserved-completion proposal. It does not add a new
premise to the existing Einstein theorem or to the complete spherical example.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from ...native_overlap_stress.measure import source
from ...source_implication import common_front
from ...source_implication.common_front import measure as front
from .generate import AXES, decode, lifted_operator

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]


def run():
    calibration = json.loads((HERE / 'calibration.json').read_text())
    for p, digest in calibration['source_hashes'].items():
        assert hashlib.sha256((ROOT / p).read_bytes()).hexdigest() == digest
    state, _, directions = source()
    inputs = {**directions, 'reference': state}
    ruler = json.loads((Path(common_front.__file__).parent / 'certificate.json').read_text())['3']['matched_slopes']
    ruler_ratio = [ruler['unpair'][0] / ruler['ordinary'][1],
                   ruler['unpair'][1] / ruler['ordinary'][0]]
    records = {}
    for name, frozen in calibration['source_operators'].items():
        targets = decode(frozen)
        by_charge = {}
        for q in (-1, 1):
            cases = []
            for power in calibration['powers']:
                effects, errors, analyzers = [], [], []
                compression_error = 0.
                native_compression_error = 0.
                for parity in (0, 1):
                    row = calibration['sectors'][f'{q}/{parity}']['cases'][str(power)]
                    matrix = np.asarray(row['return_Hermitian_matrix'])
                    cross = decode(row['crossing_superoperator'])
                    analyzer, transported = lifted_operator(matrix, cross, targets[parity])
                    coefficients = np.einsum('aji,ij->a', AXES, analyzer).real
                    target_coefficients = np.einsum('aji,ij->a', AXES, targets[parity]).real
                    compression_error = max(compression_error, float(np.linalg.norm(matrix @ coefficients - target_coefficients)))
                    assert np.linalg.norm(analyzer) <= 10 * np.linalg.norm(targets[parity])
                    e = row['error_budget']['induced_HS_map_error_upper']
                    native_compression_error = max(native_compression_error,
                        e * float(np.linalg.norm(analyzer)) + compression_error)
                    inverse = 1 / (1 / 9 - row['timeout_probability'])
                    norm_cross = float(np.linalg.norm(cross.reshape(16, 16), 2))
                    inverse_error = inverse * e * float(np.linalg.norm(analyzer))
                    # Actual operator error at the *frozen* parked calibration.
                    cross_error = (norm_cross + e) * inverse_error + e * float(np.linalg.norm(analyzer)) + 2e-12
                    errors.append(cross_error / 4)
                    effects.append(-transported / 4)
                    analyzers.append(analyzer)
                effects = np.asarray(effects)
                values = {key: float(np.einsum('bij,bji->', effects, d).real)
                          for key, d in inputs.items()}
                bounds = {key: sum(error * float(np.sum(abs(np.linalg.eigvalsh(d))))
                                   for error, d in zip(errors, direction, strict=True))
                          for key, direction in inputs.items()}
                intervals = {key: [value - bounds[key], value + bounds[key]]
                             for key, value in values.items()}
                cross_residual = (values['pairing'] * np.mean(ruler['ordinary'])
                                  - values['ordinary'] * np.mean(ruler['unpair']))
                cases.append(dict(power=power, success_probability=2.**-power,
                                  nominal_parked_compression_residual=compression_error,
                                  native_parked_compression_error_upper=native_compression_error,
                                  analyzer_HS_norms=[float(np.linalg.norm(x)) for x in analyzers],
                                  analyzer_minimum_eigenvalues=[float(np.linalg.eigvalsh(x).min()) for x in analyzers],
                                  initial_current_slope=values,
                                  frozen_operator_error_intervals=intervals,
                                  held_per_ordinary_ratio=values['pairing'] / values['ordinary'],
                                  reciprocal_ruler_ratio_enclosure=ruler_ratio,
                                  current_ruler_cross_residual_nominal=cross_residual,
                                  source_scope='Frozen calibrated reference and source tangents; these are not evolved-reference entropy readings.'))
            by_charge[str(q)] = cases
        records[name] = by_charge
    # The no-wait meter has C=P5 K P5: same parked reading and no intercell block.
    control = dict(success_probability=1, crossing_block_zero=True,
                   initial_current_slope=0,
                   meaning='Turning off the waiting service changes transport while preserving parked compression.')
    files = [Path(__file__), HERE / 'generate.py', HERE / 'calibration.json',
             Path(source.__code__.co_filename), Path(front.__file__).with_name('certificate.json')]
    return dict(schema='oph.native-selected-transport.v1',
                rule='Geometric forward wait; inverse return-channel calibration; finite complete timeout outcome.',
                added_selection='Minimum Hilbert–Schmidt norm using the tracial inner product; no normalized-state or nontracial maximum-entropy selection is established.',
                baseline_operator='Original parked full-head or collar logarithm, fixed separately. No evolved-reference substitution.',
                records=records, no_wait_control=control,
                Einstein_scope='No proper-ball kernel, responsive proper area, common shrinking-family bound or physical Newton constant is established by this optional transport test.',
                source_hashes={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in files})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    report = run()
    path = HERE / 'results.json'
    if args.write:
        path.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    else:
        saved = json.loads(path.read_text())
        assert saved['source_hashes'] == report['source_hashes']
        for name, charges in report['records'].items():
            for q, cases in charges.items():
                for row, old in zip(cases, saved['records'][name][q], strict=True):
                    np.testing.assert_allclose(list(row['initial_current_slope'].values()),
                                               list(old['initial_current_slope'].values()), rtol=0, atol=1e-11)
    print(json.dumps({q: rows[1] for q, rows in report['records']['full'].items()}, indent=2))
    print('Fixed parked calibration and independently selected intercell transport verified.')
