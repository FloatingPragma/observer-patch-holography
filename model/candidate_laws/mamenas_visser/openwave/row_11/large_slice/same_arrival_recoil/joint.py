"""Compare the arrival phase and the independently resolved local clock line."""

import argparse
from itertools import product
import gzip
import json
from pathlib import Path

import numpy as np

from ....clock_readout import angle_read, histogram, signed_error
from ..lepton_search.composed_clock import phase_calibration
from ..recoil_search import measure as recoil


SEEDS = (412013, 412031)
SHOTS = 2**23
FAMILY = 2**20
ERROR = signed_error(SHOTS, FAMILY) / 2
STOPS = (3, 4)
SELECTORS = {
    'ordinal': ('axial', 'lower', 'upper'),
    'resolved_phase': ('axial', 'B lower', 'C lower', 'B upper', 'C upper'),
}
HERE = Path(__file__).resolve().parent


def clock_projectors(readers):
    rays = np.stack([reader[3:, 3:].T for reader in readers[1:]])
    lower, axial, upper = np.einsum('ali,alj->laij', rays, rays.conj())
    zero = np.zeros_like(lower[0])
    return {
        'ordinal': (axial, lower, upper),
        'resolved_phase': (axial, (lower[0], zero), (zero, lower[1]),
                           (upper[0], zero), (zero, upper[1])),
    }


def phased_counts(at_b, at_c, meters):
    """Both analyzers read the surviving coherent aperture without its address."""
    records = []
    for project_b, project_c in meters:
        b = np.einsum('ij,...jkl->...ikl', project_b, at_b)
        c = np.einsum('ij,...jkl->...ikl', project_c, at_c)
        records.append(np.stack([np.sum(abs(b - sign * 1j*c)**2, axis=(-3, -2, -1))/2
                                 for sign in (1, -1)], axis=-1))
    return np.stack(records, axis=-2)


def joint_law(readers, drives, stop):
    meters = clock_projectors(readers)
    results = {name: [] for name in meters}
    for terminal in recoil.terminal_waves(readers, drives, 'active', stop=stop):
        components = [recoil.arrival_components(wave) for wave in terminal]
        for name, group in meters.items():
            results[name].append(sum(phased_counts(b, c, group) for b, c in components))
    result = {name: np.stack(groups, axis=2) for name, groups in results.items()}
    ordinal = result['ordinal']
    exact_phase = result['resolved_phase']
    np.testing.assert_allclose(ordinal[..., 0, :], exact_phase[..., 0, :], atol=recoil.TOL, rtol=0)
    np.testing.assert_allclose(ordinal.sum(axis=(-2, -1)), exact_phase.sum(axis=(-2, -1)),
                               atol=recoil.TOL, rtol=0)
    # A nonzero phase line at only one address gives equal phase-reader rates
    # in the two quadratures, even within the terminal sign word.
    np.testing.assert_allclose(exact_phase[..., 1:, 0], exact_phase[..., 1:, 1],
                               atol=recoil.TOL, rtol=0)
    return result


def count_bank(rng, probabilities, admission):
    rows = np.empty(probabilities.shape, dtype=np.int64)
    refusals = np.empty(probabilities.shape[:2] + (2,), dtype=np.int64)
    for kick, start in np.ndindex(probabilities.shape[:2]):
        emitted = admission[start] * probabilities[kick, start].ravel()
        weights = np.r_[1-admission[start], admission[start]-emitted.sum(), emitted]
        assert min(weights) >= -recoil.TOL
        counts = histogram(rng, weights.clip(0), SHOTS)['draws']
        refusals[kick, start] = counts[:2]
        rows[kick, start] = np.reshape(counts[2:], probabilities.shape[2:])
    return {'counts': rows.tolist(), 'refusals': refusals.tolist()}


def compare(rows, stop, meter, setting, line):
    left, right = setting
    banks = np.asarray([[lab['counts'][str(stop)][meter]['counts'] for lab in row['labs']]
                        for row in rows], dtype=float) / SHOTS
    asymmetry = banks[..., line, 0] - banks[..., line, 1]
    contrast = asymmetry[:, :, right] - asymmetry[:, :, left]
    agreement = np.sign(contrast[:, 0]) == np.sign(contrast[:, 1])
    lower = np.maximum(0, np.where(agreement, np.min(abs(contrast), axis=1), 0) - 4*ERROR)
    return dict(path_parent_pairs_resolved=int(np.any(lower > 0, axis=-1).sum()),
                maximum_lower_bound=float(lower.max()),
                maximum_upper_bound=float(np.max(abs(contrast)) + 4*ERROR))


def arrival_clock_reads(calibration):
    charged = [row for row in calibration if row['sector'] == 1 and row['site'] in (1, 2)]
    for row in charged:
        low, high = angle_read(row['banks'], FAMILY)
        row['interval_99'] = [-high, -low]
    return charged


def alternate_settings(paths, rngs):
    # Admit all native nonzero clipped eight-shot bookings, regardless of
    # whether they appeared on the selected edge in the pilot's 48 sweeps.
    orientations = {tuple(recoil.orientation(*case[:2]) for case in cases)
                    for _, cases, _ in paths}
    assert orientations == {('nonneighbor', 'neighbor')}
    held = recoil.held
    b_kind, c_kind = map(held.CLASSES.index, ('nonneighbor', 'neighbor'))
    pairs = [(b, c) for b in range(1, 5) for c in range(1, 5)]
    matches = [pair for pair in pairs if held.polynomial((b_kind, pair[0]), 1)
               == held.polynomial((c_kind, pair[1]), 1)]
    assert matches == []
    _, sites, _ = paths[0]
    point_separation, b, c = min((abs(held.gap((b_kind, b), 1) - held.gap((c_kind, c), 1)), b, c)
                                 for b, c in pairs)
    b_word, c_word = [held.sim.rotation(*case[:2], count)
                      for case, count in zip(sites, (b, c), strict=True)]
    calibrations = [arrival_clock_reads(phase_calibration((b_word, b_word, c_word), rng)[2])
                    for rng in rngs]
    minimum = min(reads[1]['interval_99'][0] - reads[0]['interval_99'][1] for reads in calibrations)
    assert minimum > 0
    return dict(pairs_checked=len(pairs), exact_matches=matches,
                closest_counts=[b, c], closest_gap=point_separation,
                closest_gap_lower_bound=minimum, closest_pair_clocks=calibrations)


def run(records, topology):
    source, paths, _ = recoil.archived_paths(records, topology)
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    rows = []
    for path, cases, marked in paths:
        drives = tuple(recoil.held.sim.rotation(*case) for case in cases)
        words = drives[0], drives[0], drives[1]
        calibrations = [phase_calibration(words, rng) for rng in rngs]
        frames = calibrations[0][0]
        admission = abs(frames[0][:, 3:].conj().T @ marked)**2
        laws = {str(stop): joint_law(frames, drives, stop) for stop in STOPS}
        for law in laws.values():
            summed = law['ordinal'].sum(axis=2)
            np.testing.assert_allclose(summed, np.broadcast_to(summed[1], summed.shape),
                                       atol=recoil.TOL, rtol=0)
        labs = []
        for rng, (_, _, calibration) in zip(rngs, calibrations, strict=True):
            charged = arrival_clock_reads(calibration)
            gap_b, gap_c = (row['interval_99'] for row in charged)
            assert gap_b[0] > gap_c[1] > 0
            labs.append({'charged_clocks': charged, 'counts': {
                stop: {meter: count_bank(rng, probabilities, admission)
                       for meter, probabilities in law.items()}
                for stop, law in laws.items()
            }})
        rows.append({'path': path, 'drive_cases': cases, 'labs': labs})
    # Enough headroom for every terminal outcome and all clock banks.
    assert len(paths)*len(SEEDS)*len(recoil.KICKS)*3*(8+16)*(3+5)*2 + 256 < FAMILY
    summary = {
        'paths': len(paths),
        'minimum_B_minus_C_angular_gap_lower_bound': min(
            lab['charged_clocks'][0]['interval_99'][0] - lab['charged_clocks'][1]['interval_99'][1]
            for row in rows for lab in row['labs']),
        'phase_contrasts': {
            str(stop): {
                name: {label: {label_setting: compare(rows, stop, name, kick, line)
                               for label_setting, kick in (('primary', (0, 2)), ('held', (3, 4)))}
                       for line, label in enumerate(labels)}
                for name, labels in SELECTORS.items()
            } for stop in STOPS
        },
    }
    settings = alternate_settings(paths, rngs)
    summary['alternate_settings'] = {key: value for key, value in settings.items()
                                     if key != 'closest_pair_clocks'}
    return dict(source=source, seeds=SEEDS, shots=SHOTS, family=FAMILY, kicks=recoil.KICKS.tolist(),
                selectors=SELECTORS, closest_pair_clocks=settings['closest_pair_clocks'],
                sign_order={str(n): list(product((1, -1), repeat=n)) for n in STOPS},
                count_axes=['kick', 'source line', 'service sign word', 'clock line', 'aperture sign'],
                refusals=['line preparation failed', 'charge outside receiving aperture'],
                rows=rows, summary=summary)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('records', type=Path)
    parser.add_argument('topology', type=Path)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    result = run(args.records, args.topology)
    path = HERE / 'joint.json.gz'
    payload = (json.dumps(result, separators=(',', ':'), allow_nan=False) + '\n').encode()
    if args.write:
        path.write_bytes(gzip.compress(payload, mtime=0))
    elif gzip.decompress(path.read_bytes()) != payload:
        raise SystemExit('Joint arrival records differ')
    print(json.dumps(result['summary'], indent=2))


if __name__ == '__main__':
    main()
