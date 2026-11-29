"""Two complete readout banks for the selected Jordan regional statistic.

The coherent cell flag is an explicit Lüders apparatus. Local head Pauli
measurements and a randomized forward wait supply the terminal score. This
models the instruments; it supplies no native gate compiler for the cell flag.
"""
import argparse
import hashlib
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ...native_overlap_stress.measure import source
from ...source_implication import signed_transfers
from ...source_implication.dressed_charge import measure as compact
from .generate import (AXES, ROOT, decode, eigensystem, geometric_kernel,
                       lifted_operator)

HERE = Path(__file__).resolve().parent
SHOTS = 2**60
SEED = 5720381
POWER = 12
FLIGHT = .25


def generate():
    calibration = json.loads((HERE / 'calibration.json').read_text())
    state, full, _ = source()
    right = signed_transfers.right_coin(state)
    left = np.trace(state.reshape(2, 2, 2, 2, 2), axis1=2, axis2=4)
    stocks = dict(reference=state, ordinary_dephased=np.stack([state.sum(axis=0)/2]*2),
                  collar_product=np.stack([np.kron(a, right) for a in left]))
    board = compact.station.iso.pairing.formation.federation(1)
    route = compact.station.iso.pairing.formation.region(board)
    output = {name: {} for name in stocks}
    analyzers = []
    for parity in (0, 1):
        energy, vectors, certificate = eigensystem(-1, parity, board, route)
        kernel, _, tail, _ = geometric_kernel(energy, POWER)
        case = calibration['sectors'][f'-1/{parity}']['cases'][str(POWER)]
        x, _ = lifted_operator(np.asarray(case['return_Hermitian_matrix']),
                               decode(case['crossing_superoperator']), full[parity])
        analyzers.append(x)
        at_launch = vectors[20:24]
        receiver = vectors[144:192]  # all twelve ports of the owner of38
        wave = np.exp(-1j * FLIGHT * energy)[:, None] * at_launch.T
        r_wave = receiver.T @ (receiver @ wave)
        waves = dict(unflagged=wave, receiving=r_wave, complement=wave-r_wave)
        c = ((at_launch.T @ x) @ at_launch) * kernel
        for name, rho in stocks.items():
            rows = {}
            for bank, v in waves.items():
                density = ((v @ rho[parity]) @ v.conj().T) * kernel.conj()
                final = at_launch @ density @ at_launch.T
                final = (final + final.conj().T) / 2
                mass = float(np.trace(rho[parity] @ (v.conj().T @ v)).real)
                assert np.linalg.eigvalsh(final).min() > -1e-13
                assert 0 <= final.trace().real <= mass + 1e-13
                direct = float(np.trace(rho[parity] @ (v.conj().T @ (c @ v))).real)
                assert abs(direct - np.trace(x @ final).real) < 2e-11
                rows[bank] = dict(final_head_density=dict(real=final.real.tolist(), imag=final.imag.tolist()),
                                  branch_mass=mass, cutoff_probability=tail*mass,
                                  terminal_statistic=direct)
            q = np.trace(rho[parity] @ (r_wave.conj().T @ (c @ wave))).real
            two_banks = (rows['unflagged']['terminal_statistic'] + rows['receiving']['terminal_statistic']
                         - rows['complement']['terminal_statistic'])/2
            assert abs(q - two_banks) < 2e-11
            rows['jordan_regional_statistic'] = float(q)
            output[name][str(parity)] = rows
        del kernel, c
    return dict(clock_power=POWER, flight_appointment=FLIGHT, charge=-1,
                regional_flag='Coherent sharp Lüders test of the receiving-owner occupancy; within-cell port coherence is retained.',
                analyzer=encode(np.asarray(analyzers)), sources=output,
                semantics='Fixed original parked logarithm transported by the meter; not the entropy or modular Hamiltonian of the evolved reduced head state.',
                apparatus_scope='The cell flag is specified as a complete instrument; a reduction to addressed99-state native pointer gates is outside this calculation.')


def encode(a):
    return dict(real=np.asarray(a).real.tolist(), imag=np.asarray(a).imag.tolist())


def probabilities(row, alpha, flag, tail):
    a, b = divmod(alpha, 4)
    axes = signed_transfers.phase.AXES
    table, labels = [], []
    for parity in (0, 1):
        record = row[str(parity)][flag]
        state = decode(record['final_head_density'])
        for s in (1, -1):
            for t in (1, -1):
                effect = np.kron((np.eye(2)+s*axes[a])/2, (np.eye(2)+t*axes[b])/2)
                p = float(np.trace(effect @ state).real)
                assert p >= 0
                table.append(p)
                labels.append([parity, s, t])
        mass = record['branch_mass']
        outside = (1-tail)*mass-state.trace().real
        assert outside >= 0
        table.extend([float(outside), float(tail*mass)])
        labels.extend([[parity, 'outside'], [parity, 'overflow']])
    return np.asarray(table), labels


def acquire(data):
    x = decode(data['analyzer'])
    coefficients = np.einsum('aji,bij->ba', AXES, x).real
    rng = np.random.default_rng(SEED)
    frequencies = len(data['sources']) * 16 * (12 + 24)
    u = sqrt(log(2*frequencies/.01)/(2*SHOTS))
    results = {}
    for name, source_row in data['sources'].items():
        records = []
        measured = [0., 0.]
        expected = [0., 0.]
        error = [0., 0.]
        tail = source_row['0']['unflagged']['cutoff_probability']/source_row['0']['unflagged']['branch_mass']
        for alpha in range(16):
            for bank in (0, 1):
                if bank == 0:
                    p, labels = probabilities(source_row, alpha, 'unflagged', tail)
                    signs = np.ones(len(p))
                else:
                    pr, lr = probabilities(source_row, alpha, 'receiving', tail)
                    pq, lq = probabilities(source_row, alpha, 'complement', tail)
                    p = np.r_[pr, pq]
                    labels = [['receiving', *a] for a in lr] + [['complement', *a] for a in lq]
                    signs = np.r_[np.ones(len(pr)), -np.ones(len(pq))]
                assert abs(p.sum()-1) < 2e-12
                # The detector's zero-score outside outcome is its complement.
                # Retain the finite arithmetic correction instead of renormalizing.
                complement = max((i for i, a in enumerate(labels) if a[-1] == 'outside'), key=lambda i: p[i])
                order = [i for i in range(len(p)) if i != complement] + [complement]
                p, signs = p[order], signs[order]
                labels = [labels[i] for i in order]
                correction = 1 - float(p[:-1].sum()) - p[-1]
                assert abs(correction) < 2e-12
                p[-1] = 1 - float(p[:-1].sum())
                assert p.min() >= 0
                count = rng.multinomial(SHOTS, p)
                assert sum(int(a) for a in count) == SHOTS
                score = []
                for sign, label in zip(signs, labels, strict=True):
                    parsed = label if bank == 0 else label[1:]
                    score.append(sign*coefficients[parsed[0], alpha]*parsed[1]*parsed[2]/2
                                 if len(parsed) == 3 else 0.)
                score = np.asarray(score)
                observed = count.astype(float)/SHOTS
                assert np.max(abs(observed-p)) <= u
                measured[bank] += float(score @ observed)
                expected[bank] += float(score @ p)
                error[bank] += float(np.sum(abs(score))*u)
                records.append(dict(bank=bank, Pauli_setting=alpha, labels=labels,
                                    probabilities=p.tolist(), counts=count.tolist(),
                                    outside_complement_arithmetic_correction=float(correction)))
        q = sum(source_row[str(b)]['jordan_regional_statistic'] for b in (0, 1))
        assert abs(sum(expected)/2-q) < 2e-11
        estimate = sum(measured)/2
        halfwidth = sum(error)/2
        assert abs(estimate-q) <= halfwidth
        results[name] = dict(expected_regional_statistic=q,
                             two_bank_expectations=expected,
                             measured_regional_statistic=estimate,
                             simultaneous_halfwidth=halfwidth,
                             complete_banks=records)
    return dict(starts_per_setting=SHOTS, seed=SEED, simultaneous_coverage=.99,
                per_frequency_halfwidth=u, scalar_frequency_count=frequencies,
                label='Synthetic draws from the computed native-mixture probabilities; count gates test the sampler.',
                sources=results)


def native_error_budget(data):
    calibration = json.loads((HERE / 'calibration.json').read_text())
    analyzers = decode(data['analyzer'])
    errors = []
    for parity, x in enumerate(analyzers):
        sector = calibration['sectors'][f'-1/{parity}']
        case = sector['cases'][str(POWER)]
        c = sector['spectral_certificate']
        readout = case['error_budget']['induced_HS_map_error_upper'] * np.linalg.norm(x)
        flight = 2 * (FLIGHT * c['unitary_generator_error_upper']
                      + 2 * c['orthogonality_F_upper']) * np.linalg.norm(x)
        errors.append(float(readout + flight + 2e-10))
    state, _, _ = source()
    right = signed_transfers.right_coin(state)
    left = np.trace(state.reshape(2, 2, 2, 2, 2), axis1=2, axis2=4)
    stocks = dict(reference=state, ordinary_dephased=np.stack([state.sum(axis=0)/2]*2),
                  collar_product=np.stack([np.kron(a, right) for a in left]))
    baseline = data['acquisition']['sources']['reference']
    contrasts = {}
    for name, rho in stocks.items():
        if name == 'reference':
            continue
        delta = rho-state
        numerical = sum(e * float(np.sum(abs(np.linalg.eigvalsh(d))))
                        for e, d in zip(errors, delta, strict=True))
        actual = data['acquisition']['sources'][name]
        sampling = baseline['simultaneous_halfwidth'] + actual['simultaneous_halfwidth']
        center = actual['measured_regional_statistic'] - baseline['measured_regional_statistic']
        contrasts[name] = dict(measured_contrast=center,
                              same_operator_native_numerical_halfwidth=numerical,
                              simultaneous_sampling_halfwidth=sampling,
                              combined_interval=[center-sampling-numerical,center+sampling+numerical])
    return dict(native_regional_effect_operator_error_per_parity=errors,
                scope='Numerical/sampling bounds for the specified frozen reference/operator and prepared stocks. No additional ideal-stationary-source or proper-stress identification is claimed.',
                source_contrasts=contrasts)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    path = HERE / 'meter.json'
    if args.write:
        data = generate()
        data['acquisition'] = acquire(data)
        data['native_error_budget'] = native_error_budget(data)
        files = [Path(__file__), HERE/'calibration.json']
        data['sha256'] = {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
        path.write_text(json.dumps(data, indent=2, allow_nan=False)+'\n')
    else:
        data = json.loads(path.read_text())
        assert all(hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==v for p,v in data['sha256'].items())
        # Reconstruct every probability from the stored positive head outputs,
        # then verify full counts and decoded values without replacing evidence.
        check = acquire(data)
        assert native_error_budget(data) == data['native_error_budget']
        for name, row in check['sources'].items():
            saved = data['acquisition']['sources'][name]
            assert row['complete_banks'] == saved['complete_banks']
            assert abs(row['expected_regional_statistic']-saved['expected_regional_statistic']) < 1e-12
    print(json.dumps({name: {key: row[key] for key in ['expected_regional_statistic','measured_regional_statistic','simultaneous_halfwidth']}
                      for name,row in data['acquisition']['sources'].items()}, indent=2))
