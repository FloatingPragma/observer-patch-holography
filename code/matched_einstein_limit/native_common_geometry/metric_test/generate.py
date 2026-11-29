"""Regenerate bounded native return and intercell-compression calibration maps.

The temporary eigensystems are reused when available. Every one is certified
against the native integer generator; a clean run can diagonalize that generator.
"""
import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np

from ...native_overlap_stress.measure import source
from ...native_overlap_stress.spectral_certificate import certify, EPS
from ...source_implication import signed_transfers
from ...source_implication.dressed_charge import measure as compact

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
TICK = 1 / 64
POWERS = (4, 12, 20)
AXES = np.array([np.kron(a, b) / 2 for a in signed_transfers.phase.AXES
                 for b in signed_transfers.phase.AXES])


def encode(a):
    return dict(real=np.asarray(a).real.tolist(), imag=np.asarray(a).imag.tolist())


def decode(a):
    return np.asarray(a['real']) + 1j * np.asarray(a['imag'])


def eigensystem(charge, parity, board, route):
    h = compact.native_precision.generator(board, route, charge, bool(parity))
    path = Path(f'/tmp/oph_native_stress_eigen_{charge}_{parity}.npz')
    old = Path('/tmp/oph_native_stress_eigen_minus_even.npz')
    if charge == -1 and parity == 0 and old.exists():
        with np.load(old) as data:
            energy, vectors = data['e'] / 2, data['v']
    elif path.exists():
        with np.load(path) as data:
            energy, vectors = data['e'], data['v']
    else:
        energy, vectors = np.linalg.eigh(h.toarray() / 2)
        np.savez(path, e=energy, v=vectors)
    energy, vectors, certificate = certify(h, energy, vectors)
    return energy, vectors, certificate


def geometric_kernel(energy, power):
    p = 2. ** -power
    delta = energy[:, None] - energy[None, :]
    theta = TICK * delta
    cutoff = 64 * 2**power
    # This avoids subtracting nearly equal cosines near a degenerate frequency.
    kernel = p / (p - (1 - p) * np.expm1(1j * theta))
    tail = float(np.exp(cutoff * np.log1p(-p)))
    kernel *= 1 - np.exp(cutoff * np.log1p(-p) + 1j * cutoff * theta)
    assert tail < 2**-90
    return kernel, delta, tail, cutoff


def maps(vectors, kernel):
    at_launch, at_receiver = vectors[20:24], vectors[152:156]
    self_factors = (at_launch[:, None, :] * at_launch[None, :, :]).reshape(16, -1)
    cross_factors = (at_receiver[:, None, :] * at_launch[None, :, :]).reshape(16, -1)
    shared = kernel @ self_factors.T
    local = (self_factors @ shared).reshape(4, 4, 4, 4).transpose(0, 3, 1, 2)
    cross = (cross_factors @ shared).reshape(4, 4, 4, 4).transpose(0, 3, 1, 2)
    outputs = np.einsum('ijkl,bkl->bij', local, AXES)
    coefficients = np.einsum('aji,bij->ab', AXES, outputs)
    assert np.max(abs(coefficients.imag)) < 2e-12
    return coefficients.real, cross


def map_error(certificate, power):
    p = 2. ** -power
    mean_wait = TICK * (1 - p) / p
    alpha = certificate['orthogonality_F_upper']
    generator = 2 * mean_wait * certificate['unitary_generator_error_upper']
    polar = 4 * alpha * (1 + alpha) ** 3
    phase = 8 * EPS * max(1, certificate['eigenvalue_abs_upper']) * TICK / p
    # Frobenius dot-product error with ||F||F<=2 and a 3840-square kernel
    # bounded entrywise by one; the constant covers complex products/basis conversion.
    arithmetic = 32 * EPS * 3840**2
    kernel_library = 1e-12
    total = generator + polar + phase + arithmetic + kernel_library
    return dict(generator_perturbation=generator, polar=polar,
                phase=phase, matrix_arithmetic=arithmetic,
                kernel_library=kernel_library, induced_HS_map_error_upper=total,
                assumptions='Certified dyadic spectral residual; IEEE binary64 round-to-nearest; stable complex expm1/geometric-kernel absolute error<=1e-12 after phase construction.')


def lifted_operator(matrix, cross, target):
    rhs = np.einsum('aji,ij->a', AXES, target).real
    coefficients = np.linalg.solve(matrix, rhs)
    x = np.einsum('a,aij->ij', coefficients, AXES)
    x = (x + x.conj().T) / 2
    mixed = np.einsum('ijkl,kl->ij', cross, x)
    return x, (mixed + mixed.conj().T) / 2


def global_diagnostics(energy, vectors, kernel, delta, analyzer):
    at_launch = vectors[20:24]
    a = (at_launch.T @ analyzer) @ at_launch
    c = a * kernel
    norm = float(np.linalg.norm(c))
    commutator = float(np.linalg.norm(c * delta))
    column = c @ at_launch.T
    inside = vectors[:48] @ column
    outside_column = np.sqrt(max(0., np.linalg.norm(column)**2 - np.linalg.norm(inside)**2))
    return dict(global_HS_norm=norm, native_commutator_HS_norm=commutator,
                source_cell_exterior_column_HS=float(outside_column))


def run():
    state, full, _ = source()
    left = np.trace(state.reshape(2, 2, 2, 2, 2), axis1=2, axis2=4)
    right = signed_transfers.right_coin(state)
    product = np.stack([np.kron(a, right) for a in left])
    collar = compact.station.log_blocks(product) + full
    board = compact.station.iso.pairing.formation.federation(1)
    route = compact.station.iso.pairing.formation.region(board)
    # The integer native dark subspace provides the analytic finite-p lower bound.
    _, basis, _ = compact.dark_cell(board, route)
    lifted = np.kron(np.pad(basis, ((0, board.n - 12), (0, 0))), np.eye(4, dtype=int))
    sectors = {}
    for q in (-1, 1):
        for parity in (0, 1):
            begin = time.monotonic()
            energy, vectors, certificate = eigensystem(q, parity, board, route)
            h = compact.native_precision.generator(board, route, q, bool(parity))
            eigen = -3 if q == -1 else 29
            np.testing.assert_array_equal(h @ lifted, eigen * lifted)
            rows = {}
            for power in POWERS:
                kernel, delta, tail, cutoff = geometric_kernel(energy, power)
                matrix, cross = maps(vectors, kernel)
                error = map_error(certificate, power)
                lower = float(np.linalg.eigvalsh((matrix + matrix.T) / 2).min())
                assert lower > 1 / 9 - error['induced_HS_map_error_upper']
                row = dict(success_probability=2.**-power, tick=TICK,
                           cutoff_ticks=cutoff, timeout_probability=tail,
                           mean_wait_upper=TICK * (2**power - 1),
                           return_Hermitian_matrix=matrix.tolist(),
                           crossing_superoperator=encode(cross),
                           real_part_eigenvalue_lower_diagnostic=lower,
                           nonselfadjoint_HS_norm=float(np.linalg.norm(matrix - matrix.T)),
                           error_budget=error)
                if power == 12:
                    analyzer, _ = lifted_operator(matrix, cross, full[parity])
                    row['full_charge_global_diagnostics'] = global_diagnostics(
                        energy, vectors, kernel, delta, analyzer)
                rows[str(power)] = row
                del kernel, delta
            sectors[f'{q}/{parity}'] = dict(spectral_certificate=certificate, cases=rows)
            print('Calibrated', q, parity, round(time.monotonic() - begin, 2), 's', flush=True)
    paths = [Path(__file__), Path(source.__code__.co_filename),
             Path(certify.__code__.co_filename), Path(compact.__file__),
             Path(compact.native_precision.__file__)]
    return dict(schema='oph.native-constrained-wait-calibration.v1',
                construction='Native geometric forward waiting; launch5; receiving owner of38; fixed tracial-HS completion criterion.',
                tick=TICK, powers=list(POWERS), sectors=sectors,
                source_operators=dict(full=encode(full), collar=encode(collar)),
                source_hashes={str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    report = run()
    path = HERE / 'calibration.json'
    if args.write:
        path.write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    else:
        previous = json.loads(path.read_text())
        assert previous['source_hashes'] == report['source_hashes']
        for name, row in report['sectors'].items():
            for power, case in row['cases'].items():
                np.testing.assert_allclose(case['return_Hermitian_matrix'], previous['sectors'][name]['cases'][power]['return_Hermitian_matrix'], rtol=0, atol=2e-11)
                a = decode(case['crossing_superoperator'])
                b = decode(previous['sectors'][name]['cases'][power]['crossing_superoperator'])
                np.testing.assert_allclose(a, b, rtol=0, atol=2e-11)
    print('Native constrained-wait calibration verified.')
