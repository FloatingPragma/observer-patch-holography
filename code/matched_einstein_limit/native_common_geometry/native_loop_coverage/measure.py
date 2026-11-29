"""Four-station sequential first-hit loops, without an installed metric law.

The head preparation, native generator and exchange clock are unchanged. Each
next target alone is inspected. Retain the head after a successful relay;
retain completion time or the timeout stage, including every unsuccessful run.
Halving the inspection mesh at fixed stations is a detector refinement, not a
shrinking proper-ball family. Saved effects have a fixed-point kernel ancestry.
"""

import argparse
from fractions import Fraction
import hashlib
import inspect
import json
from math import factorial, isqrt
from pathlib import Path

import numpy as np
from scipy import sparse

from ...native_overlap_stress import measure as stress
from ...source_implication import signed_transfers
from ...source_implication.full_algebra import native_precision as native
from ...source_implication.full_geometry.station_balls import smooth
from ...source_implication.full_geometry.station_balls.timelike_areas import measure as area

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
TICKS = 12
MESHES = (Fraction(1, 2), Fraction(1, 4), Fraction(1, 8), Fraction(1, 16))
WORDS = ((0, 1, 2, 3, 0), (0, 3, 2, 1, 0))
LABELS = [f"completed_tick_{n}" for n in range(4, 13)] + [f"timeout_stage_{k}" for k in range(4)]
F = native.prior.FRAC
ROUND = Fraction(8, F)


def coefficients():
    """The same degree-640 integer Chebyshev polynomial at four clock meshes.

    All times are at most six. The existing Taylor tail and limb rounding
    bounds therefore apply unchanged; no floating exponential enters here.
    """
    de = native.prior.DEGREE
    fact = factorial(de)
    rows = []
    for mesh in MESHES:
        for n in range(1, TICKS + 1):
            half_z = 16 * mesh * n
            assert half_z.denominator == 1
            z = int(half_z)
            row = []
            for k in range(de + 1):
                term = fact // factorial(k) * z**k
                total = term
                for m in range(1, (de - k) // 2 + 1):
                    term = term * z**2 // (m * (m + k))
                    total += (-1 if m % 2 else 1) * term
                c = (1 if k == 0 else 2) * total * F // fact
                assert abs(c) <= 3 * F
                row.append(c)
            rows.append(row)
    out = np.array(rows, dtype=object)
    np.testing.assert_array_equal(out[:12], native.prior.weights())
    return out


def kernels(h, stations, co):
    """Batch the existing certified native kernel recurrence over 48 times."""
    d, size = h.shape[0], len(stations)
    row = int(abs(h).sum(axis=1).max())
    assert row < 64 and size == 16
    de = native.prior.DEGREE
    epsilon = Fraction(3 * (1 + isqrt(d)) * de * (de + 1) * (de + 2), 6 * native.prior.UNIT)
    epsilon += Fraction(3 * (de + 1), F) + Fraction(1, 10**59)
    assert 4 * epsilon < Fraction(1, 10**19)
    high = np.zeros((d, size), dtype=np.int64)
    low = high.copy()
    high[stations] = (native.prior.UNIT // native.prior.BASE) * np.eye(size, dtype=np.int64)
    out = np.zeros((2, len(co), size, size), dtype=object)
    prev_hi = prev_lo = None
    for k in range(de + 1):
        assert row * (int(np.max(np.abs(high))) + 1) < 2**62
        assert row * native.prior.BASE < 2**62
        val = high[stations].astype(object) * native.prior.BASE + low[stations]
        out[k % 2] += (1 if k % 4 in (0, 3) else -1) * co[:, k, None, None] * val[None]
        if k < de:
            nh, nl = native.prior.divided_product(h, high, low, 6 if k == 0 else 5)
            if k:
                nl -= prev_lo
                nh += (nl >> native.prior.LIMB) - prev_hi
                nl &= native.prior.MASK
            prev_hi, prev_lo, high, low = high, low, nh, nl
    return (out // native.prior.UNIT).reshape(2, 4, 12, 4, 4, 4, 4).transpose(1, 0, 2, 3, 5, 4, 6)


def hits(u, i, j):
    first = [np.zeros((2, 4, 4), dtype=object)]
    for n in range(1, 13):
        a = u[:, n - 1, j, i].copy()
        for k in range(1, n):
            a -= native.prior.multiply(u[:, n - k - 1, j, j], first[k])
        first.append(a)
    return first


def first_errors():
    epsilon = Fraction(1, 10**19) + ROUND
    first = [Fraction(0)]
    for n in range(1, 13):
        first.append(epsilon + sum(epsilon + (1 + epsilon) * first[k] + ROUND for k in range(1, n)))
    return first


def loop_effects(u, word):
    """Sum all finite first-hit histories, retaining the timeout stage.

    The history count is 495 completed records plus 299 timeout prefixes.
    Each timeout includes its entire not-yet-arrived survivor, rather than
    dropping it or attributing its deadline to a successful light flight.
    """
    first = [hits(u, i, j) for i, j in zip(word[:-1], word[1:], strict=True)]
    identity = np.stack((F * np.eye(4, dtype=object), np.zeros((4, 4), dtype=object)))
    survival = []
    for leg in first:
        effects = [identity]
        for n in range(1, 13):
            effects.append(effects[-1] - native.prior.multiply(native.prior.adjoint(leg[n]), leg[n]))
        survival.append(effects)
    results = np.zeros((13, 2, 4, 4), dtype=object)
    errors = [Fraction(0) for _ in LABELS]
    fe = first_errors()
    se = [sum(2 * fe[n] + fe[n]**2 + ROUND for n in range(1, m + 1)) for m in range(13)]
    histories = [0, 0]

    def visit(k, elapsed, amplitude, error):
        left = 12 - elapsed
        if k == 4:
            results[elapsed - 4] += native.prior.multiply(native.prior.adjoint(amplitude), amplitude)
            errors[elapsed - 4] += 2 * error + error**2 + ROUND
            histories[0] += 1
            return
        effect = native.prior.multiply(native.prior.adjoint(amplitude),
                                       native.prior.multiply(survival[k][left], amplitude))
        results[9 + k] += effect
        errors[9 + k] += 2 * error + error**2 + (1 + error)**2 * se[left] + 4 * ROUND * (1 + error + se[left])
        histories[1] += 1
        for n in range(1, left + 1):
            joined = native.prior.multiply(first[k][n], amplitude)
            visit(k + 1, elapsed + n, joined, error + fe[n] + error * fe[n] + ROUND)

    visit(0, 0, identity, Fraction(0))
    assert histories == [495, 299]
    # The artifact's binary64 conversion, Hermitian symmetrization and each
    # later four-by-four pairing receive a separate 1e-13 allowance.
    bound = float(max(errors)) + 1e-13
    values = np.asarray(results, dtype=float) / F
    z = values[:, 0] + 1j * values[:, 1]
    z = (z + z.conj().swapaxes(-1, -2)) / 2
    assert max(np.linalg.norm(a - a.conj().T, ord=2) for a in z) < 1e-14
    assert np.linalg.norm(z.sum(axis=0) - np.eye(4), ord=2) < 2e-13
    assert min(np.linalg.eigvalsh(a).min() for a in z) > -bound
    return z, bound, first


def reset_law(first, state):
    """Head-reset apparatus control, same reference within each parity sector.

    The mobile is already known to occupy the successful target. Only its two
    retained head coins are independently replaced before the next flight.
    """
    real = [[Fraction(float(v.real)) for v in row] for row in state]
    imag = [[Fraction(float(v.imag)) for v in row] for row in state]
    tr = sum(real[i][i] for i in range(4))
    probabilities = []
    for leg in first:
        p = [Fraction(0)]
        for f in leg[1:]:
            # Exact rational scalar pairing; no binary64 product or division
            # lies between the fixed-point first-hit matrix and this control.
            er = f[0].T @ f[0] + f[1].T @ f[1]
            ei = f[0].T @ f[1] - f[1].T @ f[0]
            p.append(sum(int(er[i, j]) * real[j][i] - int(ei[i, j]) * imag[j][i]
                         for i in range(4) for j in range(4)) / (F**2 * tr))
        probabilities.append(p)
    output = [Fraction(0) for _ in LABELS]
    errors = output.copy()
    fe = first_errors()
    pe = [2 * e + e**2 for e in fe]

    def visit(k, elapsed, probability, error):
        if k == 4:
            output[elapsed - 4] += probability
            errors[elapsed - 4] += error
            return
        remaining = 12 - elapsed
        output[9 + k] += probability * (1 - sum(probabilities[k][:remaining + 1]))
        errors[9 + k] += error + (1 + error) * sum(pe[:remaining + 1])
        for n in range(1, remaining + 1):
            visit(k + 1, elapsed + n, probability * probabilities[k][n],
                  error + pe[n] + error * pe[n])

    visit(0, 0, Fraction(1), Fraction(0))
    output = [tr * p for p in output]
    assert sum(output) == tr and min(output) > -Fraction(1, 10**14)
    return dict(probabilities=[float(p) for p in output],
                error_upper=float(tr * max(errors)) + 1e-13)


def encode(z):
    return dict(real=z.real.tolist(), imag=z.imag.tolist())


def decode(z):
    return np.array(z['real']) + 1j * np.array(z['imag'])


def bindings():
    paths = [Path(__file__), Path(stress.__file__), Path(native.__file__),
             Path(native.prior.__file__), Path(native.iso.ranging.__file__),
             Path(inspect.getsourcefile(native.prior.integer_flight)),
             Path(native.iso.ranging.formation.__file__),
             Path(native.iso.ranging.formation.emission.__file__),
             Path(native.iso.ranging.formation.emission.LAW.__file__),
             Path(native.iso.__file__), Path(native.__file__).with_name('station.py'),
             Path(native.__file__).with_name('results.json'),
             Path(signed_transfers.__file__), Path(signed_transfers.phase.__file__),
             Path(stress.bridge.__file__),
             Path(stress.bridge.__file__).parent.parent / 'signed_transfers.json',
             Path(stress.__file__).parents[1] / 'source_implication/shared_radar/measure.py',
             Path(smooth.__file__), Path(smooth.__file__).with_suffix('.json'),
             Path(area.__file__), Path(area.__file__).with_name('results.json'),
             ROOT / 'Lean/ObserverPatchHolography/EinsteinBranch/NativeLoopCoverage.lean',
             ROOT / 'Lean/ObserverPatchHolography/EinsteinBranch/NativeTransverseLoops.lean']
    return {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def parked_control():
    board = native.iso.pairing.formation.federation(1)
    route = native.iso.pairing.formation.region(board)
    checks = []
    for charge in (-1, 1):
        for parity in (0, 1):
            h = native.generator(board, route, charge, bool(parity)).tocoo()
            keep = h.row // 4 == h.col // 4
            parked = sparse.csr_matrix((h.data[keep], (h.row[keep], h.col[keep])), shape=h.shape)
            a = parked.tocoo()
            assert np.all(a.row // 4 == a.col // 4)
            assert np.any(~keep)
            checks.append(dict(charge=charge, parity=parity,
                               removed_cross_port_entries=int((~keep).sum()),
                               preserved_on_port_entries=parked.nnz,
                               exact_completion_probability=0,
                               exact_timeout_stage_0_probability=1))
    return checks


def generate():
    x, _, directions = stress.source()
    # Interventions are actual positive endpoints; compensated directions are
    # tangent comparisons, not assumed positive finite endpoints.
    source_data = stress.preparations()
    stocks = {'reference': x, 'ordinary_unread': source_data['ordinary'],
              'independent_partner': source_data['pairing']}
    for s in stocks.values():
        assert np.linalg.eigvalsh(s).min() > 0 and abs(np.trace(s, axis1=-2, axis2=-1).sum() - 1) < 1e-12
    board = native.iso.pairing.formation.federation(1)
    route = native.iso.pairing.formation.region(board)
    stations = np.array([4 * p + i for p in route for i in range(4)])
    # A development cache contains only decimal integers and is keyed by the
    # exact coefficient/generator recurrence and its source dependencies. It
    # changes neither the deposited effects nor their posterior bounds.
    key = hashlib.sha256((inspect.getsource(coefficients) + Path(native.prior.__file__).read_text()).encode()).hexdigest()
    co_path = Path('/tmp') / f'oph_native_loop_coefficients_{key}.npz'
    if co_path.exists():
        co = np.load(co_path)['co'].astype(object)
        co = np.array([int(v) for v in co.flat], dtype=object).reshape(co.shape)
    else:
        co = coefficients()
        np.savez_compressed(co_path, co=np.array(co, dtype='U40'))
    records = []
    for charge in (-1, 1):
        sectors = []
        for parity in (0, 1):
            print(f"Native loop kernels: charge={charge}, parity={parity}", flush=True)
            h = native.generator(board, route, charge, bool(parity))
            key = hashlib.sha256(h.data.tobytes() + h.indices.tobytes() + h.indptr.tobytes()
                                 + np.array(co, dtype='U40').tobytes()
                                 + inspect.getsource(kernels).encode()
                                 + Path(native.__file__).read_bytes()
                                 + Path(native.prior.__file__).read_bytes()).hexdigest()
            cache = Path('/tmp') / f'oph_native_loop_kernels_{key}.npz'
            if cache.exists():
                values = np.load(cache)['u'].astype(object)
                u = np.array([int(v) for v in values.flat], dtype=object).reshape(values.shape)
            else:
                u = kernels(h, stations, co)
                np.savez_compressed(cache, u=np.array(u, dtype='U40'))
            meshes = []
            for mesh, waves in zip(MESHES, u, strict=True):
                loops = []
                for word in WORDS:
                    effect, error, first = loop_effects(waves, word)
                    loops.append(dict(effects=encode(effect), error_upper=error,
                                      reset={name: reset_law(first, state[parity])
                                             for name, state in stocks.items()}))
                meshes.append(dict(clock_mesh=str(mesh), loops=loops))
            sectors.append(meshes)
        records.append(dict(charge=charge, sectors=sectors))
    return dict(scope='Native retained-head sequential first-hit loops; no proper metric, transverse area or null-light identification installed.',
                cells=board.cells, ports=list(route), inspection_ticks=12,
                clock='Native exchange-clock units; each missed target is retained through the deadline.',
                labels=LABELS, words=[list(w) for w in WORDS], records=records,
                stocks={name: encode(s) for name, s in stocks.items()},
                fixed_volume_directions={name: encode(s) for name, s in directions.items()},
                source_model='The admitted faithful calibrated source center shared with native_overlap_stress; no laboratory acquisition claimed.',
                effect_error='Native integer Chebyshev kernels <=1e-19 per 4x4 block, first-arrival renewal/product bounds, then 1e-13 conversion/pairing allowance per aggregate outcome.',
                parked_control=dict(rule='Remove only cross-port generator entries, preserving every native on-port block. Distinct-target first arrivals are then exactly zero at every clock mesh; all mass is in timeout_stage_0. This is a changed-carrier control, not an emergence claim.',
                                    exact_block_checks=parked_control()),
                sha256=bindings())


def analyze(saved):
    assert saved['sha256'] == bindings(), 'Changed source or propagation ancestry'
    assert saved['labels'] == LABELS and saved['words'] == [list(w) for w in WORDS]
    assert saved['parked_control']['exact_block_checks'] == parked_control()
    stocks = {name: decode(s) for name, s in saved['stocks'].items()}
    directions = {name: decode(s) for name, s in saved['fixed_volume_directions'].items()}
    fresh, _, fresh_directions = stress.source()
    np.testing.assert_allclose(stocks['reference'], fresh, rtol=0, atol=1e-15)
    for name, d in directions.items():
        np.testing.assert_allclose(d, fresh_directions[name], rtol=0, atol=1e-15)
    rows = []
    for record in saved['records']:
        for j, mesh in enumerate(MESHES):
            for orientation in range(2):
                loops = [record['sectors'][p][j]['loops'][orientation] for p in (0, 1)]
                effects = np.stack([decode(loop['effects']) for loop in loops], axis=1)
                err = max(loop['error_upper'] for loop in loops)
                assert err < 1e-11
                assert np.linalg.norm(effects.sum(axis=0) - np.eye(4), axis=(-2, -1)).max() < 2e-12
                assert np.linalg.eigvalsh(effects).min() > -err
                scores = float(mesh) * np.array(list(range(4, 13)) + [12] * 4)
                arms = {}
                for name, state in stocks.items():
                    p = np.einsum('nbij,bji->n', effects, state).real
                    reset = sum(np.array(loop['reset'][name]['probabilities']) for loop in loops)
                    reset_error = sum(loop['reset'][name]['error_upper'] for loop in loops)
                    assert p.min() > -err and abs(p.sum() - 1) < 2e-12
                    assert reset.min() > -1e-12 and abs(reset.sum() - 1) < 2e-12
                    arms[name] = dict(probabilities=p.tolist(), complete_probability=float(p[:9].sum()),
                                      capped_elapsed_time=float(scores @ p),
                                      success_elapsed_deficit=float((12 * float(mesh) - scores) @ p),
                                      reset_complete_probability=float(reset[:9].sum()),
                                      reset_complete_probability_error_upper=9 * reset_error,
                                      retained_reset_total_variation=float(np.abs(p-reset).sum()/2),
                                      retained_reset_total_variation_error_upper=13 * (err + reset_error) / 2)
                tangent = {name: dict(completion_slope=float(np.einsum('nbij,bji->', effects[:9], d).real),
                                     completion_slope_error_upper=float(9 * err * np.abs(np.linalg.eigvalsh(d)).sum()),
                                     capped_time_slope=float(np.einsum('n,nbij,bji->', scores, effects, d).real),
                                     capped_time_slope_error_upper=float(np.abs(scores).sum() * err * np.abs(np.linalg.eigvalsh(d)).sum()))
                           for name, d in directions.items()}
                rows.append(dict(charge=record['charge'], clock_mesh=str(mesh),
                                 orientation=orientation, deadline=12 * float(mesh),
                                 outcome_error_upper=err,
                                 total_variation_error_upper=13 * err / 2,
                                 complete_probability_error_upper=9 * err,
                                 capped_time_error_upper=float(np.abs(scores).sum() * err),
                                 arms=arms, same_radar_volume_tangent=tangent))
    geometry = json.loads(Path(smooth.__file__).with_suffix('.json').read_text())
    lower = float(Fraction(geometry['native_length_bounds'][0]))
    assert lower == 2.6
    # This conditional interpretation uses the existing calibrated reciprocal
    # station distances, not all raw, direction-dependent material clock means.
    perimeter = 4 * lower
    for row in rows:
        assert row['deadline'] < perimeter
    held = json.loads(Path(area.__file__).with_name('results.json').read_text())
    area_rows = held['tables']['axial']
    directional_g_gap = Fraction(32, 3)
    return dict(scope=saved['scope'], records=rows,
                calibration_sha256=hashlib.sha256((json.dumps(saved, indent=2, allow_nan=False) + '\n').encode()).hexdigest(),
                parked_control=saved['parked_control'],
                native_loop_coverage=dict(anchors=saved['ports'], targets_enrolled=4,
                    new_off_anchor_proper_markers=0, new_tagged_transverse_guides=0,
                    detector_refinement='Same four native anchors and same H at every mesh; no admitted map from a clock deadline to a shrinking proper ball.',
                    complete_history_patterns=495, timeout_prefix_patterns=299,
                    synthetic_counts='No sampled counts: these are complete finite instrument probability/effect predictions.'),
                conditional_edge_loop_test=dict(calibrated_edge_lower_bound=lower,
                    four_edge_proper_perimeter_lower=perimeter, largest_native_deadline=6,
                    conclusion='A native completion by the deadline is not this calibrated proper geodesic polygon traversed at unit speed. This tests that direct material-clock/null-loop interpretation only.'),
                indistinguishable_geometry_pair=dict(
                    shared_record_law='The same native H, head stocks, station target projections and exchange clock are used in both smooth completions. These native instrument laws do not take the smooth metric as input.',
                    shared_geometric_records='All15 calibrated reciprocal station distances, centered rest-ball areas/volumes and every geodesic-edge polygon perimeter.',
                    curvature_contraction_difference=str(directional_g_gap),
                    any_shared_record_Guu_error_floor=float(directional_g_gap/2),
                    finest_same_volume_area_difference=float(area_rows[-1]['plus']['boundary_area']-area_rows[-1]['minus']['boundary_area']),
                    meaning='An identification/coverage obstruction for the admitted instruments and metric completions, not a native no-gravity theorem or a statement about all possible refinements.'),
                smallest_missing_query_type='An independently calibrated transverse proper-distance/loop or intrinsic boundary-area comparison, with the same event, physical tangent/normal labels and a controlled shrinking proper-region family. Additional timing words among the same four anchors are not that query by themselves.',
                OPH_scope='The specified spherical Einstein realization retains its complete declared theorem chain. This native coverage experiment targets only the separate proper-area interface.',
                source_sha256=saved['sha256'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='Regenerate native fixed-point effects and results.')
    args = parser.parse_args()
    calibration_path = HERE / 'calibration.json'
    result_path = HERE / 'results.json'
    if args.write:
        saved = generate()
        calibration_path.write_text(json.dumps(saved, indent=2, allow_nan=False) + '\n')
        result_path.write_text(json.dumps(analyze(saved), indent=2, allow_nan=False) + '\n')
    else:
        saved = json.loads(calibration_path.read_text())
        result = analyze(saved)
        expected = json.loads(result_path.read_text())
        assert result == expected, 'Saved result differs from frozen effect replay'
        print(json.dumps(result, indent=2, allow_nan=False))
