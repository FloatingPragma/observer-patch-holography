"""An actual return/exchange phase test on the fifteen-port mass guide.

Two identical load exceptions are split between their guide ports and the two
already used stores. A collision-free native word exchanges the guide branches;
the stored branches supply the phase reference. No controlled-exchange oracle,
spinor or odd-permutation sign is installed. All unordered terminal pairs count.
Nominal pulse propagation is exact Gaussian-rational arithmetic.
"""

import argparse
from fractions import Fraction
import hashlib
from itertools import combinations
import json
from math import asin, log, pi, sin, sqrt
from pathlib import Path

import numpy as np
from scipy.linalg import expm
import sympy as sp

from model.candidate_laws.contrast_memory_spherical_v1 import law
from model.candidate_laws.interval_echo.openwave.row_11_spectrum.conjugate_flight import measure as guide
from model.candidate_laws.interval_echo.openwave.row_11_spectrum.conjugate_flight import pulses
from model.experiments.interval_echo_gauge.flag_measure.measure import meter
from model.experiments.interval_echo_lepton_register.pole_meter import guide_energy

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
KAPPA = 8
SHOTS = 2**26
CLOCK_SHOTS = 2**32
SEED = 10839275
ALPHA_CLOCK = .005
ALPHA_READ = .005


def design():
    assert guide.LAW is law and guide.candidate.KAPPA == KAPPA
    board, graph, ring, *_ = guide.layout()
    mass = json.loads(Path(guide_energy.__file__).with_suffix('.json').read_text())
    assert mass['ring'] == ring and len(ring) == 15
    readers = sorted({(r['launch'], r['storage']) for r in mass['readers']})
    assert len(readers) == 2 and all(graph.has_edge(a, b) for a, b in readers)
    a, b = readers[0]
    z, c = readers[1]
    assert graph.has_edge(a, z)
    phase_ports = []
    used = set(ring) | {b, c}
    for storage in (b, c):
        p = min(p for p in board.neighbours[storage] if board.degree[p] == 5 and p not in used)
        phase_ports.append(int(p))
        used.add(int(p))
    # A pair of opposite exceptions, held remotely and parked, balances the
    # two prepared equal-sign exceptions. They never carry a readout label.
    distance = __import__('networkx').multi_source_dijkstra_path_length(graph, used)
    donors = sorted((p for p in range(board.n) if distance[p] > 2),
                    key=lambda p: (-distance[p], p))[:2]
    assert len(donors) == 2
    return board, ring, readers, phase_ports, sorted(used), donors


def exchange_word(ring, first, second, reverse=False):
    route = list(reversed(ring)) if reverse else list(ring)
    start = route.index(first)
    route = route[start:] + route[:start]
    s = route.index(second)
    if s == 1:
        word = list(zip(route[1:-1], route[2:], strict=True))
        word += [(route[0], route[1]), (route[-1], route[0])]
    else:
        word = list(zip(route[:s-1], route[1:s], strict=True))
        word += list(zip(route[s:], route[s+1:] + route[:1], strict=True))
        word += [(route[s-1], route[s])]
    assert len(word) == len(ring)
    positions = [first, second]
    history = [positions.copy()]
    for x, y in word:
        occupied = sum(p in (x, y) for p in positions)
        assert occupied == 1, 'The intended exchange must never pulse two occupied ends'
        transposition = {x: y, y: x}
        positions = [transposition.get(p, p) for p in positions]
        assert len(set(positions)) == 2
        history.append(positions.copy())
    assert positions == [second, first]
    return word, history


class ExactSector:
    """Gaussian-rational propagation in the actual fixed-exception load sector."""

    def __init__(self, ports, number):
        self.ports = ports
        self.states = list(combinations(ports, number))
        self.index = {state: i for i, state in enumerate(self.states)}
        self.number = number

    def sharp(self, occupied):
        real = np.zeros(len(self.states), dtype=np.int64)
        real[self.index[tuple(sorted(occupied))]] = 1
        return real, real * 0, 1

    def norm(self, state):
        real, imag, denominator = state
        assert int(real @ real + imag @ imag) == denominator**2

    def gate(self, state, edge, quarters):
        """The native blank-seam pulse, at κ=8, with quarters of π/2.

        On one unequal pair, the half pulse is [[1-i,1+i],[1+i,1-i]]/2;
        the π pulse is the load SWAP, and the inverse half is its conjugate.
        Equal occupied or empty endpoints have exactly zero generator.
        """
        real, imag, denominator = state
        x, y = edge
        assert x in self.ports and y in self.ports and quarters in (1, 2, 3)
        if quarters == 2:
            permutation = []
            for occupied in self.states:
                moved = tuple(sorted(y if p == x else x if p == y else p for p in occupied))
                permutation.append(self.index[moved])
            r, i = real.copy(), imag.copy()
            r[permutation], i[permutation] = real, imag
            result = r, i, denominator
        else:
            oldr, oldi = real.copy(), imag.copy()
            r, i = 2*real, 2*imag
            for rest in combinations([p for p in self.ports if p not in edge], self.number-1):
                ia = self.index[tuple(sorted((*rest, x)))]
                ib = self.index[tuple(sorted((*rest, y)))]
                sign = -1 if quarters == 1 else 1
                # Numerators of (1+sign*i)*A + (1-sign*i)*B.
                r[ia] = oldr[ia]-sign*oldi[ia] + oldr[ib]+sign*oldi[ib]
                i[ia] = oldi[ia]+sign*oldr[ia] + oldi[ib]-sign*oldr[ib]
                r[ib] = oldr[ib]-sign*oldi[ib] + oldr[ia]+sign*oldi[ia]
                i[ib] = oldi[ib]+sign*oldr[ib] + oldi[ia]-sign*oldr[ia]
            result = r, i, 2*denominator
        self.norm(result)
        return result

    def word(self, state, word):
        for edge in word:
            state = self.gate(state, edge, 2)
        return state

    def private_phase(self, state, port, sign, phase_quarters):
        real, imag, denominator = state
        difference = KAPPA * ((1+sign)**2-1)
        # The factored common exp(-i κt) phase is the same on every branch.
        # The relative phase is derived from the existing zero-reference cost.
        factor = sp.simplify(sp.exp(-sp.I * sp.sign(difference) * phase_quarters * sp.pi/2))
        re, im = int(sp.re(factor)), int(sp.im(factor))
        assert re*re + im*im == 1
        r, i = real.copy(), imag.copy()
        for j, occupied in enumerate(self.states):
            if port in occupied:
                r[j], i[j] = re*real[j]-im*imag[j], im*real[j]+re*imag[j]
        result = r, i, denominator
        self.norm(result)
        return result

    def probabilities(self, state):
        real, imag, denominator = state
        probabilities = [Fraction(int(r*r+i*i), denominator**2) for r, i in zip(real, imag, strict=True)]
        assert sum(probabilities) == 1
        return probabilities


def phase_service(sector, state, storage, phase_port, sign, quarter):
    state = sector.gate(state, (storage, phase_port), 2)
    state = sector.private_phase(state, phase_port, sign, quarter)
    return sector.gate(state, (storage, phase_port), 2)


def native_checks():
    checks = law.exact_checks()
    assert all(checks['checks'].values())
    two = np.array([[1-1j, 1+1j], [1+1j, 1-1j]])/2
    load_swap, contrast = map(sp.Matrix, law._load_ops())
    identity = sp.eye(9)
    plus, minus = (identity+load_swap)/2, (identity-load_swap)/2
    exact_gates = []
    for kappa in (8, 4):
        for quarters in (1, 2, 3):
            time = quarters*sp.pi/2
            diagonal = sp.diag(*[sp.exp(-sp.I*kappa*contrast[j, j]*time) for j in range(9)])
            gate = diagonal*(plus+sp.exp(-sp.I*time)*minus)
            expected = (identity+load_swap)/2-sp.I*(identity-load_swap)/2
            if quarters == 2:
                expected = load_swap
            elif quarters == 3:
                expected = sp.conjugate(expected)
            assert all(sp.simplify(v) == 0 for v in gate-expected)
            exact_gates.append(dict(kappa=kappa, quarter_appointments=quarters,
                                    exact_all_nine_load_gate_identity=True))
    phase_checks = []
    for sign in (-1, 1):
        delta = KAPPA*((1+sign)**2-1)
        for q in range(4):
            time = q*sp.pi/(2*abs(delta))
            ratio = sp.exp(-sp.I*KAPPA*(1+sign)**2*time)/sp.exp(-sp.I*KAPPA*time)
            expected = sp.exp(-sp.I*sp.sign(delta)*q*sp.pi/2)
            assert sp.simplify(ratio-expected) == 0
            phase_checks.append(dict(charge=sign, phase_quarters=q,
                                     exact_existing_zero_reference_phase=True))
    rows = []
    for kappa in (8, 4):
        for sign in (-1, 1):
            ids = [law.SRC.index(v) for v in ((1+sign, 1), (1, 1+sign))]
            seam = law.seam_term(kappa)
            block = seam[np.ix_(ids, ids)]
            np.testing.assert_array_equal(block, [[kappa+.5, -.5], [-.5, kappa+.5]])
            error = max(float(np.linalg.norm(expm(-1j*pi*block/2)-two, ord=2)),
                        float(np.linalg.norm(expm(-1j*pi*block)-np.array([[0, 1], [1, 0]]), ord=2)),
                        float(np.linalg.norm(expm(-3j*pi*block/2)-two.conj(), ord=2)))
            assert error < 1e-13
            rows.append(dict(kappa=kappa, charge=sign, numerical_native_gate_check_error=error))
    return dict(full_99_state_reduction=checks, quarter_pulse_checks=rows,
                exact_nine_load_gate_checks=exact_gates,
                exact_native_private_reference_checks=phase_checks,
                exact_gate_identity='Spectral eigenvaluesκ,κ+1 give the stated Gaussian-rational quarter/half/inverse gates atκ8 andκ4. Equal-load endpoints have zero seam generator.')


def mass_attachment(board, ring):
    n = len(ring)
    shift = np.roll(np.eye(n), 1, axis=0)
    laplacian = 2*sp.eye(n)-sp.Matrix(shift.astype(int))-sp.Matrix(shift.T.astype(int))
    assert laplacian.rank() == 14
    words = json.loads((guide.HERE/'pulses.json').read_text())
    rows = []
    for sign in (-1, 1):
        h, private, _ = guide.ring_hamiltonian(board, ring, {'dark_private': ring}, KAPPA, sign)
        np.testing.assert_array_equal(private, np.zeros(n))
        analytic = (2*KAPPA+1)*np.eye(n)-(shift+shift.T)/2
        np.testing.assert_allclose(h, analytic, rtol=0, atol=1e-13)
        sharp = np.eye(n, dtype=complex)[:, 1]
        v = pulses.native_word(sharp, words['0'], KAPPA, sign)
        fidelity = float(abs(np.vdot(np.ones(n)/sqrt(n), v))**2)
        assert abs(fidelity-1) < 1e-10
        rows.append(dict(charge=sign, existing_mass_source_winding0_fidelity=fidelity,
                         source_frequency=16, kinetic_mass=1,
                         free_rest_eigenspace_dimension=1,
                         guide_cycle_identity='The honest15-address cyclic permutation has T^15=I. It is an orbital return, not a supplied3D spin rotation.'))
    return dict(rows=rows, exact_free_band='E(q)=2κ+1−cos(q)=2κ+p²/2, p=2sin(q/2)',
                same_material='The source, routing and storage use the same single load exception as the published ordinary rest/recoil reference. Two such exceptions are supplied for exchange; this is not an independent two-particle energy or binding measurement.',
                no_spin_assignment='A cyclic guide return is not a physical3D2π rotation. No spin-half degree of freedom is added to the bare positional sector.')


def clock_bank(rng):
    settings = [('quarter_pulse', pi/2)]
    settings += [(f'phase_{sign}_{q}', q*pi/(2*abs(KAPPA*((1+sign)**2-1))))
                 for sign in (-1, 1) for q in (1, 2, 3)]
    risk = ALPHA_CLOCK/len(settings)
    probability_radius = sqrt(log(2/risk)/(2*CLOCK_SHOTS))*(1+1e-12)
    rows = {}
    for name, target in settings:
        probability = sin(target/2)**2
        count = int(rng.binomial(CLOCK_SHOTS, probability))
        low = count/CLOCK_SHOTS-probability_radius
        high = count/CLOCK_SHOTS+probability_radius
        # Covers scalar trigonometry and endpoint conversion. The finite
        # Hoeffding probability window needs no numerical tail quantile.
        times = [2*asin(sqrt(max(0., low-1e-13))), 2*asin(sqrt(min(1., high+1e-13)))]
        assert times[0] <= target <= times[1]
        rows[name] = dict(target=target, crossed=count, total=CLOCK_SHOTS,
                          simultaneous_probability_radius=probability_radius,
                          elapsed_interval=times,
                          elapsed_error_upper=float(np.nextafter(max(target-times[0], times[1]-target), np.inf)))
    return rows


def sample(sector, state, scores, rng):
    probability = sector.probabilities(state)
    counts = rng.multinomial(SHOTS, np.array([float(p) for p in probability]))
    nominal = sum(p*s for p, s in zip(probability, scores, strict=True))
    observed = Fraction(sum(int(c)*int(s) for c, s in zip(counts, scores, strict=True)), SHOTS)
    return dict(probability_numerators=[p.numerator for p in probability],
                probability_denominators=[p.denominator for p in probability],
                counts=counts.tolist(), nominal_score=str(nominal),
                measured_score=float(observed))


def bindings():
    carrier = Path(guide.federation.__code__.co_filename)
    paths = [Path(__file__), Path(law.__file__), Path(guide.__file__), Path(pulses.__file__),
             guide.HERE/'pulses.json', Path(guide_energy.__file__),
             Path(guide_energy.__file__).with_suffix('.json'),
             Path(meter.__code__.co_filename), carrier,
             carrier.parent/'carriers/FEDERATION_LEVEL0.npz']
    return {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}


def generate():
    board, ring, readers, phase_ports, ports, donors = design()
    assert meter() == [0, 1, 2]
    (a, b), (z, c) = readers
    words, trajectories = [], []
    for reverse in (False, True):
        word, history = exchange_word(ring, a, z, reverse)
        assert all(tuple(sorted(e)) in board.seams for e in word)
        words.append(word)
        trajectories.append(history)
    pair = ExactSector(ports, 2)
    one = ExactSector(ports, 1)
    bright = {tuple(sorted((a, z))), tuple(sorted((b, c)))}
    dark = {tuple(sorted((a, c))), tuple(sorted((b, z)))}
    scores = [int(s in bright)-int(s in dark) for s in pair.states]
    rng = np.random.default_rng(SEED)
    clocks = clock_bank(rng)
    main, single = [], []
    for sign in (-1, 1):
        for kind, orientations, phases in (('exchange', (0, 1), range(4)),
                                           ('idle', (0,), range(4)),
                                           ('retraced', (0, 1), (0,))):
            for orientation in orientations:
                for phase in phases:
                    state = pair.sharp((a, z))
                    for edge in readers:
                        state = pair.gate(state, edge, 1)
                    word = [] if kind == 'idle' else words[orientation]
                    if kind == 'retraced':
                        word = word + list(reversed(word))
                    state = pair.word(state, word)
                    state = phase_service(pair, state, b, phase_ports[0], sign, phase)
                    for edge in reversed(readers):
                        state = pair.gate(state, edge, 3)
                    record = sample(pair, state, scores, rng)
                    record.update(charge=sign, kind=kind, orientation=orientation,
                                  private_phase_quarters=phase,
                                  quarter_pulse_appointments=2+2*len(word)+4+6)
                    main.append(record)
        for reader, phase_port in zip(readers, phase_ports, strict=True):
            origin, store = reader
            detector = [int(s == (origin,))-int(s == (store,)) for s in one.states]
            for kind, orientations, phases in (('idle', (0,), (0, 1, 2)),
                                               ('closed_exchange', (0, 1), (0,))):
                for orientation in orientations:
                    for phase in phases:
                        state = one.gate(one.sharp((origin,)), reader, 1)
                        word = [] if kind == 'idle' else words[orientation]+[(a, z)]
                        state = one.word(state, word)
                        state = phase_service(one, state, store, phase_port, sign, phase)
                        state = one.gate(state, reader, 3)
                        record = sample(one, state, detector, rng)
                        record.update(charge=sign, kind=kind, origin=origin, storage=store,
                                      orientation=orientation, private_phase_quarters=phase,
                                      quarter_pulse_appointments=1+2*len(word)+4+3)
                        single.append(record)
    assert len(main) == 28 and len(single) == 20
    return dict(scope='Bare identical single-exception guided exchange on the same ordinary-mass reference material. No imposed spinor, permutation sign, magnetic dressing or controlled-exchange oracle.',
                kappa=KAPPA, shots_per_panel=SHOTS, seed=SEED,
                source_ports=[a, z], storage_ports=[b, c], native_private_phase_ports=phase_ports,
                ring=ring, full_carrier_ports=board.n, active_port_order=ports,
                independent_native_timer_seam=json.loads(Path(guide_energy.__file__).with_suffix('.json').read_text())['timer_seam'],
                parked_opposite_charge_compensators=donors,
                two_exception_basis=[list(s) for s in pair.states],
                one_exception_basis=[list(s) for s in one.states],
                exchange_words=[[list(e) for e in w] for w in words],
                audited_trajectories=trajectories,
                pair_score=scores, clock_bank=clocks, panels=main, single_exception_phase_calibrations=single,
                mass_attachment=mass_attachment(board, ring), native_checks=native_checks(),
                apparatus_scope='The existing guide/stores, addressed native seam pulses, gated unused terms, native degree-five zero-reference contrasts and terminal load meters are supplied apparatus controls. Compensating defects remain parked. Complete nominal-model counts are synthetic; pulse clock error is propagated separately.',
                sha256=bindings())


def analyze(saved):
    assert saved['sha256'] == bindings(), 'Source or reference changed'
    board, ring, readers, phase_ports, ports, _ = design()
    assert saved['ring'] == ring and saved['active_port_order'] == ports
    assert saved['native_private_phase_ports'] == phase_ports
    timer = saved['independent_native_timer_seam']
    assert timer == json.loads(Path(guide_energy.__file__).with_suffix('.json').read_text())['timer_seam']
    assert tuple(sorted(timer)) in board.seams and not set(timer).intersection(ports)
    assert saved['shots_per_panel'] == SHOTS and saved['kappa'] == KAPPA
    for orientation, reverse in enumerate((False, True)):
        word, history = exchange_word(ring, readers[0][0], readers[1][0], reverse)
        assert saved['exchange_words'][orientation] == [list(e) for e in word]
        assert saved['audited_trajectories'][orientation] == history
    number = len(saved['panels'])+len(saved['single_exception_phase_calibrations'])
    assert number == 48
    sampling = float(np.nextafter(2*sqrt(log(2*number/ALPHA_READ)/(2*SHOTS))*(1+1e-12), np.inf))
    lookup = {}
    results = []
    for category, records in (('pair', saved['panels']), ('single', saved['single_exception_phase_calibrations'])):
        for row in records:
            counts = np.array(row['counts'], dtype=np.int64)
            assert np.all(counts >= 0) and counts.sum() == SHOTS
            probabilities = [Fraction(n, d) for n, d in zip(row['probability_numerators'], row['probability_denominators'], strict=True)]
            assert min(probabilities) >= 0 and sum(probabilities) == 1
            if category == 'pair':
                scores = saved['pair_score']
                assert len(counts) == len(saved['two_exception_basis'])
            else:
                scores = [int(tuple(s) == (row['origin'],))-int(tuple(s) == (row['storage'],))
                          for s in saved['one_exception_basis']]
                assert len(counts) == len(saved['one_exception_basis'])
            measured = sum(int(c)*int(s) for c, s in zip(counts, scores, strict=True))/SHOTS
            nominal = sum(p*s for p, s in zip(probabilities, scores, strict=True))
            assert str(nominal) == row['nominal_score'] and measured == row['measured_score']
            assert abs(measured-float(nominal)) <= sampling
            quarter_error = saved['clock_bank']['quarter_pulse']['elapsed_error_upper']
            pulse_error = 9*row['quarter_pulse_appointments']*quarter_error
            phase = row['private_phase_quarters']
            if phase:
                difference = KAPPA*((1+row['charge'])**2-1)
                pulse_error += abs(difference)*saved['clock_bank'][f"phase_{row['charge']}_{phase}"]['elapsed_error_upper']
            allowance = sampling+2*pulse_error
            reading = dict(category=category, charge=row['charge'], kind=row['kind'],
                           orientation=row['orientation'], phase_quarters=phase,
                           measured_score=measured, nominal_score=str(nominal),
                           pulse_state_norm_error_upper=pulse_error,
                           total_score_error_upper=allowance,
                           score_interval=[measured-allowance, measured+allowance])
            if category == 'single':
                reading.update(origin=row['origin'], storage=row['storage'])
            else:
                lookup[row['charge'], row['kind'], row['orientation'], phase] = reading
            results.append(reading)
    quadratures = []
    for sign in (-1, 1):
        for orientation in (0, 1):
            rows = [lookup[sign, 'exchange', orientation, p] for p in range(4)]
            x = rows[0]['measured_score']-rows[2]['measured_score']
            direction = -int(np.sign(KAPPA*((1+sign)**2-1)))
            y = direction*(rows[1]['measured_score']-rows[3]['measured_score'])
            ex = rows[0]['total_score_error_upper']+rows[2]['total_score_error_upper']
            ey = rows[1]['total_score_error_upper']+rows[3]['total_score_error_upper']
            assert x-ex > .8 and x+ex >= 1
            assert abs(y) <= ey
            quadratures.append(dict(charge=sign, orientation=orientation,
                                    exchange_phase_real_interval=[x-ex, x+ex],
                                    exchange_phase_imag_interval=[y-ey, y+ey],
                                    native_exact_phase='1', negative_exchange_phase_excluded=True))
    return dict(scope=saved['scope'], mass_attachment=saved['mass_attachment'],
                shots_per_panel=SHOTS, independent_detector_panels=number,
                simultaneous_confidence='At least99% from .005 clock risk plus .005 original-start score risk, conditional on the supplied repeated-pulse calibration windows.',
                score_sampling_radius=sampling, readouts=results, exchange_phase_quadratures=quadratures,
                exact_nominal_probability_scope='Gaussian-rational native quarter/half/inverse pulses and native zero-reference phases. No propagation rounding error; clock uncertainty is carried separately.',
                protected_material_identity='The signed exception is the same native load-sector material as the measured E(q)=2κ+p²/2 guide. Exchange uses two copies and controlled localized packets; it supplies no new two-particle free energy selection.',
                spin_scope='No physical3D rotation is implemented by a guide circuit. The result reads positive guided exchange holonomy and does not establish spin1/2, three-dimensional statistics or a Standard-Model particle identity.',
                relation_to_previous='Bare-federation template rotations and guided packet exchanges are already tested in interval_echo_angular/charged_orientation. This adds an explicit phase interferometer attached to the catalogue ordinary-mass guide and its actual stores.',
                calibration_sha256=hashlib.sha256((json.dumps(saved, indent=2, allow_nan=False)+'\n').encode()).hexdigest(),
                source_sha256=saved['sha256'])


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true')
    args = parser.parse_args()
    cp, rp = HERE/'calibration.json', HERE/'results.json'
    if args.write:
        saved = generate()
        cp.write_text(json.dumps(saved, indent=2, allow_nan=False)+'\n')
        rp.write_text(json.dumps(analyze(saved), indent=2, allow_nan=False)+'\n')
    else:
        saved = json.loads(cp.read_text())
        # These sectors are small: replay every actual native pulse and count
        # bank, rather than trusting an archived abstract exchange matrix.
        assert generate() == saved, 'Fresh native exchange propagation differs'
        result = analyze(saved)
        assert result == json.loads(rp.read_text()), 'Frozen guided-exchange replay differs'
        print(json.dumps(result, indent=2, allow_nan=False))
