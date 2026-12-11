"""Three carried returns, local parity and phase detectors, and an independent energy comparison."""
import argparse
from itertools import combinations
import json
from pathlib import Path
import subprocess

import mpmath as mp
import numpy as np
from scipy.linalg import expm
import sympy as sp

from model.executable_model.carrier import CELL_SEAMS
from model.experiments.joined_seam.replay import KAPPA
from ..face import MANIFEST, digest
from ..measure import MASSES
from .bounds import prove


HERE = Path(__file__).resolve().parent
ROTATE = np.roll(np.eye(3),1,axis=0)
OMEGA = np.exp(2j*np.pi/3)
FOURIER = np.array([[OMEGA**(j*k) for k in range(3)] for j in range(3)])/np.sqrt(3)


def operator(size, i, j):
    swap = np.eye(size)
    swap[[i,j]] = swap[[j,i]]
    active = np.zeros(size)
    active[[i,j]] = 1
    return (np.eye(size)-swap)/2 + KAPPA*np.diag(active)


def density(v):
    return np.outer(v,v.conj())


def probability(x):
    assert -2e-12 <= x <= 1+2e-12
    return float(np.clip(x,0,1))


def tomography(rho):
    """Port probabilities, odd parity, and a half exchange followed by a port comparison."""
    home = rho.diagonal().real
    inferred = np.diag(home.astype(complex))
    observations = []
    for i,j in combinations(range(3),2):
        difference = np.eye(3)[i]-np.eye(3)[j]
        half = expm(-0.5j*np.pi*operator(3,i,j))
        odd = np.vdot(difference,rho@difference).real/2
        output = (half@rho@half.conj().T)[i,i].real
        baseline = (home[i]+home[j])/2
        inferred[i,j] = baseline-odd + 1j*(output-baseline)
        inferred[j,i] = inferred[i,j].conjugate()
        observations.append([i,j,probability(odd),probability(output)])
    assert np.allclose(inferred,rho,atol=2e-13,rtol=0)
    return inferred, dict(ports=list(map(probability,home)), odd_and_output=observations)


def panel(x,y,fixture):
    angles = [float(x),float(y)]
    def prepare(face):
        v = np.eye(12)[:,face[0]]
        for (a,b), t in zip(zip(face,face[1:]),angles,strict=True):
            v = expm(-1j*t*operator(12,a,b)) @ v
        return v
    source, receiver = fixture["triangle_at_source"], fixture["triangle_at_receiver"]
    prepared = prepare(source)
    combined = np.r_[prepared, np.zeros(12)]
    for i,j in fixture["contacts"]:
        combined[[i,j]] = combined[[j,i]]
    independent = prepare(receiver)
    assert np.allclose(combined[:12],0) and np.allclose(combined[12:],independent,atol=2e-13,rtol=0)
    v = combined[12:][receiver]
    returns = np.column_stack([v,ROTATE@v,ROTATE@ROTATE@v])
    gram = returns.conj().T@returns
    measured, clicks = zip(*(tomography(density(p)) for p in returns.T),strict=True)
    product = np.trace(measured[0]@measured[1]@measured[2])
    link = np.trace(ROTATE@measured[0])
    assert np.allclose([product,link],[gram[0,1]*gram[1,2]*gram[2,0],gram[0,1]],atol=1e-13)
    roots = np.diag(FOURIER.conj().T@gram@FOURIER).real
    assert np.all(roots>0)
    # Send each coherent superposition of return arms into the real receiver, normalize, and identify its mode.
    for k in range(3):
        actual = returns@FOURIER[:,k]/np.sqrt(roots[k])
        assert np.allclose(density(actual),density(FOURIER[:,k]),atol=2e-13,rtol=0)
    dephased = [tomography(np.diag(np.diag(rho)))[0] for rho in measured]
    copied = np.trace(dephased[0]@dephased[1]@dephased[2])
    assert abs(copied.imag)<1e-13
    ratios = (np.sort(roots)/np.min(roots))**2
    return dict(angles=angles, normalized_link=[link.real,link.imag],
                link_modulus=abs(link), cyclic_phase=float(np.angle(product)) if abs(product)>1e-15 else None,
                cyclic_product=[product.real,product.imag], opposite_order_product_imag=-product.imag,
                copied_current_product_real=copied.real,normalized_gram_rates_by_fourier_mode=roots.tolist(),
                sorted_squared_ratios=ratios.tolist(),receiver_click_laws=clicks)


def fitted_durations():
    # Explicitly use both laboratory ratios. This is a control of the apparatus.
    mp.mp.dps = 55
    roots = [mp.sqrt(mp.mpf(m.numerator)/m.denominator) for m in MASSES]
    def residual(x,y):
        a,c = (1+mp.exp(-1j*x))/2,(1+mp.exp(-1j*y))/2
        b = (1-a)*mp.exp(-8j*y)
        v = (a,b*c,b*(1-c))
        w = mp.exp(-2j*mp.pi/3)
        return tuple(abs(sum(v[j]*w**(k*j) for j in range(3)))**2/3-roots[k]/sum(roots) for k in (0,1))
    return [mp.nstr(t,17) for t in mp.findroot(residual,(mp.mpf("1.48"),mp.mpf("3.76")))]


def clock(fixture):
    full = sum(operator(12,i,j) for i,j in CELL_SEAMS)
    # The uniform mode of a stock at the same site is the independent common reference.
    reference = np.ones(12)/np.sqrt(12)
    assert np.allclose(full@reference,40*reference)
    shifted = full-40*np.eye(12)
    lap = sp.Matrix((2*shifted).astype(int))
    assert np.array_equal(2*shifted,np.array(lap,dtype=float))
    adj_levels, eigenvectors = np.linalg.eigh(shifted)
    gap = (5-np.sqrt(5))/2
    panels = []
    for face in (fixture["triangle_at_source"],fixture["triangle_at_receiver"]):
        triple = np.eye(12)[:,face]@FOURIER
        meters = []
        for state in triple.T:
            odd = [abs(state[i]-state[j])**2/2 for i,j in CELL_SEAMS]
            contrast = [abs(state[i])**2+abs(state[j])**2 for i,j in CELL_SEAMS]
            meters.append(dict(sum_odd=sum(odd), sum_load_contrast=sum(contrast)))
        assert np.allclose([v["sum_odd"] for v in meters],[1.5,3,3])
        assert np.allclose([v["sum_load_contrast"] for v in meters],5)
        # A local port reports the derivatives of the complex return relative to the uniform hand.
        port = sp.eye(12)[:,face[0]]
        moments = [int((port.T*lap**n*port)[0]) for n in range(12)]
        hankel = sp.Matrix(4,4,lambda i,j:moments[i+j])
        coefficients = list(hankel.inv()*(-sp.Matrix(moments[4:8])))+[1]
        assert coefficients == [0,-120,80,-16,1]
        for k in range(4,8):  # Four moments held out of the reconstruction.
            assert sum(c*moments[k+j] for j,c in enumerate(coefficients)) == 0
        assert sum((c*lap**j for j,c in enumerate(coefficients)),sp.zeros(12)) == sp.zeros(12)
        # The receiving station's own two-port-clock quadratures select a quarter turn.
        bright_space = eigenvectors[:,np.isclose(adj_levels,gap)]
        home = np.eye(12)[:,face[0]]
        bright = 2*bright_space@(bright_space.T@home)
        assert np.isclose(np.linalg.norm(bright),1)
        samples = []
        for quarter in range(5):
            t = quarter*np.pi/(2*gap)
            release = expm(-1j*t*shifted)
            hands = [abs((release@((reference+h*bright)/np.sqrt(2)))[face[0]])**2 for h in (1,1j)]
            phase = 4*np.sqrt(3)*(np.array(hands)-1/6)
            assert np.allclose(phase,[np.cos(quarter*np.pi/2),np.sin(quarter*np.pi/2)])
            z = np.diag(triple.conj().T@release@triple)
            assert abs(z[1]-z[2]) < 1e-13
            samples.append(dict(quarter=quarter, clock_port_probabilities=list(map(probability,hands)),
                                ramsey_X=list(map(probability,(1+z.real)/2)),ramsey_Y=list(map(probability,(1+z.imag)/2))))
        marker = np.diag(FOURIER.conj().T@ROTATE@FOURIER)
        panels.append(dict(ports=face, local_energy_meters=meters, port_return_moments=moments,
                           monic_recurrence=list(map(int,coefficients)), clock_readings=samples,
                           booked_cycle_ramsey_Y=((1+marker.imag)/2).tolist()))
    return panels


def open_gateway(fixture):
    """Leave the measured gateway open after arrival and let the same charged stock propagate."""
    cell = sum(operator(12,i,j) for i,j in CELL_SEAMS)
    a,b = fixture["gateway_ports"]
    joined = np.kron(np.eye(2),cell) + operator(24,a,12+b)
    shifted = joined-40*np.eye(24)
    lap = sp.Matrix((2*shifted).astype(int))
    assert np.array_equal(2*shifted,np.array(lap,dtype=float))
    x = sp.Symbol("lambda")
    polynomial = lap.charpoly(x).as_poly().sqf_part()
    degree = polynomial.degree()
    assert degree == 11
    intervals = polynomial.intervals(eps=sp.Rational(1,10**16))
    assert len(intervals) == degree and all(mult==1 for _,mult in intervals)
    for (low,high),_ in intervals:
        if low == high:
            assert polynomial.eval(low) == 0
        else:
            assert polynomial.count_roots(low,high) == 1
    brackets = [[str(a),str(b)] for (a,b),_ in intervals]
    panels = []
    for side,face in enumerate([fixture["triangle_at_source"],fixture["triangle_at_receiver"]]):
        ports = [12*side+i for i in face]
        triple = np.eye(24)[:,ports]@FOURIER
        work = np.diag(triple.conj().T@shifted@triple).real
        assert np.allclose(work,[13/3,35/6,35/6])
        release = expm(-1j*np.pi/(5-np.sqrt(5))*shifted)
        z = np.diag(triple.conj().T@release@triple)
        assert abs(z[1]-z[2]) < 1e-13
        # Read the complete return at the next port around the chosen triangle.
        # The gateway port itself misses the three inherited lines.
        probe = sp.eye(24)[:,ports[1]]
        moments = []
        for _ in range(2*degree+4):
            moments.append(int(probe[ports[1]]))
            probe = lap*probe
        hankel = sp.Matrix(degree,degree,lambda i,j:moments[i+j])
        inferred = list(hankel.inv()*(-sp.Matrix(moments[degree:2*degree])))+[1]
        assert inferred[::-1] == polynomial.all_coeffs()
        for k in range(degree,degree+4):
            assert sum(c*moments[k+j] for j,c in enumerate(inferred)) == 0
        panels.append(dict(ports=ports,port_moments=moments,energy_relative_to_closed_uniform=work.tolist(),
                           quarter_turn_ramsey_X=((1+z.real)/2).tolist(),quarter_turn_ramsey_Y=((1+z.imag)/2).tolist()))
    return dict(sturm_intervals_twice_energy_above_40=brackets,
                characteristic_factors=str(sp.factor(polynomial.as_expr())),panels=panels)


def carried_clock(fixture):
    """Reunite a running hand with a copy stored through the complete reverse and forward port route."""
    contacts = fixture["contacts"]
    route = contacts[::-1]+contacts
    r = fixture["gateway_ports"][1]
    matrix = np.eye(24)
    for i,j in route:
        matrix[[i,j]] = matrix[[j,i]]
    assert np.array_equal(matrix,np.eye(24))
    t = len(route)*np.pi
    full = sum(operator(12,i,j) for i,j in CELL_SEAMS)
    uniform = np.ones(12)/np.sqrt(12)
    energies, modes = np.linalg.eigh(full)
    gap = (5-np.sqrt(5))/2
    slow = modes[:,np.isclose(energies,40+gap)]
    bright = 2*slow@(slow.T@np.eye(12)[:,r])
    launch = [(uniform+h*bright)/np.sqrt(2) for h in (1,1j)]
    times = np.arange(2*len(route)+1)*np.pi/2
    xy = []
    for hand in launch:
        readings = abs((np.exp(-1j*np.outer(times,energies-40))*(modes[r]*(modes.T@hand))).sum(axis=1))**2
        xy.append(4*np.sqrt(3)*(readings-1/6))
    turns = np.unwrap(np.angle(xy[0]+1j*xy[1]))/(2*np.pi)
    assert np.max(abs(np.diff(turns))) < 0.5 and np.allclose(turns,gap*times/(2*np.pi))
    running = expm(-1j*t*full)
    # A common energy per weak constituent multiplies both amplitudes including
    # all storage dwells. The double's two constituents stay in the experiment.
    quarter = np.exp(-1j*(2/672)*t)
    assert abs(quarter+1j) < 1e-13
    def read(z):
        return [probability((1+z.real)/2),probability((1+z.imag)/2)]
    controls = {}
    for label,hand in [("uniform",uniform),("slow",bright)]:
        a, b = running@hand, matrix[12:,12:]@hand
        raw, common, one_arm = [read(np.vdot(left,right)) for left,right in
                                ((b,a),(quarter*b,quarter*a),(b,quarter*a))]
        assert np.allclose(raw,common,atol=2e-13)
        assert np.linalg.norm(np.subtract(raw,one_arm))>0.6
        controls[label] = dict(ordinary=raw,both_arms_shifted=common,one_arm_phase_control=one_arm)
    return dict(reunion_at=fixture["rim"][1],full_exchanges=len(route),running_clock_turns=turns[-1],
                running_clock_final_XY=[a[-1] for a in xy],
                stored_clock_final_XY=[(abs(hand[r])**2-1/6)*4*np.sqrt(3) for hand in launch],
                matched_clock_intervals=len(times)-1,shift_per_weak_constituent="1/672",ramsey=controls)


def main(collider, fixture_file):
    data = json.loads(fixture_file.read_bytes())
    assert data["manifest_sha256"]==MANIFEST
    replay = json.loads(subprocess.check_output(["node",str(HERE/"carry.mjs"),str(fixture_file),str(collider)]))
    charged = replay["panels"]["charged"]
    assert charged["received_ports"] == data["receiver_frame"]
    assert charged["distinct_intermediate_gateway_current_records"] == 12
    fixed = fitted_durations()
    baselines = data["archived_source_exposures_pi_over_six"]
    tests = dict(half_exchanges=panel(np.pi/2,np.pi/2,data),
                 reversed_half_exchanges=panel(3*np.pi/2,3*np.pi/2,data),
                 archived_exposure_numbers_on_address=panel(*[n%12*np.pi/6 for n in baselines],data),
                 two_lab_inputs=panel(*fixed,data))
    assert np.isclose(tests["half_exchanges"]["cyclic_phase"],np.pi/2)
    assert np.isclose(tests["reversed_half_exchanges"]["cyclic_phase"],-np.pi/2)
    assert np.allclose(tests["half_exchanges"]["normalized_link"],[0,-.25])
    opened = open_gateway(data)
    return dict(manifest_sha256=MANIFEST, fixture_sha256=digest(fixture_file), collider=replay,
                printed_fitted_durations=fixed, coherent_receiver=tests, energy=clock(data),
                open_gateway=opened,carried_clock=carried_clock(data),
                interval_checks=prove(fixed,opened["sturm_intervals_twice_energy_above_40"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider",type=Path)
    parser.add_argument("--fixture",type=Path,default=HERE/"fixture.json")
    args = parser.parse_args()
    print(json.dumps(main(args.collider.resolve(),args.fixture.resolve()),indent=2,allow_nan=False))
