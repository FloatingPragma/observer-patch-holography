"""Clock-loop records distinguish two completions of the same native ranges.

These are supplied geometric completions. The script does not claim native
hopping clocks implement the added proper-loop instrument.
"""
import argparse
import hashlib
import json
from pathlib import Path

import mpmath as mp
import numpy as np

from ...source_implication.full_geometry.station_balls.timelike_areas import measure as area

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]


def normals():
    phi = (1 + mp.sqrt(5)) / 2
    raw = [(0, 1, phi), (0, -1, phi), (1, phi, 0), (-1, phi, 0),
           (phi, 0, 1), (-phi, 0, 1)]
    return [mp.matrix(v) / mp.sqrt(1 + phi**2) for v in raw]


def cross(x):
    return mp.matrix([[0, -x[2], x[1]], [x[2], 0, -x[0]], [-x[1], x[0], 0]])


def metric(x, chamber, b):
    length = mp.norm(x)
    direction = x / length
    radial = direction * direction.T
    sinc2 = (mp.sin(length/chamber)/(length/chamber))**2
    return radial + sinc2*(mp.eye(3)-radial) + cross(x).T*b*cross(x)


def forward_loop(radius, normal, chamber, b):
    # Enroll the circle by radial directions. Its time is integrated from
    # the optical metric; the decoder receives only its clock count.
    reference = mp.matrix([0, 0, 1]) if abs(normal[2]) < mp.mpf('.9') else mp.matrix([0, 1, 0])
    first = reference-normal*(normal.T*reference)[0]
    first /= mp.norm(first)
    second = cross(normal)*first

    def dt(theta):
        x = radius*(mp.cos(theta)*first+mp.sin(theta)*second)
        tangent = radius*(-mp.sin(theta)*first+mp.cos(theta)*second)
        return mp.sqrt((tangent.T*metric(x, chamber, b)*tangent)[0])

    measured = mp.quad(dt, [0, mp.pi/2, mp.pi, 3*mp.pi/2, 2*mp.pi])
    # This equality checks the separate analytic integration, not a native
    # emergence claim. Positive metric and null propagation are supplied here.
    expected = 2*mp.pi*mp.sqrt((chamber*mp.sin(radius/chamber))**2
                              + radius**4*(normal.T*b*normal)[0])
    assert abs(measured-expected) < mp.mpf('1e-55')
    return measured


def count_interval(duration, tick):
    count = int(mp.ceil(duration/tick))
    return count, [(count-1)*tick, count*tick]


def decode(loops, radial, directions):
    # Midpoint point-estimate with an explicit bound carried separately.
    r = sum(radial)/2
    estimates = [(sum(interval)/2)**2/(4*mp.pi**2*r**4)-1/r**2 for interval in loops]
    matrices = [n*n.T for n in directions]
    c = sum((mp.mpf(5)/4*q*p for q, p in zip(estimates, matrices, strict=True)), mp.zeros(3))
    c -= mp.eye(3)*sum(estimates)/4
    ricci = 3*(c-mp.trace(c)*mp.eye(3)) if hasattr(mp, 'trace') else 3*(c-sum(c[i,i] for i in range(3))*mp.eye(3))
    return c, ricci


def run():
    mp.mp.dps = 70
    chamber = mp.mpf('.1')/(mp.pi/2-mp.pi/20)
    directions = normals()
    gamma = mp.mpf(5)/3
    held = json.loads(Path(area.__file__).with_name('results.json').read_text())
    rows = []
    for j, ell_float in enumerate(area.TARGETS):
        radius = mp.mpf(1)/(128*2**j)
        tick = radius**5/128
        radial_count, twice_radial = count_interval(2*radius, tick)
        radial = [v/2 for v in twice_radial]
        sides = []
        for sign in (1, -1):
            b = mp.diag([2+sign, 2-sign, 2])
            raw = [forward_loop(radius, n, chamber, b) for n in directions]
            records = [count_interval(value, tick) for value in raw]
            intervals = [value for _, value in records]
            c, ricci = decode(intervals, radial, directions)
            sigma = (c[0,0]-c[1,1])/2
            true_ricci = 2/chamber**2*mp.eye(3)+3*(b-sum(b[i,i] for i in range(3))*mp.eye(3))
            # A direct finite error bound: each q receives its squared-time
            # uncertainty and the shared radial-clock uncertainty. The model
            # bias is isotropic and O(r²), with a Taylor remainder bound below.
            rlo, rhi = radial
            eps_r = (rhi-rlo)/2
            max_l = max(a[1] for a in intervals)
            eps_l = tick/2
            # Derivative bounds of q(L,r)=L²/(4π²r⁴)−r⁻² on its rectangle.
            timing = max_l/(2*mp.pi**2*rlo**4)*eps_l
            ranging = (max_l**2/(mp.pi**2*rlo**5)+2/rlo**3)*eps_r
            # |(a²sin²(r/a)−r²)/r⁴ + 1/(3a²)|≤2r²/(45a⁴)
            # for the enrolled r/a<1. This follows from the alternating cos series.
            bias = 2*rhi**2/(45*chamber**4)
            q_error = timing+ranging+bias
            ricci_bound = 6*mp.sqrt(mp.mpf(15)/2)*q_error
            measured_error = mp.norm(ricci-true_ricci)
            assert measured_error <= ricci_bound
            guu = -3*sum(c[i,i] for i in range(3))+(gamma**2-1)*ricci[0,0]
            sides.append(dict(sign=sign, loop_clock_counts=[k for k,_ in records],
                              decoded_anisotropy=float(sigma),
                              decoded_spatial_Ricci=[[float(ricci[i,k]) for k in range(3)] for i in range(3)],
                              spatial_Ricci_error=float(measured_error),
                              spatial_Ricci_error_bound=float(ricci_bound),
                              decoded_boosted_Guu=float(guu),
                              clock_times=[mp.nstr(a,65) for a in raw]))
        delta_g = sides[0]['decoded_boosted_Guu']-sides[1]['decoded_boosted_Guu']
        delta_a = -4*mp.pi*radius**4/15*delta_g
        observed = held['tables']['axial'][j]
        actual_a = observed['plus']['boundary_area']-observed['minus']['boundary_area']
        rows.append(dict(radius=float(radius), tick_size=mp.nstr(tick,30),
                         radial_roundtrip_count=radial_count, sides=sides,
                         decoded_boosted_Guu_difference=delta_g,
                         loop_predicted_fixed_volume_area_difference=float(delta_a),
                         independent_area_integral_difference=actual_a,
                         normalized_area_prediction_error=float(abs(delta_a-actual_a)/radius**4)))
    files = [Path(__file__), Path(area.__file__), Path(area.__file__).with_name('results.json')]
    return dict(scope='Additional proper-loop query on two smooth metric completions of the same native calibrated station ranges; supplied geometric readout, not a new native instrument claim.',
                family='h=h_round+(x cross dx)^T B(x cross dx), B=diag(2+sigma,2−sigma,2)',
                native_existing_geometric_records='All15 calibrated station distances; identical centered rest-ball areas and volumes in both completions.',
                extra_query='Six tagged great-circle loop-clock times at one independently ranged proper radius.',
                exact_noiseless_anisotropy_formula='sigma=(5/[32*pi²*r⁴])*sum_i[(n_i1²−n_i2²)*L_i²]',
                geometric_target='One missing directional contraction and its fixed-volume area coefficient in the stated ultrastatic completion family.',
                first_unmet_native_interface='No native observation currently establishes that these added proper-loop times, tagged tangent planes and shrinking proper radii are produced by the original source instrument.',
                no_new_OPH_requirement='This is one sufficient query for the admitted ambiguity; the existing spherical Einstein realization does not require this particular instrument.',
                rows=rows,
                sha256={str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files})


def replay(saved):
    """Decode saved integer clock records; do not rerun supplied optical geometry."""
    mp.mp.dps = 70
    assert all(hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==v for p,v in saved['sha256'].items())
    directions = normals()
    held = json.loads(Path(area.__file__).with_name('results.json').read_text())
    chamber = mp.mpf('.1')/(mp.pi/2-mp.pi/20)
    gamma = mp.mpf(5)/3
    for j, row in enumerate(saved['rows']):
        tick = mp.mpf(row['tick_size'])
        count = int(row['radial_roundtrip_count'])
        radial = [(count-1)*tick/2,count*tick/2]
        decoded = []
        for side in row['sides']:
            intervals = [[(int(n)-1)*tick,int(n)*tick] for n in side['loop_clock_counts']]
            c, ricci = decode(intervals, radial, directions)
            np.testing.assert_allclose(float((c[0,0]-c[1,1])/2),side['decoded_anisotropy'],rtol=0,atol=1e-12)
            b = mp.diag([2+side['sign'],2-side['sign'],2])
            actual = 2/chamber**2*mp.eye(3)+3*(b-sum(b[i,i] for i in range(3))*mp.eye(3))
            assert mp.norm(ricci-actual) <= side['spatial_Ricci_error_bound']
            guu = -3*sum(c[i,i] for i in range(3))+(gamma**2-1)*ricci[0,0]
            decoded.append(guu)
        difference = decoded[0]-decoded[1]
        np.testing.assert_allclose(float(difference),row['decoded_boosted_Guu_difference'],rtol=0,atol=1e-12)
        ell = mp.mpf(1)/(128*2**j)
        predicted = -4*mp.pi*ell**4/15*difference
        observed = held['tables']['axial'][j]
        actual_area = observed['plus']['boundary_area']-observed['minus']['boundary_area']
        np.testing.assert_allclose(float(predicted),row['loop_predicted_fixed_volume_area_difference'],rtol=0,atol=1e-20)
        np.testing.assert_allclose(float(abs(predicted-actual_area)/ell**4),row['normalized_area_prediction_error'],rtol=0,atol=1e-10)
    return saved


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args=parser.parse_args()
    path=HERE/'results.json'
    if args.write:
        result=run()
        path.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    else:
        result=replay(json.loads(path.read_text()))
    print(json.dumps([{key:row[key] for key in ['radius','decoded_boosted_Guu_difference','normalized_area_prediction_error']}
                      for row in result['rows']],indent=2))
