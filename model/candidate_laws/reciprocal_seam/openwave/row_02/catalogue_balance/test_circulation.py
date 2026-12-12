"""Check the sign reversal from exact spectra and calibrated receiver records."""
import json
from math import cos, pi
import numpy as np
from sympy import Matrix, Rational as Q, eye, trace
from model.candidate_laws.reciprocal_seam.openwave.row_02.catalogue_balance import circulation as c


def test_ring_and_timing():
    record = json.loads((c.HERE/'circulation.json').read_text())
    assert json.loads(json.dumps(c.run())) == record
    # The closed exchange word must restore each identity even when the labels coincide.
    perm, current = list(range(6)),[0]*6
    charge = [-3,0,0,1,-3,1]
    for i in record['edge_indices']:
        j = (i+1)%6
        current[i] += charge[perm[j]] - charge[perm[i]]
        perm[i],perm[j] = perm[j],perm[i]
    assert perm == list(range(6)) and current == [-3]*6
    h = Matrix([[2,-2,0],[-2,5,-2],[0,-2,4]])/4
    reflect = eye(3)[::-1,:]
    other = reflect*h*reflect + eye(3)
    assert other-h == Matrix.diag(Q(3,2),1,Q(1,2))
    # Initial A and C in the original Hamiltonian. Same spectrum, opposite slopes.
    for i, (launch, strength) in enumerate([(0, Q(10,31)), (2, -Q(2,31))]):
        r = record['panels'][i]
        assert Q(r['curvature']) == strength
        x = Matrix.diag(-1,0,1)
        v = h*x-x*h
        dp = x*v-v*x
        eigen, u = np.linalg.eigh(np.array(h, dtype=float))
        w = u[launch,:]**2
        # Sum the positive and negative energy lines weighted by transition strengths.
        mat = u.T @ np.diag([-1,0,1]) @ u
        rule = sum(2*w[j]*(eigen[k]-eigen[j])*mat[k,j]**2 for j in range(3) for k in range(3))
        assert abs(rule - float(strength)) < 1e-12
        np.testing.assert_allclose(r['gains'], rule*(1-cos(pi/6)),rtol=0,atol=1e-12)
        # Same result without the fit to the eigenvalues.
        m = Matrix([[trace(h**(j+k)) for k in range(3)] for j in range(3)])
        z = m.inv()*Matrix([(h**k)[launch,launch] for k in range(3)])
        assert sum(z[k]*trace(dp*h**k) for k in range(3)) == strength


def test_lowest_line():
    # h v = E v. Set middle entry to 1 and use the two outside equations.
    # The lowest root lies below both end energies, so both ratios are positive.
    record = json.loads((c.HERE/'circulation.json').read_text())
    for r in record['filtered']:
        f = r['opening']
        h0, h1, h2 = Q(f**2,6)+Q(1,2),Q(f**2,6)+Q(2*f+3,12)+1,Q(f**2,6)+Q(2*f+3,6)+Q(1,2)
        def ratios(e):
            return 1/(2*(h0-e)), 1/(2*(h2-e))
        def residual(e):
            return h1-e-sum(ratios(e))/2
        lo, hi = Q(0), min(h0,h2)-Q(1,1000)
        assert residual(lo)>0>residual(hi)
        for _ in range(55):
            mid = (lo+hi)/2
            if residual(mid) > 0:
                lo = mid
            else:
                hi = mid
        a,b = ratios(lo)
        z = 1+a*a+b*b
        strength = float((a+b)/z)
        assert abs(r['energy']-float(lo)) < 1e-12
        assert abs(r['curvature']-strength) < 1e-12
        assert abs(r['acceptance']-float(a*a/z)) < 1e-12
        np.testing.assert_allclose(r['gains'],strength*(1-cos(pi/6)),rtol=0,atol=1e-12)
        assert (.37 < strength < .371) if f == 3 else (.573 < strength < .574)


def test_weigh_by_internal_increment():
    # Independent line response from even and odd populations. The inferred
    # squared limiting speed must bound every speed on the same branch.
    h = np.array([[2,-2,0],[-2,5,-2],[0,-2,4]])/4
    e,u = np.linalg.eigh(h)
    b = u[1,:]**2
    odd = np.sum(np.diff(u,axis=0)**2,axis=0)/2
    slopes = (1+b)/2-odd
    assert slopes[0] > slopes[1] > 0 > slopes[2]
    r = (e[1]-e[0])*slopes[1]/(slopes[0]-slopes[1])
    assert .11336712 < r < .11336713
    c2 = r*slopes[0]
    assert .06503039 < c2 < .06503040
    for n in (-1,1):
        p = c.impulse.pulse(n) @ u[:,0]
        # Quarter-turn counts, subtracting the diagonal occupancy.
        current = sum(abs(p[i]-1j*p[i+1])**2/2 for i in (0,1))-(1+abs(p[1])**2)/2
        assert .28681327 < abs(current) < .28681329
        assert current**2 > c2
    # A fixture that really does have a common limiting speed.
    for mass, change, speed in [(1.,.3,.5),(.15,.25,.77)]:
        x,y = speed**2/mass, speed**2/(mass+change)
        assert abs(change*y/(x-y)-mass) < 1e-12
