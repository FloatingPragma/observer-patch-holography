"""Exact two-spin traces, opposite-chirality control and detector thresholds."""
from math import sqrt

import sympy as sp


def verify_current():
    identity = sp.eye(2)
    z = sp.diag(1, -1)
    v, wr, wi, beta = sp.symbols("v wr wi beta", real=True)
    axial = wr + sp.I * wi
    swap = sp.Matrix([[1, 0, 0, 0], [0, 0, 1, 0],
                      [0, 1, 0, 0], [0, 0, 0, 1]])
    current = (v - axial) * sp.eye(4) + 2 * axial * swap
    norm = v**2 + 3 * (wr**2 + wi**2)
    even = v**2 - wr**2 - wi**2

    def trace(neutron, neutrino, electron):
        source = sp.kronecker_product(neutron, neutrino) / 4
        effect = sp.kronecker_product(identity, electron)
        return sp.expand(sp.trace(effect * current * source * current.H))

    for h in (-1, 1):
        assert trace(identity, identity, identity) == norm
        assert sp.expand(trace(identity, identity + h*z, identity + h*beta*z)
                         - norm - beta * even) == 0
        odd = 2 * h * (wr**2 + wi**2 + v*wr)
        for spin in (-1, 1):
            assert sp.expand(trace(identity + spin*z, identity, identity + h*beta*z)
                             - norm - spin*beta*odd) == 0
    # The allowed even response stays fixed when mirror currents are exchanged.
    # For an equal mixture their opposite polarization terms cancel exactly.
    upper = sp.Matrix([[-1, 1], [1, 3]])
    metric = sp.diag(1, 3)
    k = sp.symbols("k")
    assert sp.expand((upper-k*metric).det()) == 3*k**2 - 4


def comparisons():
    a = -0.10430
    error = 0.00084
    k = 2/sqrt(3)
    ceiling = (a-1+sqrt((1-a)*(1+3*a)))/2
    minority_limit = -(a+error)/k
    print(f"aSPECT central a {a:.5f}; one-handed upper bound A {ceiling:.6f}")
    print(f"Using a + one reported error: minority fraction below "
          f"{minority_limit:.5f} suffices at zero correction.")
    print(f"Example allowing 5% mirror response: A ≤ {a+error+k*0.05:.6f} "
          "before other errors.")
    mn, mp, me = 939.56542, 938.27209, 0.510999  # MeV
    endpoint = (mn**2 - (mp+me)**2) / (2*mn)
    threshold = ((mn+me)**2 - mp**2) / (2*mp)
    doppler = threshold/endpoint
    beta_threshold = (doppler**2-1)/(doppler**2+1)
    print(f"Free neutron endpoint {endpoint:.6f} MeV; stationary proton threshold "
          f"{threshold:.6f} MeV; limiting head-on speed {beta_threshold:.6f} c.")
    assert endpoint < 0.783 < 1.805 < threshold
    assert 0.68 < beta_threshold < 0.70


if __name__ == "__main__":
    verify_current()
    comparisons()
