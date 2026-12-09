"""Cancel arbitrary joint instantaneous holder work in a stationary source contrast."""
import argparse
from collections import defaultdict
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp

from ..released_source import central_variance, matched_rim, release

HERE = Path(__file__).resolve().parent
# Selected by maximizing the interior energy difference after matching the complete
# rim, exchange and signed-flux readings. These are exploratory design choices.
# Single integers select a sharp input. Tuples select a native contact, one word,
# its partner under the swap, and an even (+1) or odd (−1) exchange outcome.
SELECTION = [
    1, 18, 19, 28, (0, 0, 1, -1), (1, 4, 11, 1), (1, 10, 18, 1),
    (3, 1, 8, 1), (3, 16, 24, -1), (3, 17, 29, 1), (3, 25, 28, 1),
    2, 6, 8, 26, (0, 2, 10, 1), (0, 4, 16, 1), (0, 6, 18, -1),
    (1, 0, 2, -1), (1, 1, 6, 1), (1, 4, 11, -1), (1, 8, 19, 1),
    (1, 21, 26, 1), (3, 0, 4, 1), (3, 2, 11, 1), (3, 16, 24, 1),
]


def holder_matrix_units(words):
    """Compression of the full joint algebra of the four leaves and side fluxes."""
    n = len(words)
    inside = [(stocks[:2], flux[0]) for stocks, flux in words]
    outside = [(stocks[2:], flux[1:]) for stocks, flux in words]
    units = defaultdict(lambda: sp.zeros(n))
    for i in range(n):
        for j in range(n):
            if inside[i] == inside[j] and outside[i] <= outside[j]:
                op = units[outside[i], outside[j]]
                op[i, j] = op[j, i] = 1
    return list(units.values())


def input_operators(swaps):
    n = swaps[0].rows
    states = []
    for setting in SELECTION:
        ket = sp.zeros(n, 1)
        if isinstance(setting, int):
            ket[setting] = 1
        else:
            edge, i, j, sign = setting
            assert i != j and sign in (-1, 1) and swaps[edge][j, i] == 1
            ket[i], ket[j] = 1, sign
        states.append(ket * ket.T / ket.dot(ket))
    return states


def traces(powers, ops):
    entries = [m.todok() for m in ops]
    return sp.Matrix([[sum(a[i, j]*v for (i, j), v in row.items()) for a in powers]
                      for row in entries])


def rank(m):
    return m.to_DM().rank()


def run(run_directory=None):
    if not __debug__:
        raise RuntimeError("Run with scientific assertions enabled")
    nodes, edges, cut = release.archive(run_directory)
    words, terms, swaps, _ = release.chamber(edges)
    n = len(words)
    h = sum(terms, sp.zeros(n))
    m = 18*h
    poly = m.charpoly().as_poly()
    assert poly.gcd(poly.diff()).degree() == 0
    powers = [sp.eye(n)]
    for _ in range(n - 1):
        powers.append(powers[-1]*m)
    gram = traces(powers, powers)
    rim = holder_matrix_units(words)
    odd = [(sp.eye(n) - s)/2 for s in swaps]
    flux = [sp.diag(*[w[1][k] for w in words]) for k in range(len(edges))]
    observed = traces(powers, rim + odd + flux)
    assert len(rim) == 39 and rank(observed[:len(rim), :]) == 21
    assert rank(observed) == 25
    energy, square, sharp_odd = traces(powers, [h, flux[0]**2,
        sum([sp.diag(*p.diagonal()) for p in odd], sp.zeros(n))]).tolist()
    square, energy, sharp_odd = [sp.Matrix([v]) for v in (square, energy, sharp_odd)]
    assert rank(observed.col_join(energy)) == 26
    assert rank(observed.col_join(sharp_odd)) == rank(observed.col_join(sharp_odd).col_join(energy)) == 26

    # On every possible sharp stock word K^# = L(leaves) + 3 F_c/8 - F_c^2/8.
    # The exact identity gives a signed disturbance prediction without stationarity.
    sharp_exchange = sum((sp.diag(*p.diagonal()) for p in odd), sp.zeros(n))
    leaf_score = {}
    for i, (stock, field) in enumerate(words):
        score = sharp_exchange[i, i] + sp.Rational(field[0]**2 - 3*field[0], 8)
        assert leaf_score.setdefault(stock[2:], score) == score

    # Unknowns (c, v) are the coefficients of the stationary operator Q=sum c_j M^j
    # and the input mixture difference. Gram*c=U*v says Q is its exact dephasing.
    inputs = input_operators(swaps)
    U = traces(powers, inputs).T
    system = gram.row_join(-U).col_join(observed.row_join(sp.zeros(observed.rows, U.cols)))
    null = system.to_DM().nullspace().to_Matrix()
    assert null.rows == 1
    coeff = null.T
    coeff /= sum(z for z in coeff[n:,0] if z > 0)
    if (energy*coeff[:n,0])[0] < 0:
        coeff = -coeff
    c, v = coeff[:n,0], coeff[n:,0]
    assert observed*c == sp.zeros(observed.rows,1) and gram*c == U*v
    assert sum(z for z in v if z > 0) == 1 and sum(z for z in v if z < 0) == -1
    delta_energy = (energy*c)[0]
    assert delta_energy == (square*c)[0]/18 > 0
    delta_sharp = delta_energy + (sharp_odd*c)[0]
    assert delta_sharp == -sp.Rational(5, 4)*delta_energy
    # Verify the reduced density directly on independently prepared stationary copies.
    eig, basis = np.linalg.eigh(np.array(h,dtype=float))
    assert min(np.diff(eig)) > 0
    fixture = json.loads((central_variance.six.HERE / "source.json").read_bytes())
    assert fixture["manifest_sha256"] == matched_rim.EXPECTED_SOURCE
    decoder, signals = central_variance.instrument(words, nodes, edges, fixture)
    bins = sorted(decoder)
    rng = np.random.default_rng(20261209269)
    draws = 2**25
    mean, densities, counts = [], [], []
    for sign in (1,-1):
        raw = sum((max(0,float(sign*z))*np.array(q,dtype=float) for z,q in zip(v,inputs)), np.zeros((n,n)))
        rho = basis@np.diag(np.diag(basis.T@raw@basis))@basis.T
        densities.append(rho)
        p = [sum(rho[i,i] for i in range(n) if signals[i]==b) for b in bins]
        bank = rng.multinomial(draws,np.array(p)/sum(p)).tolist()
        mean.append(sum(z*decoder[b] for b,z in zip(bins,bank))/(18*draws))
        counts.append(bank)
    diff = densities[0] - densities[1]
    assert max(abs(np.trace(diff@np.array(o,float))) for o in rim) < 1e-12
    assert abs(np.trace(diff@np.array(h,float)) - float(delta_energy)) < 1e-12
    # Ranged difference of two means: sum of squared widths = 2 L^2/n.
    # Include existing random-time dephasing bound per arm and cumulative
    # 32-bit selector-rounding allowance for the 11/15-way mixtures.
    psize = sum(z>0 for z in map(float,v)), sum(z<0 for z in map(float,v))
    err = (16/18)*(math.sqrt(math.log(200)/draws) + 2*math.sqrt(n)*1e-8 + (sum(psize)-2)/2**32)
    est = float(mean[0] - mean[1])
    assert est-err > 0 and abs(est - float(delta_energy)) < err
    prep_error = math.sqrt(n)*1e-8 + (max(psize)-1)/2**32
    before = matched_rim.booked_counts(words, terms, swaps, densities, delta_energy, prep_error, 20261209275)
    after = matched_rim.booked_counts(words, terms, swaps, [np.diag(rho.diagonal()) for rho in densities],
                                      delta_sharp, prep_error, 20261209276)
    assert before["interval_99"][0] > 0 > after["interval_99"][1]
    return dict(release=fixture["release"], manifest_sha256=matched_rim.EXPECTED_SOURCE,
                enclosure_owners=nodes, cut_contacts=len(cut), joint_holder_matrix_units=len(rim),
                joint_holder_stationary_rank=21, matched_rank=25,
                rank_with_energy=26, rank_with_sharp_odd=26,
                rank_with_energy_and_sharp_odd=26,
                positive_and_negative_selector_counts=psize,
                signed_selector=[dict(setting=s, quota=str(z)) for s,z in zip(SELECTION,v)],
                delta_energy_exact=str(delta_energy), delta_energy=round(float(delta_energy),12),
                delta_squared_flux=round(float(18*delta_energy),12),
                delta_energy_after_sharp=round(float(delta_sharp),12), sharp_to_pre_energy_ratio="-5/4",
                stock_score={",".join(map(str,stock)):str(score) for stock,score in sorted(leaf_score.items())},
                interior_before=before, interior_after=after,
                signed_bins=[str(b) for b in bins], exterior_owner=203, own_mark=5,
                simulated_draws_per_arm=draws, counts=counts, estimate=round(est,12),
                interval_99=[math.floor((est-err)*1e9)/1e9,math.ceil((est+err)*1e9)/1e9])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run-directory", type=Path)
    p.add_argument("--verify",action="store_true")
    args = p.parse_args()
    result = json.loads(json.dumps(run(args.run_directory)))
    if args.verify:
        assert result == json.loads((HERE/"result.json").read_text())
        print("Full joint-holder cancellation, sharp-read limit and exterior counts verified.")
    else:
        print(json.dumps(result,indent=2))
