"""Determine which strictly adjacent charged-pair preparations this aperture can hold."""
import argparse
import json
from itertools import permutations
from math import factorial
from pathlib import Path

import sympy as sp


def fixed_exposure(h, separated, source, copied):
    """Enclose both probabilities after one supplied unit of exchange action."""
    n = h.rows
    scale = 10**12
    # Subtracting a scalar removes only a global phase. The Hermitian matrix's
    # largest absolute row sum bounds its spectral norm.
    shifted = h - 12*sp.eye(n)
    norm = max(sum(abs(x) for x in shifted.row(row)) for row in range(n))
    degree = 48
    remainder = norm**(degree+1)/factorial(degree+1)
    if remainder >= sp.Rational(1,10**18):
        raise ValueError("The exponential enclosure is too wide for this aperture.")
    # Work in real arithmetic: real and imaginary parts are alternating even and odd powers.
    term = sp.eye(n)
    real, imag = sp.eye(n), sp.zeros(n)
    for k in range(1,degree+1):
        term = shifted*term/k
        if k % 2:
            imag += (-1)**((k+1)//2)*term
        else:
            real += (-1)**(k//2)*term
    r, i = separated*real, separated*imag
    error = 2*remainder+remainder**2
    def interval(rho):
        approx = (r*rho*r.T+i*rho*i.T).trace()
        return [int(sp.floor((approx-error)*scale)),int(sp.ceiling((approx+error)*scale))]
    return {"exchange_exposure":1,"interval_denominator":scale, "series_degree":degree,
            "intact_separation_interval":interval(source), "copied_separation_interval":interval(copied)}


def dwell_reader(h, separated, source, copied):
    """Integrate all separated terminal effects at unit-mean exponential exposure."""
    n = h.rows
    proj = separated.T*separated
    # Real symmetric part X solves X+[H,[H,X]]=P. Its imaginary part is [H,X].
    pairs = [(r,c) for r in range(n) for c in range(r,n)]
    columns = []
    for r,c in pairs:
        trial = sp.zeros(n)
        trial[r,c] = trial[c,r] = 1
        current = h*trial - trial*h
        image = trial + h*current - current*h
        columns.append(sp.Matrix([image[i,j] for i,j in pairs]))
    entries = sp.Matrix.hstack(*columns).inv(method="DM") * sp.Matrix([proj[i,j] for i,j in pairs])
    real = sp.zeros(n)
    for (r,c), value in zip(pairs, entries, strict=True):
        real[r,c] = real[c,r] = value
    imaginary = h*real - real*h
    if real + h*imaginary - imaginary*h != proj:
        raise ValueError("Integrated observer effect fails the adjoint evolution equation.")
    effect = real + sp.I*imaginary
    # Sylvester's criterion applied over the exact rationals. A real block form
    # duplicates eigenvalues and avoids a numerical threshold on a nearly dark mode.
    block = sp.BlockMatrix([[real,-imaginary],[imaginary,real]]).as_explicit()
    bound = sp.Rational(1,50000)
    lower = block - sp.eye(2*n)*bound
    positive = all(lower[:i,:i].det(method="domain-ge") > 0 for i in range(1,2*n+1))
    for name,rho in (("source",source), ("copied",copied)):
        if not (effect*rho).trace().is_Rational:
            raise ValueError(f"{name} reading did not reduce to a rational probability.")
    return {"minimum_probability_above_1_in_50000": positive,
            "intact_separation_probability": str((effect*source).trace()),
            "copied_separation_probability": str((effect*copied).trace())}


def audit(receipt, field_gain):
    states = sorted(permutations((0, 4, 5)))
    size = len(states)
    if sorted(tuple(row["word"]["stocks"]) for row in receipt["words"]) != states:
        raise ValueError("Incomplete charged-pair word basis.")
    if receipt["ranks"] != [49, 50] or receipt["owners"] != [1557806150, 1557806151, 1557806148]:
        raise ValueError("Wrong addressed source or side contact.")
    if field_gain not in (0, 1):
        raise ValueError("The two bookings use full or zero electric gain.")
    h = sp.zeros(size)
    electric = {}
    for row in receipt["words"]:
        w = tuple(row["word"]["stocks"])
        i = states.index(w)
        location = w.index(5)
        flux = tuple(map(sp.Rational, row["word"]["field"]))
        expected = (sp.Rational(13,17) - 3*int(location == 0),
                    -sp.Rational(38,17) + 3*int(location == 2))
        if flux != expected or len(row["services"]) != 2:
            raise ValueError("The charged holder and the two leaf readings disagree.")
        electric[location] = field_gain * sum(f**2 for f in flux) / 36
        h[i,i] = electric[location]
        for k, service in enumerate(row["services"]):
            swapped = list(w)
            swapped[k:k+2] = w[k:k+2][::-1]
            hop, quiet = service["swap"], service["quiet"]
            charges = {0: 0, 4: 0, 5: -3}
            after_flux = flux[k] + charges[swapped[k]] - charges[w[k]]
            if (service["next"] != swapped or hop["after"] != swapped[k:k+2] or hop["signed_halves"] != 2
                    or (sp.Rational(hop["flux_before"]), sp.Rational(hop["flux_after"])) != (flux[k], after_flux)
                    or (sp.Rational(quiet["flux_before"]), sp.Rational(quiet["flux_after"])) != (flux[k], flux[k])
                    or any(s[flag] is not None for s in (hop, quiet) for flag in ("collar", "coin"))
                    or quiet["after"] != list(w[k:k+2]) or quiet["signed_halves"] != 2):
                raise ValueError("Changed native exchange or ordinary service.")
            h[i,i] += 8*int((w[k] == 0) != (w[k+1] == 0)) + sp.Rational(1,2)
            h[states.index(tuple(swapped)),i] -= sp.Rational(1,2)
    if h != h.T:
        raise ValueError("Asymmetric reciprocal release generator.")
    # The receiver outcomes distinguish the two end charge orders on a separated pair.
    p = sp.eye(size)[[i for i,w in enumerate(states) if w[1] == 0], :]
    saved = sp.Matrix.vstack(p, p*h, p*h*h)
    det = -(electric[0]-electric[1])*(electric[1]-electric[2])/16
    if saved.det() != det:
        raise ValueError("Independent closed-form detector determinant differs.")
    never_separate = sp.Matrix.vstack(*[p*h**k for k in range(size)]).nullspace()
    birth = sp.zeros(size)
    if len(receipt["birth"]) != 4:
        raise ValueError("Incomplete strict birth.")
    for coin in (0, 1):
        beam = sp.zeros(size,1)
        rows = [r for r in receipt["birth"] if r["coin"] == coin]
        if sorted((r["after"], r["signed_halves"], r["collar"], r["flux_before"], r["flux_after"])
                  for r in rows) != [([4, 5], 1, -2, "13/17", "13/17"), ([5, 4], -1, -2, "13/17", "-38/17")]:
            raise ValueError("Missing or repeated source term.")
        for term in rows:
            beam[states.index((*term["after"],0))] = sp.Rational(term["signed_halves"], 2)
        birth += beam * beam.T
    if birth.trace() != 1 or birth.rank() != 1:
        raise ValueError("The retained collar coins disagree on the transported pair.")
    dephased = birth.multiply_elementwise(sp.eye(size))
    def series(rho):
        comm = rho
        coefficients = []
        for k in range(5):
            coefficients.append(str((-sp.I)**k*(p*comm*p.T).trace()/factorial(k)))
            comm = h*comm - comm*h
        return coefficients
    return {
        "energy_unit": "common commissioned material and c4 exchange units",
        "electric_energies_by_lower_holder": [str(electric[i]) for i in range(3)],
        "separation_ranks_through_order_two": [sp.Matrix.vstack(*[p*h**j for j in range(k)]).rank()
                                                for k in range(1,4)],
        "detector_determinant": str(saved.det()),
        "permanently_adjacent_dimension": len(never_separate),
        "fixed_exposure": fixed_exposure(h,p,birth,dephased),
        "unit_mean_exponential_exposure": dwell_reader(h, p, birth, dephased),
        "source_separation_taylor_through_order_four": series(birth),
        "copied_charge_separation_taylor_through_order_four": series(dephased),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("words", type=Path)
    args = cli.parse_args()
    record = json.loads(args.words.read_text(encoding="utf-8"))
    print(json.dumps({arm:audit(record, gain) for arm,gain in (("printed",1),("no_field_energy",0))}, indent=2))
