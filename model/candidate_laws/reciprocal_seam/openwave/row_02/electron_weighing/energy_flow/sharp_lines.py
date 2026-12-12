"""Second moments of the energy current on individually filtered charged guide lines."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import sympy as sp

from . import measure


HERE = Path(__file__).parent
M = sp.Symbol("M")
GAPS = (sp.S.Zero, 1-sp.sqrt(3)/2, sp.Rational(1, 2), sp.S.One,
        sp.Rational(3, 2), 1+sp.sqrt(3)/2)
INPUTS = (0, 2, 3, 4)
PROBE_SCALE = 64


def spectral_vectors(hamiltonian):
    """Unnormalized standing modes, including both irrational output lines."""
    modes = []
    for gap in GAPS:
        v = [sp.S.One, 1-2*gap]
        for _ in range(4):
            v.append(sp.expand((2-2*gap)*v[-1] - v[-2]))
        u = sp.Matrix(v)
        assert (hamiltonian*u - gap*u).applyfunc(sp.expand).is_zero_matrix
        modes.append(u)
    return modes


def observe(modes, position, bond_moment):
    """Terminal strengths of three calibrated success filters and their refused weights."""
    for probe in (position, bond_moment, position + bond_moment):
        # A Hermitian matrix's spectral norm is bounded by the maximum absolute
        # row sum. This makes I - K†K positive for K = probe / PROBE_SCALE on
        # every input, including superpositions outside the four filtered lines.
        assert probe.is_hermitian
        assert max(sum(abs(entry) for entry in row) for row in probe.tolist()) <= PROBE_SCALE
    out = {}
    norms = [sp.expand(v.dot(v)) for v in modes]
    for k in INPUTS:
        rows = []
        squares = sp.S.Zero
        for ell, gap in enumerate(GAPS):
            denominator = norms[k]*norms[ell]*PROBE_SCALE**2
            x = sp.expand(modes[ell].dot(position*modes[k]))
            b = sp.expand(modes[ell].dot(bond_moment*modes[k]))
            ports = [sp.radsimp(sp.expand(value**2)/denominator).expand() for value in (x, b, x+b)]
            # Polarization recovers the interference term, including its sign.
            xx, bb, joint = ports
            strength = PROBE_SCALE**2 * (M**2*xx + M*(joint-xx-bb) + bb)
            squares += (gap-GAPS[k])**2 * strength
            rows.append(ports)
        squares = sp.factor(sp.expand(squares))
        refused = [sp.simplify(1 - sum(row[i] for row in rows)) for i in range(3)]
        for p in [*refused, *(p for row in rows for p in row)]:
            assert p.is_nonnegative
        out[k] = {"spectral_ports": rows, "refused": refused,
                  "squared_current_coefficients": sp.Poly(squares, M).all_coeffs()}
    return out


def shell_comparison(lines):
    """Compare k=2,3 then test k=4 at every admissible positive training fit."""
    speeds = {}
    for k in (2, 3, 4):
        coeffs = lines[k]["squared_current_coefficients"]
        second = sp.Poly.from_list(coeffs, M).as_expr()
        speeds[k] = second / (GAPS[k]*(2*M+GAPS[k]))

    def equal_speed(k):
        numerator = sp.together(speeds[2] - speeds[k]).as_numer_denom()[0]
        p = sp.Poly(numerator, M).primitive()[1]
        return p * sp.sign(p.LC())

    train, held = equal_speed(3), equal_speed(4)
    common = sp.gcd(train, held)
    fits = []
    for (lo, hi), _ in train.intervals(eps=sp.Rational(1, 10**12)):
        if lo > 0:
            mid = (lo + hi)/2
            fits.append({"rest_interval": [str(lo), str(hi)],
                         "speed_squared_at_midpoint": [round(float(speeds[k].subs(M, mid)), 9)
                                                       for k in (2, 3, 4)]})
    return {"training_polynomial": train.all_coeffs(), "held_polynomial": held.all_coeffs(),
            "gcd": common.all_coeffs(), "positive_training_fits": fits}


def run():
    source = (HERE.parent / "free_scale/words.json").read_text(encoding="utf-8")
    words = json.loads(source)
    path = words["path"]
    assert len(set(path)) == len(path) == 6
    fields = [[sp.Rational(f)**2 for f in w["field"]] for w in words["balanced"]["words"]]
    assert all(f == fields[0] for f in fields)
    bonds = measure.projectors(6)
    energy = sum(bonds, sp.zeros(6))
    position = sp.diag(*range(6))
    bond_moment = sum(((j+sp.S.Half)*h for j, h in enumerate(bonds)), sp.zeros(6))
    # Read the six local load contrasts, including the closing bond of the rim.
    endpoints = [(i, (i+1) % 6) for i in range(6)]
    load_moment = []
    for w in words["balanced"]["words"]:
        loads = [int(w["stocks"][words["sites"].index(x)] != 0) for x in path]
        contrasts = [8*(loads[i]-loads[j])**2 for i, j in endpoints]
        assert sum(contrasts) == 16
        load_moment.append(sum(sp.Rational(i+j, 2)*c for (i, j), c in zip(endpoints, contrasts)))
    modes = spectral_vectors(energy)
    panels = {}
    for name, shift in (("holder", sp.zeros(6)), ("midpoint", sp.diag(*load_moment) - 16*position)):
        lines = observe(modes, position, bond_moment + shift)
        panels[name] = {"lines": lines, "shell": shell_comparison(lines)}
    return {"run": words["run"], "manifest_sha256": words["manifest_sha256"],
            "preparation_sha256_lf": sha256(source.encode()).hexdigest(),
            "source": words["source_owners"], "holders": path, "frequency_gaps": GAPS,
            "input_lines": INPUTS, "output_lines": list(range(6)), "probe_scale": PROBE_SCALE,
            "probe_order": ["X", "B", "X+B"], "panels": panels}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify", action="store_true")
    mode.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = json.dumps(run(), default=str, indent=2) + "\n"
    target = HERE / "sharp_lines.json"
    if args.write:
        target.write_text(receipt, encoding="utf-8")
    elif json.loads(receipt) != json.loads(target.read_text(encoding="utf-8")):
        raise SystemExit("Sharp line strengths differ from the deposited predictions")
