"""Source-local complete entropy bound for the rare receiving branch."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp
from mpmath import iv

from . import experiment as work

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]


def high(x):
    value = float(x.b)
    return math.nextafter(value + abs(value) * 1e-12 + 1e-290, math.inf)


def run():
    iv.dps = 60
    meter_path = work.generate.HERE / "meter.json"
    native = json.loads(meter_path.read_text())
    source_path = HERE.parent / "modular_score/results.json"
    source = json.loads(source_path.read_text())
    _, _, _, _, radius = work.prior.front.inputs()
    relative = work.local.rational_iv(
        (radius + sp.Rational("1e-12")) / sp.Rational(".019")
    )
    board = work.bridge.native.iso.pairing.formation.federation(1)
    route = work.bridge.native.iso.pairing.formation.region(board)
    tail = (iv.mpf(4095) / 4096) ** 262144
    rows = []
    for b in (0, 1):
        h = work.bridge.native.generator(board, route, -1, bool(b))
        rr, ii, exact = work.fixed_flight(h)
        receiving = slice(144, 192)
        trace = sp.Rational(
            sum(int(v) ** 2 for v in rr[receiving].flat)
            + sum(int(v) ** 2 for v in ii[receiving].flat),
            2 ** (2 * work.BITS),
        )
        root = iv.sqrt(work.local.rational_iv(trace))
        ee = exact["full_four_column_operator_error_upper"]
        mass_upper = (root + ee) ** 2
        mass_lower = (root - ee) ** 2
        c = json.loads((work.generate.HERE / "calibration.json").read_text())[
            "sectors"
        ][f"-1/{b}"]["spectral_certificate"]
        u = 2.0**-53
        delta = (
            0.25 * c["unitary_generator_error_upper"]
            + 16 * c["orthogonality_F_upper"]
            + 1024 * u * 3840
            + 16 * u * c["eigenvalue_abs_upper"] * 0.25
            + 2e-12
        )
        base = source["native_error_budgets"]["active"][b]["output_head_HS_error_upper"]
        input_error = 2 * (root + ee) * delta + delta * delta
        error = base * (root + ee + delta) ** 2 + input_error
        r = work.generate.decode(
            native["sources"]["reference"][str(b)]["receiving"]["final_head_density"]
        )
        rational = sp.Matrix(
            4,
            4,
            lambda i, j: sp.Rational(float(r[i, j].real))
            + sp.I * sp.Rational(float(r[i, j].imag)),
        )
        floor = sp.Rational("2e-9" if b == 0 else "5e-10")
        margin = floor + sp.Rational(str(float(error.b))) + sp.Rational("1e-15")
        a = rational - margin * sp.eye(4)
        assert all(a[:j, :j].det() > 0 for j in range(1, 5))
        head_floor = work.local.rational_iv(floor) * (1 - relative)
        ref = native["sources"]["reference"][str(b)]["receiving"]
        outside = (
            ref["branch_mass"] - float(np.trace(r).real) - ref["cutoff_probability"]
        )
        outside_error = input_error + 2 * error + iv.mpf("1e-12")
        assert outside_error.b < outside / 2
        outside_floor = iv.mpf(outside / 2) * (1 - relative)
        lognorm = max(high(-iv.log(head_floor)), high(-iv.log(outside_floor)))
        coefficient = mass_upper * lognorm / 2
        rows.append(
            dict(
                source_operator_norm_entropy_coefficient=high(coefficient),
                receiving_map_trace_upper=high(mass_upper),
                receiving_map_trace_lower=math.nextafter(
                    float(mass_lower.a), -math.inf
                ),
                receiving_input_operator_error_upper=delta,
                conditional_head_HS_error_upper=high(error),
                reference_head_eigenvalue_lower=float(head_floor.a),
                reference_outside_probability_lower=float(outside_floor.a),
                reference_log_operator_norm_upper=lognorm,
                exact_flight_certificate=exact,
            )
        )
    overflow = (
        2
        * tail
        * (
            -iv.log(
                tail
                * iv.mpf(".019")
                * min(row["receiving_map_trace_lower"] for row in rows)
            )
        )
    )
    files = [
        Path(__file__),
        HERE / "experiment.py",
        meter_path,
        work.generate.HERE / "calibration.json",
        source_path,
    ]
    return dict(
        scope="Complete receiving-flag entropy contribution on the same channel, with source-local norm and independently certified native reference support; no outcome is postselected.",
        bound="For direction D, rare entropy derivative magnitude<=sum_b c_b*||D_b||op + c_over*sum_b||D_b||1. The fair bank factor1/2 is already in c_b.",
        sectors=rows,
        overflow_per_source_trace_norm_upper=high(overflow),
        numerical_assumptions="Inherited IEEE basic arithmetic and geometric-kernel absolute library allowance1e-12. Input-map dense products have inner lengths3840/48, at most4 source columns and receiver Frobenius norm<=sqrt48; the1024*u*3840 allowance encloses their normwise forward error, plus certified polar, phase and quarter-time generator errors.",
        source_hashes={
            str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in files
        },
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        (HERE / "rare.json").write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n"
        )
    else:
        assert json.loads((HERE / "rare.json").read_text()) == result
    print(json.dumps(result, indent=2))
    print("Source-local complete receiving entropy enclosure verified")


if __name__ == "__main__":
    main()
