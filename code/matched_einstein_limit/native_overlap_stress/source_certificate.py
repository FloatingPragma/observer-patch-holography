"""Ordinary/held-collar comparisons on the certified native source enclosure."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp
from mpmath import iv

from matched_einstein_limit.source_implication.action_response.measure import (
    source_jets,
)
from matched_einstein_limit.source_implication.common_front import certificate as front
from .measure import HERE, WINDOWS, source


def endpoints(x):
    # Outward decimal guard exceeds binary64 endpoint conversion error here.
    return [
        math.floor(float(x.a) * 1e12) / 1e12 - 1e-12,
        math.ceil(float(x.b) * 1e12) / 1e12 + 1e-12,
    ]


def reference_log_certificate():
    """Enclose exp(-K) by interval Taylor sums, then use log Lipschitzness."""
    x, reading, _ = source()
    eye = [[iv.mpc(int(i == j)) for j in range(4)] for i in range(4)]
    output = []
    exact_states = [
        sp.Matrix(
            [
                [
                    sp.Rational(float(z.real)) + sp.I * sp.Rational(float(z.imag))
                    for z in row
                ]
                for row in block
            ]
        )
        for block in x
    ]
    exact_states = [(block + block.H) / 2 for block in exact_states]
    trace = sum(block.trace() for block in exact_states)
    exact_states = [block / trace for block in exact_states]

    def complex_interval(z):
        real, imag = z.as_real_imag()
        return iv.mpc(
            iv.mpf(int(real.p)) / int(real.q), iv.mpf(int(imag.p)) / int(imag.q)
        )

    for exact, k in zip(exact_states, reading, strict=True):
        h = (k + k.conj().T) / 2
        assert np.array_equal(h, h.conj().T)
        assert all(
            (exact - sp.Rational("0.019") * sp.eye(4))[:j, :j].det() > 0
            for j in range(1, 5)
        )
        generator = [[iv.mpc(-float(z.real), -float(z.imag)) for z in row] for row in h]
        assert max(sum(abs(z) for z in row).b for row in generator) < 8
        term = [row[:] for row in eye]
        total = [row[:] for row in eye]
        for order in range(1, 81):
            term = [
                [
                    sum(term[i][j] * generator[j][k] for j in range(4)) / order
                    for k in range(4)
                ]
                for i in range(4)
            ]
            total = [[total[i][j] + term[i][j] for j in range(4)] for i in range(4)]
        tail = iv.mpf(3) ** 8 * iv.mpf(8) ** 81 / math.factorial(81)
        residual = iv.sqrt(
            sum(
                (abs(total[i][j] - complex_interval(exact[i, j])) + tail) ** 2
                for i in range(4)
                for j in range(4)
            )
        )
        log_error = residual / (iv.mpf("0.019") - residual)
        assert log_error.b < iv.mpf("1e-10")
        output.append(
            {
                "exponential_residual_F_upper": float(residual.b),
                "log_operator_error_upper": float(log_error.b),
                "matrix_log_allowance_verified": 1e-10,
            }
        )
    return output


def run():
    iv.dps = 40
    log_certificate = reference_log_certificate()
    prepared = front.inputs()
    meta = json.loads((HERE / "results.json").read_text())
    root = HERE.parent / "source_implication"
    certificate = root / "full_algebra/certificate.json"
    cert = json.loads(certificate.read_text())
    so = iv.mpf(cert["signed_transfers"]["ordinary_entropy"].strip("[]").split(","))
    sc = iv.mpf(cert["signed_transfers"]["pairing_entropy"].strip("[]").split(","))
    r = iv.mpf("0.0000002")
    # The independently enclosed smallest full-head eigenvalue exceeds.019.
    log_error = r / (iv.mpf(".019") - r) + iv.mpf("1e-10")
    rows = {}
    with np.load(HERE / "effects.npz") as data:
        for q in (-1, 1):
            records = []
            for j in range(1, len(WINDOWS)):
                effects = data[str(q)][j, :, 0]
                jets = source_jets(effects, prepared)
                reading = meta["result"]["tracers"][str(q)][j]
                e = max(
                    x["operator_norm_error_upper"]
                    for x in reading["finite_window_error_budgets"]
                )
                e = iv.mpf(e) * (1 + iv.mpf("1e-12")) + log_error
                # Each direction is a difference of normalized states plus a
                # unitary rotation of trace-norm speed<=1. Registered angle
                # bounds give2+997 and2+297, independently of the center.
                qo = jets["ordinary"] + iv.mpf([-1, 1]) * 999 * e
                qc = jets["pairing"] + iv.mpf([-1, 1]) * 299 * e
                cross = so * qc - sc * qo
                assert not cross.a <= 0 <= cross.b, (
                    "The proposed conserved reading is not separated from the source criterion"
                )
                records.append(
                    {
                        "window": WINDOWS[j],
                        "ordinary_reading_slope": endpoints(qo),
                        "pairing_reading_slope": endpoints(qc),
                        "common_gain_cross_residual": endpoints(cross),
                        "source_assignment": "excluded for this finite waiting average",
                        "finite_window_operator_error_upper": float(e.b),
                        "native_reference_log_error_upper": float(log_error.b),
                    }
                )
            rows[str(q)] = records
    inputs = [
        Path(__file__),
        HERE / "measure.py",
        HERE / "spectral_certificate.py",
        HERE / "results.json",
        HERE / "effects.npz",
        Path(front.__file__),
        root / "action_response/measure.py",
        certificate,
        root / "full_algebra/native_precision.py",
        root / "signed_transfers.json",
    ]
    return {
        "scope": "certified stationary-source neighborhood, exact source directions and volume adjustment, finite windows only",
        "numerical_hypotheses": "IEEE binary64 limb arithmetic; absolute complex sinc/exp evaluation error<=1e-13, as declared in results.json",
        "reference_log_interval_certificates": log_certificate,
        "source_HS_radius": 2e-7,
        "minimum_reference_eigenvalue_lower": 0.019,
        "source_direction_trace_norm_upper": {"ordinary": 999, "pairing": 299},
        "tracers": rows,
        "sha256": {
            str(p.relative_to(HERE.parents[2])): hashlib.sha256(
                p.read_bytes()
            ).hexdigest()
            for p in inputs
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        (HERE / "source_certificate.json").write_text(
            json.dumps(result, indent=2) + "\n"
        )
    else:
        assert result == json.loads((HERE / "source_certificate.json").read_text())
    print(
        json.dumps(
            {q: records[-1] for q, records in result["tracers"].items()}, indent=2
        )
    )
    print(
        "Finite-window source identification excluded with reference and preparation uncertainty"
    )


if __name__ == "__main__":
    main()
