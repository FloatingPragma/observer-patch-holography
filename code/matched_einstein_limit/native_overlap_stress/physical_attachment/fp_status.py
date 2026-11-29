"""Diagnose small integer-valued BLAS products without changing frozen evidence."""

import argparse
import ctypes
import json
from pathlib import Path
import warnings

import numpy as np
from scipy import sparse

from matched_einstein_limit.native_overlap_stress.spectral_certificate import (
    Compensated,
    certify,
    limbs,
)

HERE = Path(__file__).resolve().parent


def fenv():
    try:
        process = ctypes.CDLL(None)
        clear = process.feclearexcept
        test = process.fetestexcept
        clear.argtypes = [ctypes.c_int]
        clear.restype = ctypes.c_int
        test.argtypes = [ctypes.c_int]
        test.restype = ctypes.c_int
        return clear, test
    except AttributeError:
        return None, None


def exact_product(a, b):
    # The tested matrices have integer entries and tiny dimensions. Python
    # integer arithmetic is independent of the floating BLAS kernel.
    return np.array(
        [
            [
                sum(int(a[k, i]) * int(b[k, j]) for k in range(a.shape[0]))
                for j in range(b.shape[1])
            ]
            for i in range(a.shape[1])
        ],
        dtype=float,
    )


def run():
    clear, test = fenv()
    _, parts = limbs(np.eye(2))
    cases = [
        ("identity_high", parts[0], parts[0]),
        ("zero_limbs", parts[1], parts[1]),
        ("mixed_limbs", parts[0], parts[1]),
        (
            "signed_integers",
            np.array([[8192.0, -8191.0], [7011.0, -2013.0]]),
            np.array([[111.0, -71.0], [8191.0, 0.0]]),
        ),
    ]
    records = []
    for name, a, b in cases:
        assert (
            a.shape[0] * max(float(np.max(abs(a))), 1) * max(float(np.max(abs(b))), 1)
            < 2**53
        )
        expected = exact_product(a, b)
        for primed in (False, True):
            for cleared in (False, True):
                if cleared and clear is None:
                    continue
                if primed:
                    with np.errstate(invalid="ignore"):
                        # This NaN is a separate, discarded operation. It never
                        # enters the finite integer operands below.
                        np.divide(np.array([0.0]), np.array([0.0]))
                clear_result = clear(-1) if cleared else None
                flags_before = test(-1) if test is not None else None
                with warnings.catch_warnings(record=True) as messages:
                    warnings.simplefilter("always", RuntimeWarning)
                    actual = a.T @ b
                flags_after = test(-1) if test is not None else None
                assert np.isfinite(actual).all()
                np.testing.assert_array_equal(actual, expected)
                records.append(
                    {
                        "case": name,
                        "invalid_flag_primed": primed,
                        "fenv_cleared": cleared,
                        "clear_return": clear_result,
                        "raw_flags_before": flags_before,
                        "raw_flags_after": flags_after,
                        "warnings": [str(x.message) for x in messages],
                        "all_outputs_finite": True,
                        "all_outputs_equal_exact_python_integer_product": True,
                    }
                )
    gram_traces = []
    for clear_each in (False, True):
        if clear_each and clear is None:
            continue
        gram = Compensated((2, 2), -np.eye(2))
        pending = []
        for i in range(4):
            for j in range(i, 4):
                if clear_each:
                    clear(-1)
                before = test(-1) if test is not None else None
                with warnings.catch_warnings(record=True) as gram_messages:
                    warnings.simplefilter("always", RuntimeWarning)
                    term = parts[i].T @ parts[j]
                after = test(-1) if test is not None else None
                gram.add(np.ldexp(term, -13 * (i + j + 2)))
                if i != j:
                    gram.add(np.ldexp(term.T, -13 * (i + j + 2)))
                updated = test(-1) if test is not None else None
                pending.append(
                    (
                        i,
                        j,
                        term.copy(),
                        before,
                        after,
                        updated,
                        [str(x.message) for x in gram_messages],
                    )
                )
        for i, j, term, before, after, updated, warning in pending:
            assert np.isfinite(term).all()
            np.testing.assert_array_equal(term, exact_product(parts[i], parts[j]))
            gram_traces.append(
                {
                    "limbs": [i, j],
                    "clear_before_each_product": clear_each,
                    "flags_before": before,
                    "flags_after_product": after,
                    "flags_after_compensated_update": updated,
                    "warnings": warning,
                    "finite_exact_integer_result": True,
                }
            )
        assert gram.norm_bound() < 1e-12
    with warnings.catch_warnings(record=True) as messages:
        warnings.simplefilter("always", RuntimeWarning)
        _, _, cert = certify(
            sparse.diags([2, 6], format="csr", dtype=np.int64),
            np.array([1.0, 3.0]),
            np.eye(2),
        )
    assert (
        cert["orthogonality_F_upper"] < 1e-12
        and cert["spectral_residual_F_upper"] < 1e-12
    )
    try:
        config = np.__config__.show(mode="dicts")
        backend = (
            config.get("Build Dependencies", {})
            .get("blas", {})
            .get("name", "not reported")
        )
    except (TypeError, AttributeError):
        backend = "not reported"
    return {
        "numpy_version": np.__version__,
        "blas_name": backend,
        "limb_products": records,
        "unmodified_gram_update_trace": gram_traces,
        "unmodified_frozen_certificate": {
            "warnings": [str(x.message) for x in messages],
            "all_bound_values_finite": bool(
                all(
                    np.isfinite(cert[k])
                    for k in [
                        "orthogonality_F_upper",
                        "spectral_residual_F_upper",
                        "unitary_generator_error_upper",
                    ]
                )
            ),
            "spectral_bound": cert,
        },
        "interpretation": "Any recorded warning with finite exact-oracle agreement concerns floating exception status, not nonfinite input or an incorrect tested product. The cause of the library status flag is not inferred from this finite test. The frozen source package is unchanged.",
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    # Raw floating flags and warning delivery can vary by process history.
    # This is a diagnostic acquisition, not a byte-identical hardware claim.
    if args.write:
        (HERE / "fp_status.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
