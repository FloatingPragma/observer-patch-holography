"""Exact native block certificate for source-local conserved observables."""

import argparse
import json
from pathlib import Path

import numpy as np
import sympy as sp

from matched_einstein_limit.source_implication.directional_stress import bridge
from matched_einstein_limit.source_implication.directional_stress.translation.measure import (
    blank_h,
)
from .measure import source

HERE = Path(__file__).resolve().parent


def matrix_units():
    return [sp.eye(2)[:, a] * sp.eye(2)[b, :] for a in range(2) for b in range(2)]


def kernel(blocks):
    variables = sp.symbols("b:16")
    b = sp.Matrix(4, 4, variables)
    equations = []
    for m in blocks:
        equations.extend(list(m * b - b * m))
    a, _ = sp.linear_eq_to_matrix(equations, variables)
    basis = a.nullspace()
    assert a.rank() == 15 and len(basis) == 1
    scalar = sp.Matrix(4, 4, basis[0])
    assert scalar == sp.eye(4)
    return {
        "constraint_rank_over_rationals": 15,
        "nullspace_dimension_over_real_or_complex": 1,
        "nullspace_basis_row_major": [int(x) for x in basis[0]],
    }


def run():
    board = bridge.native.iso.pairing.formation.federation(1)
    route = list(map(int, bridge.native.iso.pairing.formation.region(board)))
    _, ks, ds = source()
    rows = {}
    blank = {}
    for charge in (-1, 1):
        sectors = []
        bg = blank_h(board, charge)
        assert np.array_equal(bg.data, bg.data.astype(np.int64))
        for value in bg.tocoo().data:
            assert value == int(value)
        # Its every 4x4 orbital block is a scalar times the head identity.
        bg_orbital = bg[::4, ::4]
        from scipy import sparse

        assert (
            bg - sparse.kron(bg_orbital, sparse.eye(4), format="csr")
        ).count_nonzero() == 0
        blank[str(charge)] = {
            "commutant_dimension": 16,
            "head_operator_unchanged_exactly": True,
        }
        for odd in (False, True):
            h = bridge.native.generator(board, route, charge, odd)
            assert np.array_equal(h.data, h.data.astype(np.int64))
            # All non-scalar orbital blocks are at the two marked contacts.
            blocks = {}
            for i, j, v in zip(
                *[getattr(h.tocoo(), k) for k in ("row", "col", "data")], strict=True
            ):
                key = int(i) // 4, int(j) // 4
                blocks.setdefault(key, np.zeros((4, 4), dtype=np.int64))[
                    int(i) % 4, int(j) % 4
                ] += int(v)
            nonscalar = {
                pair: sp.Matrix(m)
                for pair, m in blocks.items()
                if not np.array_equal(m, np.eye(4, dtype=np.int64) * m[0, 0])
            }
            expected = {
                (a, b) for edge in (route[:2], route[2:]) for a in edge for b in edge
            }
            assert set(nonscalar) == expected
            cert = kernel(list(nonscalar.values()))
            # Check each of the local units is in the native block span plus I.
            # The source scalar part commutes with every candidate reading.
            basis = [sp.eye(4), *nonscalar.values()]
            span = sp.Matrix.hstack(*[m.reshape(16, 1) for m in basis])
            units = [sp.kronecker_product(m, sp.eye(2)) for m in matrix_units()]
            units += [sp.kronecker_product(sp.eye(2), m) for m in matrix_units()]
            for m in units:
                assert span.row_join(m.reshape(16, 1)).rank() == span.rank()
            # A diagnostic of the missing source flow, not a conserved stress.
            k = ks[int(odd)]
            flow2 = sum(
                np.linalg.norm(
                    np.asarray(m, dtype=float) @ k - k @ np.asarray(m, dtype=float)
                )
                ** 2
                for m in nonscalar.values()
            )
            cert.update(
                {
                    "non_scalar_orbital_blocks": {
                        f"{a},{b}": m.tolist() for (a, b), m in nonscalar.items()
                    },
                    "native_modular_current_F_diagnostic": float(np.sqrt(flow2) / 2),
                }
            )
            sectors.append(cert)
        rows[str(charge)] = sectors
    traces = {
        label: [float(np.trace(block).real) for block in d] for label, d in ds.items()
    }
    assert max(map(abs, traces["pairing"])) < 1e-12
    return {
        "changed_law_blank_contacts": blank,
        "construction": "native 80-cell four-head-channel mobile sector, both reversal sectors and charges",
        "native_block_checks": rows,
        "sector_trace_derivatives": traces,
        "head_only_conserved_collar_contrast": "exactly zero when sector traces are fixed",
        "interpretation": "The nonzero collar entropy requires a transported or interaction contribution outside the head-only conserved algebra. This does not exclude a regional stress with flux.",
    }


def normalize(x):
    # SymPy integers are serialized only after the exact checks.
    if isinstance(x, dict):
        return {k: normalize(v) for k, v in x.items()}
    if isinstance(x, list):
        return list(map(normalize, x))
    if isinstance(x, sp.Integer):
        return int(x)
    return x


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    result = normalize(run())
    if args.write:
        (HERE / "commutant.json").write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert result == json.loads((HERE / "commutant.json").read_text())
    print(
        json.dumps(
            {k: v for k, v in result.items() if k != "native_block_checks"}, indent=2
        )
    )
    print("Exact native head-only commutant checks passed")


if __name__ == "__main__":
    main()
