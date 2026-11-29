"""Uniform native action span on the calibrated eighty-cell source."""

import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp
from mpmath import iv
from scipy import sparse

from matched_einstein_limit.native_common_geometry.metric_test import generate
from matched_einstein_limit.native_overlap_stress.physical_attachment import (
    regional_records as prior,
)
from matched_einstein_limit.native_overlap_stress.physical_attachment.strain_work import (
    experiment as local,
)
from matched_einstein_limit.source_implication.directional_stress import bridge

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[4]
BITS = 160
BASE = 2**30
WIDTH = 8
ORDER = 64


def times(h, digits):
    out = np.empty_like(digits)
    carry = np.zeros(digits.shape[1:], dtype=np.int64)
    for k in range(WIDTH):
        value = h @ digits[k] + carry
        out[k] = value if k == WIDTH - 1 else value & (BASE - 1)
        carry = value >> 30
    assert np.max(abs(out[-1])) <= 1
    return out


def divide(digits, denominator):
    out = np.empty_like(digits)
    remainder = np.zeros(digits.shape[1:], dtype=np.int64)
    assert denominator * BASE < 2**62
    for k in reversed(range(WIDTH)):
        value = remainder * BASE + digits[k]
        out[k] = value // denominator
        remainder = value % denominator
    return out


def add(total, term, sign):
    out = np.empty_like(total)
    carry = np.zeros(total.shape[1:], dtype=np.int64)
    for k in range(WIDTH):
        value = total[k] + sign * term[k] + carry
        out[k] = value if k == WIDTH - 1 else value & (BASE - 1)
        carry = value >> 30
    assert np.max(abs(out[-1])) <= 1
    return out


def integers(digits):
    out = np.zeros(digits.shape[1:], dtype=object)
    for k in reversed(range(WIDTH)):
        out = out * BASE + digits[k].astype(object)
    return out


def fixed_flight(h):
    assert np.array_equal(h.data, h.data.astype(np.int64))
    h = h.astype(np.int64)
    assert (h - h.T).count_nonzero() == 0
    row = int(abs(h).sum(axis=1).max())
    assert row < 64 and row * (BASE + 1) < 2**62
    term = np.zeros((WIDTH, h.shape[0], 4), dtype=np.int64)
    for k in range(WIDTH):
        term[k, 20:24] = ((2**BITS >> (30 * k)) & (BASE - 1)) * np.eye(
            4, dtype=np.int64
        )
    real = np.zeros_like(term)
    imag = np.zeros_like(term)
    for order in range(ORDER + 1):
        if order % 2 == 0:
            real = add(real, term, (-1) ** (order // 2))
        else:
            imag = add(imag, term, -((-1) ** ((order - 1) // 2)))
        if order < ORDER:
            term = divide(times(h, term), 8 * (order + 1))
    r = sp.Rational(row, 8)
    exponential = 3 ** math.ceil(r)
    tail = local.rational_iv(exponential * r ** (ORDER + 1) / math.factorial(ORDER + 1))
    rounding = local.rational_iv(sp.Rational(ORDER * 124 * exponential, 2**BITS))
    error = tail + rounding
    assert error.b < iv.mpf("1e-39")
    return (
        integers(real),
        integers(imag),
        dict(
            integer_bits=BITS,
            limb_bits=30,
            limb_count=WIDTH,
            degree=ORDER,
            twice_H_row_sum=row,
            full_four_column_operator_error_upper=float(error.b),
        ),
    )


def apply_integer(op, values):
    op = op.tocsr()
    out = np.empty(values.shape, dtype=object)
    for j in range(op.shape[0]):
        ii = op.indices[op.indptr[j] : op.indptr[j + 1]]
        vv = op.data[op.indptr[j] : op.indptr[j + 1]]
        for k in range(4):
            out[j, k] = sum(
                int(v) * values[int(i), k] for i, v in zip(ii, vv, strict=True)
            )
    return out


def action_effect(op, real, imag):
    # op is2 times the physical action observable.
    rr = apply_integer(op, real)
    ri = apply_integer(op, imag)
    a = real.T @ rr + imag.T @ ri
    b = real.T @ ri - imag.T @ rr
    out = sp.Matrix(
        4,
        4,
        lambda i, j: sp.Rational(int(a[i, j]), 2 ** (2 * BITS + 1))
        + sp.I * sp.Rational(int(b[i, j]), 2 ** (2 * BITS + 1)),
    )
    assert out == out.conjugate().T
    return out


def exact_actions():
    board = bridge.native.iso.pairing.formation.federation(1)
    route = bridge.native.iso.pairing.formation.region(board)
    effects = {"exchange": [], "site": [], "contact_diagonal": [], "all_contacts": []}
    certs = []
    for odd in (False, True):
        h = bridge.native.generator(board, route, -1, odd)
        real, imag, cert = fixed_flight(h)
        coo = h.tocoo()
        mask = coo.row // 4 != coo.col // 4
        t = sparse.csr_matrix(
            (coo.data[mask], (coo.row[mask], coo.col[mask])),
            shape=h.shape,
            dtype=np.int64,
        )
        site = sparse.diags(
            np.repeat(-16 * (6 - board.degree), 4), format="csr", dtype=np.int64
        )
        cells = bridge.operators(board, route, -1, odd)
        complete = bridge.masked(cells, range(board.cells)) + bridge.bridges(
            board, board.external
        )
        delta = complete - h
        offset = int(delta.diagonal()[0])
        assert (
            delta - offset * sparse.eye(h.shape[0], dtype=np.int64)
        ).count_nonzero() == 0
        np.testing.assert_array_equal(
            h[20:24, 20:24].toarray(), -4 * np.eye(4, dtype=np.int64)
        )
        te = action_effect(t, real, imag)
        ve = action_effect(site, real, imag)
        # Exact conservation: U*HU has launch compression H55=-2I.
        total = (-2 + sp.Rational(offset, 2)) * sp.eye(4)
        be = total - ve
        ae = be - te
        for name, value in (
            ("exchange", te),
            ("site", ve),
            ("all_contacts", be),
            ("contact_diagonal", ae),
        ):
            effects[name].append(value)
        certs.append(
            dict(
                **cert,
                physical_reference_offset=sp.Rational(offset, 2).__str__(),
                exchange_norm_upper=float(abs(t).sum(axis=1).max() / 2),
                site_norm_upper=8,
            )
        )
    return effects, certs


def hash_file(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def score_inputs():
    return [
        Path(__file__),
        HERE / "DESIGN.md",
        HERE.parent / "modular_score/results.json",
        Path(generate.__file__),
        Path(prior.__file__),
        Path(bridge.native.generator.__code__.co_filename),
    ]


def score_effects(write):
    path = HERE / "score_effects.json"
    if not write:
        saved = json.loads(path.read_text())
        assert all(hash_file(ROOT / p) == h for p, h in saved["source_hashes"].items())
        return [generate.decode(e) for e in saved["effects"]], saved
    source = json.loads((HERE.parent / "modular_score/results.json").read_text())
    board = bridge.native.iso.pairing.formation.federation(1)
    route = bridge.native.iso.pairing.formation.region(board)
    effects = []
    rows = []
    for b in (0, 1):
        energy, v, cert = generate.eigensystem(-1, b, board, route)
        kernel, _, tail, _ = generate.geometric_kernel(energy, 12)
        v5 = v[20:24]
        wave = np.exp(-0.25j * energy)[:, None] * v5.T
        receiver = v[144:192]
        rw = receiver.T @ (receiver @ wave)
        out = np.zeros((4, 4), complex)
        bound = 0.0
        base = source["native_error_budgets"]["active"][b]
        for bank, w in ((0, wave), (1, wave - rw)):
            spec = source["active_reference_scores"][f"{bank}/{b}"]
            k = generate.decode(spec["K"])
            outside = -math.log(spec["outside"])
            target = k - outside * np.eye(4)
            c = ((v5.T @ target) @ v5) * kernel
            out += (w.conj().T @ (c @ w) + outside * (1 - tail) * (w.conj().T @ w)) / 2
            bound += (
                base["output_head_HS_error_upper"] * np.linalg.norm(target)
                + abs(outside) * base["short_flag_probability_error_upper"]
            ) / 2
            del c
        out = (out + out.conj().T) / 2
        effects.append(out)
        rows.append(
            dict(
                spectral_certificate=cert,
                source_effect_operator_error_upper=float(bound + 1e-10),
            )
        )
    saved = dict(
        effects=[generate.encode(e) for e in effects],
        sectors=rows,
        source_hashes={str(p.relative_to(ROOT)): hash_file(p) for p in score_inputs()},
    )
    path.write_text(json.dumps(saved, indent=2, allow_nan=False) + "\n")
    return effects, saved


def pair(effects, direction):
    return sum(local.trace_pair(e, d) for e, d in zip(effects, direction, strict=True))


def axes():
    p = [
        sp.eye(2),
        sp.Matrix([[0, 1], [1, 0]]),
        sp.Matrix([[0, -sp.I], [sp.I, 0]]),
        sp.diag(1, -1),
    ]
    return [sp.kronecker_product(a, b) / 2 for a in p for b in p]


def run(write):
    iv.dps = 60
    effects, certs = exact_actions()
    score, score_meta = score_effects(write)
    source = json.loads((HERE.parent / "modular_score/results.json").read_text())
    x, _, _, _, r = prior.front.inputs()
    r += sp.Rational("1e-12")
    allx = sum(x, sp.zeros(4))
    right = local.partial(allx, False)
    collar = [sp.kronecker_product(local.partial(v, True), right) - v for v in x]
    ordinary = [allx / 2 - v for v in x]
    e = [sp.zeros(4), sp.eye(4)]
    basis = axes()
    controls = [[-sp.eye(4) / 4, sp.eye(4) / 4]]
    names = ["parity_energy"]
    for b in (0, 1):
        for a in (1, 2, 3, 4, 8, 12):
            own = [sp.zeros(4), sp.zeros(4)]
            own[b] = basis[a]
            controls.append(own)
            names.append(f"parity{b}_one_head_axis{a}")
    actions = [effects["exchange"], effects["site"], e]
    matrix = sp.Matrix([[pair(action, d) for action in actions] for d in controls])
    normalized = np.asarray(matrix, dtype=float)
    scales = np.max(abs(normalized), axis=0)
    search = normalized / scales
    selected = max(
        itertools.combinations(range(len(controls)), 3),
        key=lambda rows: abs(np.linalg.det(search[list(rows)])),
    )
    cal = matrix[list(selected), :]
    assert cal.det() != 0
    m = np.array(
        [
            sum(
                np.trace(me @ np.array(d, dtype=complex)).real
                for me, d in zip(score, dd, strict=True)
            )
            for dd in controls
        ]
    )
    weights = np.asarray(cal.inv(), dtype=float) @ m[list(selected)]
    residual = m - normalized @ weights
    exactscore = {
        "ordinary_dephased": float(
            sum(
                np.trace(me @ np.array(d, dtype=complex)).real
                for me, d in zip(score, ordinary, strict=True)
            )
        ),
        "collar_product": float(
            sum(
                np.trace(me @ np.array(d, dtype=complex)).real
                for me, d in zip(score, collar, strict=True)
            )
        ),
    }
    response = {
        name: {
            label: float(pair(action, d))
            for label, d in (
                ("ordinary_dephased", ordinary),
                ("collar_product", collar),
            )
        }
        for name, action in effects.items()
    }
    energy = float(pair(e, ordinary))
    return dict(
        scope="Same80-cell source, sharp vacancy launch5, quarter-time global native action observables and frozen complete-output score.",
        finite_identity="For common exchange/contact-diagonal/site/parked coefficients, the normalized source response lies in span{exchange,site,P_odd}. Conservation compresses total excitation action to scalar launch energy; every fully uniform total-action collar response is exactly0.",
        certificates=certs,
        action_responses=response,
        parked_ordinary_response=energy,
        frozen_score_responses=exactscore,
        complete_collar_entropy_interval=source["active"]["collar_product"]["total"][
            "native_entropy_component_interval"
        ],
        ordinary_controls=names,
        ordinary_action_response_matrix=normalized.tolist(),
        ordinary_score_response=m.tolist(),
        calibration_indices=list(selected),
        calibration_weights=weights.tolist(),
        ordinary_held_residuals=residual.tolist(),
        largest_ordinary_residual=float(np.max(abs(residual))),
        held_collar_prediction=float(
            sum(
                w * pair(action, collar)
                for w, action in zip(weights, actions, strict=True)
            )
        ),
        score_effect_operator_errors=[
            v["source_effect_operator_error_upper"] for v in score_meta["sectors"]
        ],
        source_hashes={
            str(p.relative_to(ROOT)): hash_file(p)
            for p in [
                *score_inputs(),
                HERE / "score_effects.json",
                Path(local.__file__),
                Path(bridge.__file__),
            ]
        },
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run(args.write)
    if args.write:
        (HERE / "results.json").write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n"
        )
    else:
        assert json.loads((HERE / "results.json").read_text()) == result
    print(json.dumps(result, indent=2))
    print("Uniform native action/source span replay verified")


if __name__ == "__main__":
    main()
