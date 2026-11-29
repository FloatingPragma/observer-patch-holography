"""Certify a ball-weighted native energy test against the recorded entropy intervals."""

import argparse
import json
import math
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.optimize import linprog
from scipy.sparse.csgraph import shortest_path

from matched_einstein_limit.native_overlap_stress.physical_attachment.uniform_work import (
    calibration,
)


HERE = Path(__file__).resolve().parent
WORK = calibration.work
BRIDGE = WORK.bridge
DEGREE = 192
AXES = (1, 2, 3, 4, 8, 12)


def exact_flight(h):
    """Taylor polynomial in native integer 2H, with one exact denominator."""
    assert np.issubdtype(h.dtype, np.integer)
    assert (h - h.T).count_nonzero() == 0
    row_sum = int(abs(h).sum(axis=1).max())
    columns = []
    counts = np.diff(h.indptr)
    for slot in range(max(counts)):
        rows = np.flatnonzero(counts > slot)
        at = h.indptr[rows] + slot
        columns.append((rows, h.indices[at], h.data[at, None].astype(object)))
    power = np.zeros((h.shape[0], 4), dtype=object)
    power[20:24] = np.eye(4, dtype=int)
    real = power.copy()
    imag = np.zeros_like(real)
    denominator = 1
    for k in range(1, DEGREE + 1):
        product = np.zeros_like(power)
        for rows, indices, entries in columns:
            product[rows] += entries * power[indices]
        power = product
        factor = 8 * k
        real *= factor
        imag *= factor
        denominator *= factor
        component = imag if k % 2 else real
        component += (-1 if k % 4 in (1, 2) else 1) * power
    # ||exp(-ih/8)J - P_N J|| <= exp(r) r^(N+1)/(N+1)!.
    radius = Q(row_sum, 8)
    tail = 3 ** math.ceil(radius) * radius ** (DEGREE + 1) / math.factorial(DEGREE + 1)
    assert tail < Q(1, 10**165)
    return real, imag, denominator, tail


def gram(a, b):
    ar, ai = a
    br, bi = b
    return ar.T @ br + ai.T @ bi, ar.T @ bi - ai.T @ br


def cell_meters(board, route, odd):
    """Return integer responses on six ordinary tangents, denominator and error."""
    h = BRIDGE.native.generator(board, route, -1, odd).tocsr()
    blocks = BRIDGE.operators(board, route, -1, odd)
    external = BRIDGE.bridges(board, board.external)
    complete = BRIDGE.masked(blocks, range(board.cells)) + external
    identity = sparse.eye(h.shape[0], dtype=np.int64, format="csr")
    assert (complete - h - 73 * identity).count_nonzero() == 0
    np.testing.assert_array_equal(h[20:24, 20:24].toarray(), -4 * np.eye(4))
    re, im, den, tail = exact_flight(h)
    # Each matrix below represents four times physical energy before pullback.
    real = np.zeros((board.cells, 4, 4), dtype=object)
    imag = np.zeros_like(real)
    for c, op in enumerate(blocks):
        sl = slice(48 * c, 48 * (c + 1))
        a = re[sl], im[sl]
        r, i = gram(a, (op @ a[0], op @ a[1]))
        real[c], imag[c] = 2 * r, 2 * i
    for u, v in board.external:
        a = re[4 * u : 4 * u + 4], im[4 * u : 4 * u + 4]
        b = re[4 * v : 4 * v + 4], im[4 * v : 4 * v + 4]
        aa, bb, ab, ba = gram(a, a), gram(b, b), gram(a, b), gram(b, a)
        for part, data in enumerate((real, imag)):
            seam = 17 * (aa[part] + bb[part]) - ab[part] - ba[part]
            data[u // 12] += seam
            data[v // 12] += seam
    assert np.array_equal(real, real.transpose(0, 2, 1))
    assert np.array_equal(imag, -imag.transpose(0, 2, 1))
    responses = np.empty((board.cells, len(AXES)), dtype=object)
    for j, axis in enumerate(AXES):
        pauli = 2 * WORK.axes()[axis]
        pr = np.asarray(pauli.applyfunc(lambda x: int(x.as_real_imag()[0])), dtype=int)
        pi = np.asarray(pauli.applyfunc(lambda x: int(x.as_real_imag()[1])), dtype=int)
        responses[:, j] = (real * pr.T - imag * pi.T).sum(axis=(1, 2))
    # For ANY subset, the physical energy has a row-sum bound given by the
    # absolute internal terms plus all incident external terms (half if cut).
    abs_terms = BRIDGE.masked(abs(blocks), range(board.cells)) + abs(external)
    bound = Q(int(abs_terms.sum(axis=1).max()), 2)
    # The trace norm of each normalized Pauli tangent is 2.
    error = 2 * bound * (2 + tail) * tail
    return responses, 8 * den**2, error


def geometry(board):
    adjacency = np.zeros((board.cells, board.cells), dtype=int)
    for u, v in board.external:
        adjacency[u // 12, v // 12] = adjacency[v // 12, u // 12] = 1
    d = shortest_path(adjacency, directed=False, unweighted=True)
    assert np.isfinite(d).all() and np.array_equal(d, d.astype(int))
    return d.astype(int)


def acquisition():
    source = json.loads((WORK.HERE / "calibration.json").read_text(), parse_float=Q)
    source = source["cases"]["complete_entropy"]["with_registered_volume"]
    volume = json.loads((WORK.HERE / "volume.json").read_text(), parse_float=Q)
    scores, volumes, names = [], [], []
    for b in range(2):
        for a in AXES:
            name = f"parity{b}_one_head_axis{a}"
            lo, hi = source["acquisition"][name]["interval"]
            error = source["complete_entropy_semantic_halfwidths"][name]
            # Widen printed IEEE endpoints outwards well beyond decimal conversion.
            pad = Q(1, 10**12)
            scores.append((lo - error - pad, hi + error + pad))
            k = volume["coordinate_order"].index(f"{b}/{a}")
            vlo, vhi = volume["derivative_intervals"][k]
            volumes.append((vlo - pad, vhi + pad))
            names.append(name)
    return names, np.array(scores, dtype=object), np.array(volumes, dtype=object)


def signed(box, sign):
    return box if sign == 1 else -box[:, ::-1]


def find_witness(balls, volume, score):
    """LP proposes a separating linear combination. All checks below use rationals."""
    m = np.asarray([row / max(abs(row)) for row in balls], dtype=float)
    v = np.asarray(volume / max(abs(volume.flatten())), dtype=float)
    y = np.asarray(score, dtype=float)
    n = len(score)
    system = np.vstack([np.c_[m, -m], np.r_[v[:, 1], -v[:, 0]], np.ones(2 * n)])
    rhs = np.r_[np.full(len(m) + 1, -1e-5), 1.0]
    result = linprog(np.r_[-y[:, 0], y[:, 1]], A_ub=system, b_ub=rhs, method="highs")
    if not result.success:
        raise ValueError(f"could not find a separating measurement: {result.message}")
    return np.rint(10**8 * (result.x[:n] - result.x[n:])).astype(int).tolist()


def interval_dot(weights, box, upper):
    return sum(
        w * pair[int((w > 0) == upper)] for w, pair in zip(weights, box, strict=True)
    )


def check_witness(coefficients, balls, den, error, volume, score):
    norm = sum(abs(w) for w in coefficients)
    assert norm > 0
    for row in balls:
        total = sum(a * b for a, b in zip(coefficients, row, strict=True))
        assert Q(total, den) + norm * error < 0, "ball fails exact separation"
    assert interval_dot(coefficients, volume, True) < 0, "volume fails exact separation"
    lower = interval_dot(coefficients, score, False) / norm
    assert lower > 0, "measured contrast fails exact separation"
    return lower


def run(write=False):
    board = BRIDGE.native.iso.pairing.formation.federation(1)
    route = BRIDGE.native.iso.pairing.formation.region(board)
    distance = geometry(board)
    meters = [cell_meters(board, route, odd) for odd in (False, True)]
    den = meters[0][1]
    assert meters[1][1] == den
    error = max(m[2] for m in meters)
    effects = np.column_stack([m[0] for m in meters])
    # Conserved total compresses to 69/2 I, so its exact tangent vanishes.
    assert all(Q(abs(x), den) <= error for x in effects.sum(axis=0))
    names, score, volume = acquisition()
    dest = HERE / "certificates.json"
    old = {} if write else json.loads(dest.read_text())
    cases = []
    for centre, ds in enumerate(distance):
        # Exact total zero permits either a ball or minus its complement. Use
        # the side away from the launch to preserve the scales of distant shells.
        balls = np.array(
            [
                (
                    -effects[ds > k].sum(axis=0)
                    if ds[0] <= k
                    else effects[ds <= k].sum(axis=0)
                )
                for k in range(max(ds))
            ],
            dtype=object,
        )
        for sense in (-1, 1):
            for vsense in (-1, 1):
                field = sense * balls
                v = signed(volume, vsense)
                if write:
                    coeff = find_witness(field, v, score)
                else:
                    case = old["cases"][len(cases)]
                    assert (case["centre"], case["gain_sign"], case["volume_sign"]) == (
                        centre,
                        sense,
                        vsense,
                    )
                    coeff = case["contrast"]
                margin = check_witness(coeff, field, den, error, v, score)
                cases.append(
                    dict(
                        centre=centre,
                        gain_sign=sense,
                        volume_sign=vsense,
                        contrast=coeff,
                        lower_nats_floor_1e9=int(margin * 10**9),
                    )
                )
    # Portable outward enclosures. Each true cell derivative is between
    # (m-1) and (m+2) units for the stored integer floor m.
    meter_places = 150
    assert error < Q(1, 10**meter_places)
    meter_floor = [[int(v * 10**meter_places // den) for v in row] for row in effects]
    files = [
        WORK.HERE / "calibration.json",
        WORK.HERE / "volume.json",
        Path(BRIDGE.__file__),
    ]
    result = dict(
        cell_count=board.cells,
        marked_cells=[route[0] // 12, route[2] // 12],
        diameter_in_handoffs=int(distance.max()),
        exact_flight_degree=DEGREE,
        ordinary_directions=names,
        input_sha256={str(f.relative_to(WORK.ROOT)): WORK.hash_file(f) for f in files},
        ball_response_error_below_1e165=bool(error < Q(1, 10**165)),
        handoffs=[
            [int(a), int(b)]
            for a, b in zip(*np.where(np.triu(distance == 1)), strict=True)
        ],
        meter_places=meter_places,
        cell_response_floor=meter_floor,
        cases=cases,
    )
    assert result["ball_response_error_below_1e165"]
    if write:
        dest.write_text(json.dumps(result, indent=1) + "\n")
    else:
        assert old == result
    print(
        f"{len(cases)} exact certificates; smallest ordinary mismatch "
        f"{min(c['lower_nats_floor_1e9'] for c in cases) / 1e9:.9f} nats"
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write",
        action="store_true",
        help="find and save integer separating contrasts",
    )
    run(parser.parse_args().write)
