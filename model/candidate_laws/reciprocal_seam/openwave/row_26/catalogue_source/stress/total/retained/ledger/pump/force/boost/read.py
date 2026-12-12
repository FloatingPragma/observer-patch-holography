"""Centre-of-energy and symmetric current checks at four powered faces."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

from sympy import Matrix, Poly, Rational as R, Symbol, factor, zeros

from ... import read as pump

HERE = Path(__file__).resolve().parent
T = Symbol("t")
IDS = (0, 1, 3, 2)
Z = ((3, -3, 0), (18, 18, -45), (36, 0, -45), (0, 36, -45))


def quadratics(C, A, e, b):
    # W_i at t=0. Moving a fraction t of the mixed term from the face
    # to the seam adds a divergence linear in t.
    z = C.T * e
    w = ((A * b).multiply_elementwise(b) - b.multiply_elementwise(z) / 3) / 36
    s = zeros(C.cols, 1)
    for j in range(C.rows):
        if not e[j]:
            continue
        ends = [f for f in range(C.cols) if C[j, f]]
        assert len(ends) == 2
        for i, k in (ends, ends[::-1]):
            w[i] += e[j] ** 2 / 72
            s[i] += C[j, i] * e[j] * (b[i] + b[k]) / 216
    assert sum(s) == 0
    return w + s * T


def flux(C, e, b, f, a):
    out = zeros(C.cols, C.cols)
    for j in range(C.rows):
        if not e[j] and not f[j]:
            continue
        i, k = sorted(
            [idx for idx in range(C.cols) if C[j, idx]], key=lambda idx: -C[j, idx]
        )
        assert C[j, i] == 1 and C[j, k] == -1
        out[i, k] += (
            (1 - T) * (a[i] + a[k]) * (e[j] + f[j])
            + T * e[j] * (a[i] + a[k] + b[i] + b[k])
        ) / 216
    return out - out.T


def encode(m):
    return [str(factor(x)) for x in m]


def free(C, A, e, b):
    rows = [quadratics(C, A, e, b)]
    flows = []
    for _ in range(2):
        a = b - A.inv() * (C.T * e) / 3
        f = e + C * a / 3
        assert a[2] == b[2] == 0
        assert all(
            not e[j] and not f[j]
            for j in range(C.rows)
            if C[j, 2] and not any(C[j, k] for k in IDS[:3])
        )
        J = flux(C, e, b, f, a)
        flow = J * Matrix.ones(C.cols, 1)
        after = quadratics(C, A, f, a)
        assert (after - rows[-1] + flow).applyfunc(factor) == zeros(C.cols, 1)
        assert all(not factor(after[j]) and not a[j] for j in range(4, C.cols))
        rows.append(after)
        flows.append(J)
        e, b = f, a
    work = factor(sum(rows[0]))
    assert work > 0
    diff = (rows[0] + rows[2] - 2 * rows[1]).applyfunc(factor)
    assert sum(diff).expand() == 0
    return (
        work,
        diff.extract(IDS, [0]),
        dict(
            work=str(work),
            shares=[encode(v.extract(IDS, [0])) for v in rows],
            transfers=[
                encode([J[i, j] for i, j in ((0, 3), (1, 3), (0, 2), (1, 2), (3, 2))])
                for J in flows
            ],
            second_difference=encode(diff.extract(IDS, [0])),
        ),
    )


def test_matrix(rows):
    m = Matrix.vstack(*[(diff[:3, :] / w).T for w, diff in rows])
    fit = m[:3, :]
    det = factor(fit.det())
    assert (
        det - 34 * (T + 2) * (2 * T + 3) * (578 * T + 907) / 19702683
    ).expand() == 0, (det, fit)
    # Every coefficientwise difference certifies the norm on t >= 0.
    adj = fit.adjugate()
    for j in range(3):
        coeff = Poly(16 * det, T)
        for k in adj.row(j):
            p = Poly(k, T)
            assert all(x >= 0 for x in p.all_coeffs()) or all(
                x <= 0 for x in p.all_coeffs()
            )
            coeff -= p if p.LC() >= 0 else -p
        assert min(coeff.all_coeffs()) > 0
    return dict(
        rows=[encode(m.row(j)) for j in range(4)],
        determinant=str(det),
        inverse_infinity_below=16,
    )


def run(full=False):
    raw = (pump.HERE / "readings.json").read_bytes()
    data = json.loads(raw)
    assert data == pump.run(full)
    p, C, A = pump.chart()
    assert [p["ids"][j] for j in IDS] == [77348, 77458, 77352, 77339]
    lengths = [len(c["positive_exchanges"]) for c in data["circuits"][:3]]
    assert [c["face"] for c in data["circuits"][:3]] == [p["ids"][j] for j in IDS[:3]]
    R3 = Matrix.eye(C.cols)[:, [0, 1, 3]]
    rows = []
    records = []
    for triple in Z:
        z = R3 * Matrix(triple)
        e = -C * z
        b = -A.inv() * (C.T * e) / 3
        second = 2 * z - b / 3
        assert all(x.is_integer for x in second)
        assert b == R3 * R3.T * b
        e += C * (b / 3 + second)
        assert e == C * z
        w, d, entry = free(C, A, e, b)
        assert w == (C * z).dot(C * z) / 36
        rows.append((w, d))
        counts = (-z, second)
        strokes = sum(
            lengths[k] * abs(int(v[IDS[k]])) for k in range(3) for v in counts
        )
        records.append(
            dict(
                turns=[[int(v[k]) for k in IDS[:3]] for v in counts],
                exchanges=strokes,
                **entry,
            )
        )
    assert Matrix(Z[3]) + Matrix(Z[2]) == 2 * Matrix(Z[1])
    assert Matrix(Z[2]) - Matrix(Z[1]) == 6 * Matrix(Z[0])
    for k in (0, 1):
        assert (
            rows[3][k] + rows[2][k] - 2 * rows[1][k] - 72 * rows[0][k]
        ).expand() == 0 * rows[0][k]
    check = test_matrix(rows)
    u = R3 * Matrix([1, -1, 0])
    powered = []
    balance = zeros(4, 1)
    for m, n, wgt in pump.MIX:
        w, d, record = free(C, A, C * u * (R(m, 3) + n), -2 * m * u)
        if not powered:
            assert (m, n) == (57, -57)
            # Replace the first probe by one existing powered ticket.
            factor_ratio = (79 - 13 * T) / (27 * (T + 2))
            assert (d / w - factor_ratio * rows[0][1] / rows[0][0]).applyfunc(
                factor
            ) == zeros(4, 1)
            assert factor(factor_ratio - R(22, 27)) == factor(
                35 * (1 - T) / (27 * (T + 2))
            )
            assert 16 * 27 < 20 * 22
            check.update(
                powered_row_factor=str(factor_ratio), powered_inverse_infinity_below=20
            )
        assert w == 722
        balance += R(wgt) * d
        powered.append(record)
    assert balance.applyfunc(factor) == zeros(4, 1)
    return dict(
        release=data["release"],
        run=data["run"],
        manifest_sha256=data["manifest_sha256"],
        pump_sha256=sha256(raw).hexdigest(),
        faces=[p["ids"][j] for j in IDS],
        transfers_order=["LM", "RM", "LS", "RS", "MS"],
        test=records,
        certificate=check,
        powered=powered,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Keep assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--full", action="store_true")
    opts = parser.parse_args()
    report = run(opts.full)
    if opts.verify:
        assert report == json.loads((HERE / "readings.json").read_text())
        print("Checked the free fluxes, the held fourth launch and the dipole bound.")
    else:
        print(json.dumps(report, indent=2))
