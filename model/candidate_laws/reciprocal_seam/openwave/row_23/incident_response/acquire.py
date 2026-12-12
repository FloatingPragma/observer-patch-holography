"""Direct single-mode oscillator and dressed-column replay of one terminal charge visit."""

import argparse
from itertools import product
import json
from pathlib import Path
import numpy as np
from scipy.linalg import expm

from ....electric import repair_terms, swap_term
from ..pair_response import measure as native

HERE = Path(__file__).parent
UNIT = 10**14
PATH = (0, 3, 1, 18)
PULSE = HERE.parent / "pulse_scale/comparison.json"


def meter(values):
    return np.rint(UNIT * np.asarray(values)).astype(np.int64).tolist()


def probe(f):
    seams = f.chart.seams.tolist()
    shifts = []
    for term in [None, *repair_terms(6, 0)]:
        stock = {0: 1, 3: 0, 1: 6, 18: 0}
        if term:
            stock[1], stock[3] = term.left, term.right
        saved = stock.copy()
        E = np.zeros(len(seams))
        route = list(zip(PATH, PATH[1:]))
        for a, b in route + route[-2::-1]:
            x, y = sorted((a, b))
            e = seams.index([x, y])
            fwd = swap_term(stock[x], stock[y], E[e])
            stock[x], stock[y], E[e] = fwd.left, fwd.right, fwd.flux
        assert all(stock[x] == saved[x] for x in (1, 3))
        assert stock[0] == 0 and stock[18] == 1
        shifts.append(E)
    assert all(np.array_equal(shifts[0], z) for z in shifts)
    return shifts[0]


def camera():
    strict = repair_terms(6, 0)
    column = np.array([0.0, *[float(t.amplitude) for t in strict]])
    moved = np.array([0, *[int(t.left == 4) for t in strict]])
    assert all(t.flux == 3 * z for t, z in zip(strict, moved[1:]))
    v = np.eye(5)[0] - column
    J = np.eye(5) - np.outer(v, v)
    initial = np.array([column * (moved == i) for i in range(2)])
    joint = np.array(
        [(J @ initial[i]) * (moved == j) for i, j in product(range(2), repeat=2)]
    )
    assert np.isclose((joint**2).sum(), 1)
    return J, initial, joint, moved


def run(mounted, size=24):
    f, p, meta = native.preparation(
        native.LDC.resolve(), native.MANIFEST if mounted else None
    )
    target = p[0]
    assert (
        target["owners"] == (1, 3)
        and target["rank"] == 36
        and target["loads"] == (2, 0)
    )
    s = target["seam"]
    assert not f.chart.bridge[s] and len(f.w) == 26
    visit = probe(f)
    assert visit[s] == 1
    J, one, two, n = camera()
    kick = f.kick(s, 3)
    charge = np.zeros(80)
    charge[[0, 4, 5]] = 1
    charge[1] = -3
    bg = f.Gm @ f.potential(charge)
    static = f.coulomb(kick[:, None])[0][:, 0]
    np.testing.assert_allclose(f.Gm.T @ bg, charge, atol=1e-12)
    c = f.mode_kick(kick)
    alpha = c / f.w * (f.Om - 0.5j * f.h * f.w) / np.sqrt(2 * 18 * f.Om)
    oscillator = np.diag(np.sqrt(np.arange(1, size)), 1)
    base = np.eye(size, dtype=complex)
    R = np.arange(size)
    actors = [base[:, 0], base[:, 1]]
    for phase in (1, 1j, -1, -1j):
        actors.append(expm(phase * oscillator.T - phase.conjugate() * oscillator)[:, 0])
    launch = np.array(actors).T
    X = oscillator + oscillator.T
    modes = []
    for j in range(len(f.w)):
        # Independent spatial and single-record calibration on a unit circulation.
        pattern = f.C @ (f.U[:, j] / f.sA)
        pattern /= np.linalg.norm(pattern)
        curl = f.Ct @ pattern
        first = pattern - f.C @ (curl / f.A) / 18
        local = X * (f.C @ (f.U[:, j] / f.sA))[s] * np.sqrt(18 / (2 * f.Om[j]))
        powers = np.sum(abs(local @ launch) ** 2, axis=0)
        modes.append(
            meter(
                [
                    pattern @ pattern,
                    curl @ (curl / f.A),
                    pattern @ first,
                    pattern[s],
                    powers[0],
                    powers[1],
                    powers[2:].mean(),
                ]
            )
        )
    banks = []
    for N in (1, 4):
        field = kick.copy()
        mag = np.zeros(len(f.A))
        for t in range(2 * N):
            mag -= (f.Ct @ field) / (3 * f.A)
            field += (f.C @ mag) / 3
            if t + 1 == N:
                first = field.copy()
        # Mask-averaged residual before the terminal word translation. Every
        # vector includes the contribution of both access bonds.
        E1 = bg + ((one[1] ** 2).sum()) * (first - kick)
        E2 = bg + sum(
            (v @ v) * (i * (field - first) + k * (first - kick))
            for (i, k), v in zip(product((0, 1), repeat=2), two)
        )

        # A phase difference within the one-echo arms also eliminates the
        # common residual. The first bit is sharp in this trace.
        def price(base, prob):
            return sum(
                w * ((e + visit) @ (e + visit) - e @ e) / 18
                for w, e in ((1 - prob, base), (prob, base + kick))
            )

        cases = []
        for j in range(len(f.w)):
            # Work directly on the selected oscillator. Keep its operator
            # out of the Gaussian overlap for the other 25.
            disp = expm(alpha[j] * oscillator.T - alpha[j].conjugate() * oscillator)
            rot = np.diag(np.exp(-1j * R * N * f.phi[j]))
            evol = [rot, disp.conj().T @ rot @ disp]
            A = alpha.copy()
            A[j] = 0
            step = np.exp(-1j * N * f.phi)

            def path(bits):
                y = np.zeros_like(A)
                phase = 1.0 + 0j
                wave = launch
                for bit in bits:
                    d = bit * A
                    phase *= np.exp(
                        -1j * N * f.h * np.sum((bg + bit * static) ** 2) / 36
                    )
                    for at_start, shift in [(True, d), (False, -d)]:
                        phase *= np.exp(1j * np.vdot(y, shift).imag)
                        y = y + shift
                        if at_start:
                            y = y * step
                    wave = evol[bit] @ wave
                return y, phase * wave

            def gram(count):
                paths = [path(bits) for bits in product((0, 1), repeat=count)]
                vals = []
                for x, a in paths:
                    row = []
                    for y, b in paths:
                        overlap = np.exp(
                            np.vdot(x, y) - (np.vdot(x, x) + np.vdot(y, y)) / 2
                        )
                        q = (a.conjugate() * b).sum(axis=0) * overlap
                        row.append([q[0], q[1], q[2:].mean()])
                    vals.append(row)
                return np.array(vals)

            G, H = gram(1), gram(2)
            arms = []
            for u in range(3):

                def clicks(coeff, M):
                    z = np.diag(coeff.conjugate().T @ M @ coeff)
                    assert abs(z.sum() - 1) < 1e-10 and min(z.real) > -1e-10
                    return z.real @ n

                singles = []
                for a in range(4):
                    front = one * np.array([1, (-1j) ** a])[:, None]
                    singles.append(price(E1, clicks(front @ J.T, G[:, :, u])))
                variants = []
                for mark in [False, True]:
                    joined = H[:, :, u].copy()
                    if mark:
                        joined *= np.equal.outer([0, 1, 0, 1], [0, 1, 0, 1])
                    for lag in [0, 1]:
                        hits = []
                        for m in range(4):
                            factors = [
                                (-1j) ** (i * m + k * (m + lag))
                                for i, k in product(range(2), repeat=2)
                            ]
                            hits.append(
                                clicks((two * np.array(factors)[:, None]) @ J.T, joined)
                            )
                        variants.append(price(E2, np.mean(hits)))
                arms.append(meter(singles + variants))
            cases.append(arms)
        banks.append(dict(N=N, cases=cases))
    return dict(
        manifest_sha256=meta["manifest_sha256"],
        archive_sha256=meta["archive_sha256"],
        ldc=meta["ldc_sha256"],
        plan=native.sha(HERE / "DESIGN.md"),
        pulse=native.sha(PULSE),
        contact=target,
        route=PATH,
        shift=[
            [*map(int, f.chart.seams[i]), int(visit[i])] for i in np.flatnonzero(visit)
        ],
        opening=meter((one**2).sum(axis=1)),
        histories=meter((two**2).sum(axis=1)),
        unit=UNIT,
        dimension=size,
        modes=modes,
        banks=banks,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive-only", action="store_true")
    parser.add_argument("--write", action="store_true")
    o = parser.parse_args()
    result = run(not o.archive_only)
    dst = HERE / "prices.json"
    if o.write:
        with dst.open("x") as out:
            json.dump(result, out, separators=(",", ":"))
            out.write("\n")
    stored = json.loads(dst.read_bytes())
    # The real standing mode and its negative label the same scale.
    got, ref = np.array(result.pop("modes")), np.array(stored.pop("modes"))
    got[:, 3] = abs(got[:, 3])
    ref[:, 3] = abs(ref[:, 3])
    np.testing.assert_allclose(got, ref, atol=100, rtol=0)
    for new, old in zip(result.pop("banks"), stored.pop("banks"), strict=True):
        assert new["N"] == old["N"]
        np.testing.assert_allclose(new["cases"], old["cases"], rtol=0, atol=20)
    assert json.loads(json.dumps(result)) == stored
    print(
        "Verified strict service, three-link transposition, 26 incident lines and both price banks."
    )
