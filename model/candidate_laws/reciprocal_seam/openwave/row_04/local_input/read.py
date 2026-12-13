"""One local electric port in place of prepared number states."""

from pathlib import Path
import json
import sys
import numpy as np
import sympy as sp
from mpmath import mp
from scipy.linalg import qr

from ..local_flight import local
from ..clocked_impulses.resolved import powers, resolve
from ..local_copies.read import meter_pair
from ...row_23.charge_probe import study as prior

HERE = Path(__file__).resolve().parent
SLOTS = local.SLOTS
EYE = np.eye(26, dtype=complex)
PHASES = np.array([1, 1j, -1, -1j])
COEFF = np.array([-11, 18, -9, 2])
STEP = 0.001
UNIT = 10**14


def spectral(H, H1):
    # The input Gram matrices retain the original 14-place observations.
    # Their eigenspaces and the inverse commands need guard digits.
    with mp.workdps(35):
        h, h1 = mp.matrix(H.tolist()), mp.matrix(H1.tolist())
        lam, q = mp.eighe(h)
        assert max(map(abs, list(lam)[:26])) < 1e-10 and lam[26] > 0.023
        w = q[:, 26:] * mp.diag([1 / mp.sqrt(x) for x in list(lam)[26:]])
        phases, t = mp.eig(w.H * h1 * w)
        order = sorted(range(26), key=lambda i: -mp.arg(phases[i]))
        b = t.H * w.H * h
        rows = [b[i, :] * mp.exp(-mp.j * mp.arg(b[i, 0])) for i in order]
        return np.array([phases[i] for i in order], complex), np.array(
            [list(row) for row in rows], complex
        )


def contract(a, b):
    """Keep scalar multiply-adds in a fixed order on the 10^-14 detector grid."""
    return np.asarray(np.asarray(a, object) @ np.asarray(b, object), complex)


def echo(a, S, V, gap, n, b):
    # Rows of b are coherent inputs. Compute the two actual outgoing
    # coherent arms, adding phases both when writing and when erasing.
    x = contract(b, np.linalg.matrix_power(S.astype(object), n).T)
    y = contract(b + a, np.linalg.matrix_power(V.astype(object), n).T)
    phase = -n * gap + (contract(b.conj(), a) - contract(y.conj(), a)).imag
    y -= a
    phase += (x.real * y.imag - x.imag * y.real).sum(axis=-1)
    norm2 = ((x.real - y.real)**2 + (x.imag - y.imag)**2).sum(axis=-1)
    with mp.workdps(35):
        values = [complex(mp.exp(mp.mpc(r, u))) for r, u in
                  zip(np.ravel(-norm2 / 2), np.ravel(phase), strict=True)]
    return np.array(values).reshape(np.shape(phase))


def sample(z):
    return np.rint((1 + z.real) * UNIT / 2).astype(np.int64) + 1j * np.rint(
        (1 + z.imag) * UNIT / 2
    ).astype(np.int64)


def recover(raw):
    return 2 * raw / UNIT - (1 + 1j)


def derivative(z):
    # Last two indices are power and phase. Include all outcomes.
    with mp.workdps(35):
        weight = np.array([float(mp.exp(STEP * i)) for i in range(4)])
    return (z.mean(axis=-1) * weight * COEFF).sum(axis=-1) / (6 * STEP)


def phasespace(f, B):
    # Ground calibration of kicks at ages t. At positive lags, read
    # the vacuum two-meter covariance and half the signed kick shift.
    lags = np.arange(SLOTS[-1] + 2)
    F = f.field[f.edges.index(local.PAIR)]
    with mp.workdps(35):
        weights = [mp.mpf(float(x))**2 for x in F]
        raw = np.array([
            complex(mp.fsum(z ** int(n) * w for z, w in zip(f.unit, weights, strict=True)))
            for n in lags
        ])
    values = np.round(raw.real, 14) + 1j * np.round(raw.imag, 14)

    def lag(d):
        return values[abs(d)].real + 1j * np.sign(d) * values[abs(d)].imag

    t = SLOTS[None, :] - SLOTS[:, None]
    H = lag(t)
    H1 = lag(t + 1)
    np.testing.assert_allclose(H, B.conj().T @ B, atol=1e-11, rtol=0)
    phases, approx = spectral(H, H1)
    with mp.workdps(35):
        commands = mp.matrix(np.vstack([approx.real, approx.imag]).tolist())
        P = np.array((commands**-1).tolist(), float)
    hidden = B @ P
    orientation = np.diag(hidden[:, :26])
    np.testing.assert_allclose(
        hidden,
        np.column_stack((np.diag(orientation), 1j * np.diag(orientation))),
        atol=5e-10,
    )
    assert max(abs(phases - f.phase)) < 1e-10
    assert max(abs(P).sum(axis=0)) < 120
    return P, H, phases


def check_span(B, H):
    take = qr(H, pivoting=True)[2][:26]
    gram = H[np.ix_(take, take)]
    minimum = np.linalg.eigvalsh(gram)[0]
    assert minimum > 0.001
    # If the last chosen age is omitted, reflect a blind input direction.
    R = B[:, take]
    n = np.linalg.svd(R[:, :25].conj().T)[2][-1].conj()
    mirror = EYE - 2 * np.outer(n, n.conj())
    deficit = (abs((mirror - EYE) @ R) ** 2).sum(0)
    assert max(deficit[:-1]) < 1e-20 and deficit[-1] > 1e-3
    return take, dict(
        ages=SLOTS[take].tolist(),
        min_eigenvalue=round(float(minimum), 10),
        omitted_change=round(float(deficit[-1]), 10),
    )


def verify_incident(A, U):
    # A is the 52-time analysis bank on independent calibration copies.
    # Opposite means are checked rather than imposed on every input.
    G = (A @ A.conj().T).real.round(13)
    J = (A @ A.conj().T).imag.round(13)
    plus, minus = [(2 * (A @ (q * U)).real).round(13) for q in (1, -1)]
    assert abs(plus + minus).max() < 1e-12
    s, t = np.triu_indices(52, 1)
    gram = A @ A.conj().T
    for h in np.column_stack([plus, minus, np.zeros(52)]).T:
        raw = meter_pair(gram, h, s, t)
        M = np.diag(np.diag(gram.real) + 1) - np.eye(52)
        M[s, t] = M[t, s] = raw[-1] - raw[0] * raw[1]
        tested = G + (M - G).round(12)
        assert abs(tested - G).max() == 0
    return incident(G, J, plus, minus, tested)


def incident(G, J, plus, minus, second):
    if abs(plus + minus).max() > 1e-12 or abs(second - G).max() > 1e-14:
        raise ValueError("check the input means and fluctuations")
    inv = np.linalg.inv(G)
    L = inv @ plus / 2
    assert abs(inv).sum() < 19000 and np.linalg.norm(inv, 2) < 450
    assert abs(L).sum(axis=0).max() < 250
    frame = L.T @ (G + 1j * J) @ L
    eig = np.linalg.eigvalsh(frame)[0]
    if eig < 0.0021:
        raise ValueError("missing direction")
    return frame


def affine(z, z0):
    logs = np.log(z / z0)
    u = (logs[:, 0] - logs[:, 2]) / 2
    v = (logs[:, 1] - logs[:, 3]) / 2
    return z0 * (1 + 4 * logs.mean(axis=1) + u**2 + v**2)


def polynomial_error():
    # At power mu the tail from degree four is bounded by
    # 9 mu^4/(4! (1-mu/4)) using sum_n 1/sqrt(n!(2k-n)!)
    # <= (2k+1)/k!.  The worst ratio at degree four is 11/45.
    u = STEP * np.arange(4)
    return float((9 * u**4 / (24 * (1 - u / 4))) @ abs(COEFF) / (6 * STEP))


def contact(ref, f, B, P, take, D, phases):
    a = 3 * f.write[:, f.edges.index(tuple(ref["owners"]))]
    S = np.diag(f.phase)
    b = a / np.linalg.norm(a)
    H = EYE - 2 * np.outer(b, b.conj())
    alias = S.copy()
    alias[-1, -1] *= np.exp(-2j * np.pi / 13)
    q = np.zeros(80)
    q[ref["owners"][0]] = -3
    q[[12, 19, 45]] = 1
    dx = 3 * D[:, f.edges.index(tuple(ref["owners"]))]
    # Both charges sum to zero. Fix one potential and use the exact cut inverse.
    assert q.sum() == dx.sum() == 0 and np.array_equal(D, D.astype(int))
    cut = sp.Matrix((D @ D.T)[1:, 1:].astype(int))
    change = sp.Matrix(dx[1:].astype(int))
    total = sp.Matrix((2 * q + dx)[1:].astype(int))
    g = float((change.T * cut.inv() * total)[0] / 108)
    assert abs(g - ref["stationary"] / prior.UNIT) < 1e-12
    # In the same pulse window generate every spectral input, with no
    # operation after the opening except terminal charge readout.
    powers = np.sqrt(STEP * np.arange(4))
    z = powers[:, None] * PHASES
    X = contract(B, P[:, :26]).T[:, None, None, :]
    Y = contract(B, P[:, 26:]).T[:, None, None, :]
    samples = X * z.real[:, :, None] + Y * z.imag[:, :, None]
    experiments = []
    high_program = samples[:, -1, :, :] * (0.5 / np.sqrt(3 * STEP))
    rotated = contract(contract(H, S), H)
    for name, V in [("ordinary", S), ("rotation", rotated), ("wrapped", alias)]:
        for j, n in enumerate((1, 13)):

            def measure(incoming):
                return recover(sample(echo(a, S, V, g, n, incoming)))

            v = measure(np.zeros(26))
            U = B[:, take].T
            plus, minus = measure(U), measure(-U)
            drops = -np.log(abs(plus * minus / v**2))
            diff = np.linalg.matrix_power(V, n) - np.linalg.matrix_power(S, n)
            expected = (abs(U @ diff.T) ** 2).sum(axis=1)
            assert abs(drops - expected).max() < 1e-10
            high = measure(high_program)
            exact = affine(high, v)
            assert min(abs(high).ravel()) > 0.4
            raw = measure(samples)
            lines = derivative(raw)
            # Preserve both raw quadrature banks of the 26 opposite pulses.
            # The mean of the four coherent phases is sufficient per power.
            powers = raw.mean(axis=(0, 2))
            average = [prior.signs(x) for x in powers]
            previous = ref["checks"][name][j]["raw"]
            vac, mixed = map(prior.read, previous)
            assert abs(v - vac) < 1e-11
            assert abs(lines.mean() - mixed) < 2.1e-8
            assert abs(exact.mean() - mixed) < 1e-10
            assert abs(lines - exact).max() < 2.1e-8
            if name == "ordinary" and n == 1:
                old = np.array([prior.read(x) for x in ref["ordinary"]["lines"]])
                assert abs(lines - old).max() < 2.1e-8
                ordinary = lines
                calibration_raw = [[prior.signs(z) for z in r] for r in high]
                # Infer the impulse phases in the local command convention.
                logs = np.log(high / v)
                c = (logs[:, 0] - logs[:, 2] + 1j * (logs[:, 1] - logs[:, 3])) / 2
                recovered = c / (1 - phases.conj())
                _, _, bright, dark = prior.basis(recovered)
                programs = np.stack([bright, dark])
                held = contract(programs.real, high_program.reshape(26, -1))
                held += contract(programs.imag, np.roll(high_program, -1, axis=1).reshape(26, -1))
                held = held.reshape(2, 4, 26)
            if name == "ordinary" and n == 13:
                packet_signs = measure(held)
                held_raw = [[prior.signs(z) for z in r] for r in packet_signs]
                out = affine(packet_signs, v)
                old = np.array([prior.read(x) for x in ref["ordinary"]["held"][1:3]])
                assert abs(out - old).max() < 1e-10
                inferred = [prior.signs(x) for x in out]
            experiments.append(
                dict(
                    test=name,
                    wait=n,
                    signs=[int(v0) for v0 in prior.signs(v)],
                    mixed=prior.signs(lines.mean()),
                    affine=prior.signs(exact.mean()),
                    high_min=round(float(abs(high).min()), 10),
                    powers=average,
                    opposite=[
                        [prior.signs(x), prior.signs(y)]
                        for x, y in zip(plus, minus, strict=True)
                    ],
                    sum_loss=round(float(max(0, drops.sum())), 10),
                    max_loss=round(float(max(0, drops.max())), 10),
                    least_modulus=round(
                        float(min(abs(plus).min(), abs(minus).min())), 10
                    ),
                )
            )
    # Corrupt every nonvacuum preparation with an independent fair sign.
    # The mean stays put. It is the extra local covariance that catches it.
    z0 = echo(a, S, S, g, 1, np.zeros(26))
    z1 = echo(a, S, S, g, 1, B[:, take].T)
    overlap = abs(z1 / z0)
    assert max(abs(overlap - 1)) < 1e-12
    c = (1 - f.phase.conj()) * a
    noise = 1j * c * 0.05 / np.vdot(c, c).real

    def jittered(U):
        return sum(echo(a, S, S, g, 1, U + q * noise) for q in (-1, 1)) / 2

    false = -np.log(abs(jittered(U) * jittered(-U) / z0**2))
    assert min(false) > 0.0099
    A = f.field[f.edges.index(local.PAIR)] * f.phase[None, :] ** SLOTS[:, None]
    shift = 2 * (A @ noise).real
    extra = np.trace(np.linalg.solve((A @ A.conj().T).real, np.outer(shift, shift))) / 4
    assert abs(extra - np.linalg.norm(noise) ** 2) < 1e-11
    # Repeat on the SAME noisy background on the unilluminated control.
    common = -np.log(abs(jittered(U) * jittered(-U) / jittered(np.zeros(26)) ** 2))
    assert abs(common).max() < 1e-12
    return dict(
        owners=ref["owners"],
        comparisons=experiments,
        lines=[prior.signs(x) for x in ordinary],
        held_packets=inferred,
        calibration_raw=calibration_raw,
        held_raw=held_raw,
        false_sum=round(float(false.sum()), 9),
        false_excess=round(float(extra), 10),
        common_noise=round(float(abs(common).max()), 10),
    )


def run(mounted=False):
    t, c, area, D, strict, digest = local.src.chart(1, mounted)
    raw = json.loads(prior.FILE.read_bytes())
    assert (
        raw["archive_sha256"] == digest and raw["manifest_sha256"] == local.src.PINS[0]
    )
    assert sorted(strict) == [tuple(x["owners"]) for x in raw["contacts"]]
    f = resolve(local.Field(c.toarray(), area, t.seams, 1))
    rotations = np.array([powers(f, n) for n in SLOTS])
    B = -1j * f.field[t.seams.index(local.PAIR), :, None] * rotations.T
    P, H, phases = phasespace(f, B)
    take, control = check_span(B, H)
    A = f.field[t.seams.index(local.PAIR)] * rotations
    frame = verify_incident(A, B[:, take])
    np.testing.assert_allclose(frame, H[np.ix_(take, take)], atol=5e-10, rtol=0)
    residual = (2e-12 + (502e-12) ** 2) * 19001 / 4
    assert residual < 1e-8
    assert np.linalg.eigvalsh(frame)[0] - 26 * 2e-12 * 250**2 > 0.0021
    assert polynomial_error() < 2.1e-8
    reports = [contact(x, f, B, P, take, D.toarray(), phases) for x in raw["contacts"]]
    return dict(
        release=local.src.native.RELEASE,
        manifest_sha256=local.src.PINS[0],
        archive_sha256=digest,
        probe_sha256=local.src.digest(prior.FILE),
        design_sha256=local.src.digest(HERE / "DESIGN.md"),
        unit=UNIT,
        receiver=list(local.PAIR),
        slots=SLOTS.tolist(),
        simple=control,
        calibration=dict(
            moment_tolerance=1e-12,
            blank_tolerance=1e-6,
            excess_bound=1e-8,
            gram_floor=0.0021,
            sign_error=0.004,
        ),
        derivative=dict(step=STEP, coefficients=COEFF.tolist(), tail=2.1e-8),
        contacts=reports,
    )


if __name__ == "__main__":
    data = run("--archive" in sys.argv)
    file = HERE / "result.json"
    if "--write" in sys.argv:
        file.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    assert json.loads(file.read_bytes()) == data
    print("Local input replay passed.")
