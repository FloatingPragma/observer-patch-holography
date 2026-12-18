"""Local thermal comparison and independent observer reconstruction."""

import numpy as np
from ..chime import conditioning, memory, ticks

H = memory.H


def acquire(log, seed, mute=False):
    rng = np.random.default_rng(seed)
    sides, area, _, _ = memory.chart(log)
    strength, m = memory.settings(log["level"])
    stamps = ticks.Receipts(log)
    x, p = rng.normal(size=(2, len(area))) * np.sqrt(1.5)
    p += memory.impulse(log)
    edge = np.empty((m, 2, len(sides)))
    rate = np.empty((m, len(area)))

    def kick(strength, out=None):
        difference = memory.differences(x, sides, area)
        push = -H / 2 * difference
        if out is not None:
            out[:] = difference + rng.normal(size=len(sides)) / np.sqrt(strength)
            push += rng.normal(size=len(sides)) * np.sqrt(strength / 4)
        return memory.divergence(push, sides, area)

    for i in range(m):
        p += kick(strength, edge[i, 0])
        rate[i] = p + rng.normal(size=len(area)) / np.sqrt(2 * strength)
        x += H * p + rng.normal(size=len(area)) * np.sqrt(strength / 2)
        p += kick(strength, edge[i, 1])
        stamps.close()
    stamps.first()
    early = x + rng.normal(size=len(x)) / np.sqrt(2)
    signs = rng.choice([-1.0, 1.0], len(x))
    p += signs + rng.normal(size=len(x)) / np.sqrt(2)
    lag = 2 ** log["level"]
    for i in range(lag):
        if not mute:
            p += kick(0)
            x += H * p
            p += kick(0)
        stamps.close()
    return dict(
        edge=edge, rate=rate, early=early, kick=signs, late=x, lag=np.array(lag)
    ), stamps.packet()


def read(log, tape, basis=None, prior=1.5):
    """Process only recorded answers. Last two observations are held out.

    Also differentiate the innovations with respect to an unknown initial
    translation. These two coefficients per mode suffice to check the energy ticket.
    """
    if basis is None:
        basis = conditioning.modes(log)
    eigen, V, B = basis
    area = memory.chart(log)[1]
    k = np.r_[0.0, eigen]
    Q = np.column_stack((np.sqrt(area / area.sum()), V))
    s, m = memory.settings(log["level"])
    y = tape["edge"] @ ((B @ V) / np.sqrt(eigen))
    rates = tape["rate"] @ Q
    N = len(k)
    # Independent mode blocks, including the freely drifting common coordinate.
    mu = np.stack([np.zeros(N), memory.impulse(log) @ Q], axis=-1)
    jac = np.tile(np.eye(2), (N, 1, 1))
    cov = jac * prior
    G = np.zeros_like(jac)
    score = np.zeros_like(mu)
    log_likelihood = []

    def probe(which, scale, value, variance, recoil, skip_zero=False):
        S = cov[:, which, which] * scale**2 + variance
        e = np.array(value) - scale * mu[:, which]
        root = np.sqrt(S)
        if skip_zero:
            e[0] = 0.0
        u = jac[:, which, :] * (scale / root)[:, None]
        whitened = e / root
        selected = slice(1, None) if skip_zero else slice(None)
        log_likelihood.append(
            -0.5 * float(np.sum(whitened[selected] ** 2 + np.log(S[selected])))
        )
        G[:] += u[:, :, None] * u[:, None, :]
        score[:] += u * whitened[:, None]
        gain = cov[:, :, which] * (scale / root)[:, None]
        mu[:] += gain * whitened[:, None]
        jac[:] -= gain[:, :, None] * u[:, None, :]
        cov[:] -= gain[:, :, None] * gain[:, None, :]
        cov[:, 1 - which, 1 - which] += recoil
        return whitened

    def shear(i, j, c):
        mu[:, i] += c * mu[:, j]
        jac[:, i, :] += c[:, None] * jac[:, j, :]
        cov[:, i, :] += c[:, None] * cov[:, j, :]
        cov[:, :, i] += c[:, None] * cov[:, :, j]

    white = []
    for i in range(m):
        for half in (0, 1):
            white.append(
                probe(0, np.sqrt(k), np.r_[0, y[i, half]], 1 / s, s * k / 4, True)[1:]
            )
            shear(1, 0, -H * k / 2)
            if not half:
                white.append(probe(1, 1.0, rates[i], 0.5 / s, s / 2))
                shear(0, 1, np.full(N, H))
    prediction = mu.copy()
    width = cov.copy()
    first = probe(0, 1.0, tape["early"] @ Q, 0.5, 0.5)
    mu[:, 1] += tape["kick"] @ Q
    for _ in range(int(tape["lag"])):
        shear(1, 0, -H * k / 2)
        shear(0, 1, np.full(N, H))
        shear(1, 0, -H * k / 2)
    late = probe(0, 1.0, tape["late"] @ Q, 0, 0)
    return dict(
        k=k,
        means=prediction,
        cov=width,
        white=np.concatenate(white),
        first=first,
        late=late,
        G=G,
        score=score,
        log_likelihood=sum(log_likelihood),
    )


def analytic(k, level, prior=1.5):
    """Independent closed form in the doubled position kernel."""
    s, m = memory.settings(level)
    z = np.array([s + 1j * H, s - 1j * H])
    W = np.sqrt(k[:, None] * (1 + k[:, None] * z * z / 4))
    D = np.eye(2)[None, :, :] * W[:, :, None]
    A = prior * np.array([[1, -1], [-1, 1]]) + np.ones((2, 2)) / (4 * prior)
    R = (A - D) @ np.linalg.inv(A + D)
    E = np.exp(-2 * m * np.arcsinh(np.sqrt(k[:, None]) * z / 2))
    R = E[:, :, None] * R * E[:, None, :]
    K = np.linalg.solve(np.eye(2) - R, (np.eye(2) + R) @ D)
    a = K[:, 0, 0].real
    b = K[:, 0, 0].imag
    y = -K[:, 0, 1].real
    xx = 0.5 / (a - y)
    return np.array([[xx, -b * xx], [-b * xx, (a + y) / 2 + b * b * xx]]).transpose(
        2, 0, 1
    )


def error(k, cov):
    w = np.sqrt(k * (1 - H * H * k / 4))
    scale = np.stack([np.sqrt(w), 1 / np.sqrt(w)], axis=1)
    normalized = 2 * cov * scale[:, :, None] * scale[:, None, :]
    return float(abs(np.linalg.eigvalsh(normalized) - 1).max())


def summary(log, tape, fit, basis):
    k = fit["k"][1:]
    cov = fit["cov"][1:]
    m = fit["means"][1:]
    V = basis[1]
    model = analytic(k, log["level"])
    # Naive alternative of assuming the initial independent meters are ready.
    ignored = analytic(k, log["level"], 0.5)
    late0 = conditioning.release(
        m[:, 0], m[:, 1] + tape["kick"] @ V, k, int(tape["lag"])
    )
    lost = conditioning.release(np.zeros_like(k), tape["kick"] @ V, k, int(tape["lag"]))
    late = tape["late"] @ V

    def rms(a):
        return float(np.sqrt(np.mean(a * a)))

    return dict(
        max_formula_error=float(np.max(abs(cov - model))),
        hot_relative_error=error(k, cov),
        cold_relative_error=error(k, ignored),
        no_monitor_input_error=error(k, np.tile(1.5 * np.eye(2), (len(k), 1, 1))),
        excess_determinant=float(np.max(np.linalg.det(cov) - 0.25)),
        actual_innovation_count=fit["white"].size,
        innovation_rms=rms(fit["white"]),
        early_rms_z=rms(fit["first"][1:]),
        late_rms_z=rms(fit["late"][1:]),
        late_rms=rms(late - late0),
        omit_reports_late_rms=rms(late - lost),
    )
