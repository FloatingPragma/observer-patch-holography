"""A sign forecast from reported contact words and opening differences only."""

from functools import cache
import numpy as np
from scipy.special import erfi

from ...chime import ports
from ...unison_loom import reader as field
from ...unison_shuttle.cycles.paths import arrangements
from ...unison_spindle.law import STEP

EYE = np.eye(5, dtype=complex)


@cache
def spectrum(port, sign, copies):
    # Tensor powers are driven by the *same* hidden contrast at a contact.
    freq, basis = np.linalg.eigh(ports.H[port])
    freq = np.rint(freq).astype(int) * sign
    if copies == 2:
        freq = np.add.outer(freq, freq).reshape(-1)
        basis = np.kron(basis, basis)
    delta = np.subtract.outer(freq, freq)
    coef = np.exp(-(delta**2) / 2) * (1 + 1j * erfi(delta / np.sqrt(2)))
    return basis, coef


def average(rho, port, sign, copies):
    basis, coef = spectrum(port, sign, copies)
    back = basis.conj().T
    return basis @ (coef * (back @ rho @ basis)) @ back


def transforms(info, tape, rows, omit_edges=None):
    """Gate order on each reported path. No signs, seeds or private arrays."""
    if "seed" in info:
        raise ValueError("unfiltered history")
    if omit_edges is not None and (
        omit_edges.dtype != bool or omit_edges.shape != tape["lo"].shape
    ):
        raise ValueError("expected one omission flag per opening")
    mesh, _, _, u, v, x = arrangements(info, tape["lab"])
    theta = (tape["lo"] - tape["hi"]) / (2 * np.sqrt(3))
    if not np.array_equal(x, (u + v) // 2 + ((u + v) % 2) * (theta > 0)):
        raise ValueError("wrong winner")
    angles = ports.H[mesh.port]
    gates = [[] for _ in rows]
    events = [
        {t: [z for z in row["events"] if z[0] == t] for t in range(1, row["t"] + 1)}
        for row in rows
    ]
    last = max(row["t"] for row in rows)
    for t in range(1, last + 1):
        pulse = field.pulses(angles, theta[t - 1])
        if t == 1:
            link = pulse.copy()
            electric = np.zeros_like(link)
        for row, hist, seq in zip(rows, events, gates, strict=True):
            if t > row["t"]:
                continue
            seq.append(("idle" if t in row["dwell"] else "free", STEP, None))
            for _, e, i, j, _, _, word, _ in hist[t]:
                if tuple(mesh.pair[e]) != tuple(sorted((i, j))):
                    raise ValueError("edge alignment")
                a, b, c = (word // j0 % 3 for j0 in (27, 9, 3))
                direction = 1 if i < j else -1
                mat = pulse[e] if direction == 1 else field.adjoint(pulse[e])
                tag = next((k for k in ("launch", "reply") if [t, e] in row[k]), None)
                if tag and t == 1:
                    raise ValueError("initial link cannot be hidden")
                param = (int(mesh.port[e]), direction * int(np.sign(theta[t - 1, e])))
                seq.append((tag or "turn", mat, param))
                if (a + b) % 2 and a != c:
                    seq.append(
                        (
                            "cross",
                            link[e] if direction == 1 else field.adjoint(link[e]),
                            None,
                        )
                    )
        if t < last:
            _, gradient = field.loops_and_gradient(mesh, link)
            gain = x[t - 1] - u[t - 1]
            if omit_edges is not None:
                gain[omit_edges[t - 1]] = 0
            electric = electric + gain[:, None, None] * field.Y - field.H * gradient
            link = link @ field.drift(electric)
    return gates


def project(vec):
    return np.outer(vec, vec.conj())


def block(seq, reverse=False):
    """Collect known unitaries between the marked contacts."""
    product = EYE
    for name, gate, param in reversed(seq) if reverse else seq:
        gate = field.adjoint(gate) if reverse else gate
        hidden = name in ("launch", "reply")
        if hidden:
            yield product, None
            product = EYE
            k, sign = param
            yield gate, (k, -sign if reverse else sign)
        else:
            product = gate @ product
    yield product, None


def moments(operations, initial):
    value = initial
    mean = project(initial)
    moment = np.kron(mean, mean)
    for gate, marker in operations:
        value = gate @ value
        if marker is None:
            mean = gate @ mean @ gate.conj().T
            both = np.kron(gate, gate)
            moment = both @ moment @ both.conj().T
        else:
            mean = average(mean, *marker, 1)
            moment = average(moment, *marker, 2)
    return project(value), mean, moment - np.kron(mean, mean)


def trace(a, b):
    z = np.einsum("ij,ji->", a, b)
    if abs(z.imag) > 1e-9:
        raise ArithmeticError("imaginary probability")
    return float(z.real)


def probabilities(seq, j):
    detector = EYE[:, 0] + (1j if j % 2 else 1.0) * EYE[:, 3]
    detector = detector / np.sqrt(2)
    split = next(i for i, (k, _, _) in enumerate(seq) if k == "reply")
    if any(k == "launch" for k, _, _ in seq[split:]):
        raise ValueError("out of order")
    rho, mean_a, cov_a = moments(block(seq[:split]), field.RESET)
    effect, mean_b, cov_b = moments(block(seq[split:], True), detector)
    control = field.RESET
    for kind, mat, _ in seq:
        if kind != "idle":
            control = mat @ control
    pred = dict(
        p=trace(rho, effect),
        launch=trace(mean_a, effect),
        reply=trace(rho, mean_b),
        both=trace(mean_a, mean_b),
        skip=float(abs(detector.conj() @ control) ** 2),
    )
    if any(not 0 <= p <= 1 for p in pred.values()):
        raise ValueError("probability")
    d2 = trace(cov_a, cov_b)
    if d2 < -1e-10:
        raise ArithmeticError("negative second moment")
    return dict(
        **pred,
        d=pred["p"] - pred["launch"] - pred["reply"] + pred["both"],
        d2=max(0, d2),
    )


def predictions(info, tape, rows):
    return [
        probabilities(seq, row["j"])
        for seq, row in zip(transforms(info, tape, rows), rows, strict=True)
    ]
