"""A necessary bearing comparison and a restricted crossing replacement."""

import json
from math import fsum, log
from pathlib import Path

from mpmath import iv
import numpy as np

from ...chime import ports, sphere
from ...unison_loom import connection, reader
from ...unison_shuttle.current.read import layers
from ...unison_shuttle.cycles.paths import arrangements
from ...unison_spindle.law import STEP
from ...unison_weave.law import TEST
from .. import run, window

HERE = Path(__file__).parent
KEYS = ("L3-1503001", "L3-1513001")
PAD = 1e-7
SIGMA = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def first_corner(mesh, tape):
    """Bound Im((tr T)^3 / det T) for the exact first recorded opening."""
    edges, reverse = next(
        (e, r)
        for ids, group, backwards in mesh.rings
        for v, e, r in zip(ids, group, backwards, strict=True)
        if v == 0
    )

    def entry(k, e):
        m, d = float(tape[k][0, e]).as_integer_ratio()
        return iv.mpf(m) / d

    prec = iv.dps
    try:
        iv.dps = 45
        phi = (1 + iv.sqrt(5)) / 2
        scale = iv.sqrt(1 + phi * phi)
        axes = {0: (0, 1, phi), 1: (1, phi, 0), 5: (phi, 0, 1)}
        one = iv.eye(3)
        whole = iv.eye(3)
        angle = iv.mpf(0)
        for e, r in zip(edges, reverse, strict=True):
            x, y, z = [a / scale for a in axes[mesh.port[e]]]
            axis = iv.matrix([x, y, z])
            skew = iv.matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
            generator = (one - axis * axis.T - skew * 1j) / 2
            delta = (entry("lo", e) - entry("hi", e)) / (2 * iv.sqrt(3))
            delta = -delta if r else delta
            angle += delta
            whole = (one + generator * (iv.exp(delta * 1j) - 1)) * whole
        tr = sum(whole[k, k] for k in range(3))
        value = (tr * tr * tr * iv.exp(angle * (-1j))).imag
        # Export rational bounds. Verify strict containment at full precision.
        den = 10**10
        m = round(float(value.mid) * den)
        assert iv.mpf(m - 1) / den < value < iv.mpf(m + 1) / den
        return dict(
            edges=edges.tolist(),
            reverse=reverse.tolist(),
            minimum=m - 1,
            maximum=m + 1,
            denominator=den,
        )
    finally:
        iv.dps = prec


def lift(link):
    """Spinor adjoint action in a fixed Cartesian frame, principal centre."""
    D = link[:, 3:, 3:]
    rotated = D[:, None] @ SIGMA @ reader.adjoint(D)[:, None]
    R = np.einsum("aij,nbji->nab", SIGMA, rotated).real / 2
    phase = np.angle(np.linalg.det(link[:, :3, :3])) / 3
    lifted = link.copy()
    lifted[:, :3, :3] = R * np.exp(1j * phase[:, None, None])
    return lifted


def character(loops):
    T, D = loops[:, :3, :3], loops[:, 3:, 3:]
    A = T.trace(axis1=1, axis2=2) ** 3 / np.linalg.det(T)
    B = D.trace(axis1=1, axis2=2) ** 2 / np.linalg.det(D) - 1
    return np.stack([A, B], axis=-1)


def circuits(mesh, link):
    values = np.empty((mesh.corners, 5, 5), complex)
    for vertices, edges, backwards in mesh.rings:
        blocks = link[edges]
        blocks[backwards] = reader.adjoint(blocks[backwards])
        full = np.eye(5)
        for step in blocks.transpose(1, 0, 2, 3):
            full = step @ full
        values[vertices] = full
    return character(values)


def forecast(info, tape, native):
    """No signs. One column per crossing model. The two resets coincide."""
    mesh, left, right, a, b, out = arrangements(info, tape["lab"])
    other = connection.Mesh(info) if native else None
    words = sphere._codes(info).reshape(mesh.n, 22, 3)
    changed = (words // 27 != words // 3 % 3).any(2)
    fire = (changed & (words[:, :, 2] // 3 % 3 == 1)).T
    hands = np.tile(reader.RESET[None, :, None], (mesh.n, 1, 2))
    crossed = np.zeros(mesh.n, bool)
    loops, table = [], []
    for t in range(22):
        z = np.sqrt(reader.S) * (tape["lo"][t] - tape["hi"][t]) / 2
        turns = reader.pulses(ports.H[mesh.port], z)
        if native:
            c = np.expm1(1j * z)[:, None, None]
            turns = np.eye(5) + c * ports.P[mesh.port] + c.conj() * ports.Q[mesh.port]
        if not t:
            link = turns.copy()
            electric = np.zeros_like(link)
        loops.append(character(other.loops(link)) if native else circuits(mesh, link))
        gain = out[t] - a[t]
        swap = ((a[t] + b[t]) % 2 == 1) & (gain != 0)
        transformed = lift(link)
        hands = STEP @ hands
        for e in layers(mesh, left[t], right[t]):
            i, j = mesh.pair[e].T
            hands[i] = turns[e] @ hands[i]
            hands[j] = reader.adjoint(turns[e]) @ hands[j]
            ids = e[swap[e]]
            if len(ids):
                u, v = mesh.pair[ids].T
                crossed[u] = crossed[v] = True
                for k, path in enumerate((link, transformed)):
                    hands[u, :, k], hands[v, :, k] = (
                        (reader.adjoint(path[ids]) @ hands[v, :, k, None])[..., 0],
                        (path[ids] @ hands[u, :, k, None])[..., 0],
                    )
        j = np.flatnonzero(fire[t])
        local = hands[j] * TEST[j % 2, :, None].conj()
        p, q = (abs(local.sum(axis=1)) ** 2).T
        x, y = abs(local[:, 0, 1]), abs(local[:, 3, 1])
        broad = np.where(crossed[j], np.clip(p, (x - y) ** 2, (x + y) ** 2), p)
        table.append(np.column_stack((p, q, broad, crossed[j])))
        crossed[j] = False
        hands[j] = reader.RESET[:, None]
        if t < 21:
            if native:
                link, electric = other.step(link, electric, gain)
            else:
                _, grad = reader.loops_and_gradient(mesh, link)
                electric += gain[:, None, None] * reader.Y - reader.H * grad
                link = link @ reader.drift(electric)
    return np.stack(loops), np.vstack(table), fire


def counts(p, k):
    mass = np.zeros(len(p) + 1)
    mass[0] = 1
    for j, x in enumerate(p):
        mass[1 : j + 2] = mass[1 : j + 2] * (1 - x) + mass[: j + 1] * x
        mass[0] *= 1 - x
    if abs(mass.sum() - 1) > 1e-10:
        raise ArithmeticError("convolution error")
    return dict(
        expected=fsum(p),
        doubled_tail=min(1.0, 2 * fsum(mass[: k + 1]), 2 * fsum(mass[k:])),
    )


def scores(table, answers):
    p, q, broad, crossed = table.T
    k = int(sum(answers == 1))

    def compare(alt):
        active = (crossed != 0) & (p != alt)
        first = np.where(answers == 1, p, 1 - p)[active]
        second = np.where(answers == 1, alt, 1 - alt)[active]
        if np.any(np.minimum(first, second) <= PAD):
            raise ArithmeticError("unresolved probability")

        def total(delta):
            return fsum(map(log, (first + delta) / (second - delta)))

        return dict(
            n=int(active.sum()), actual=total(0.0), low=total(-PAD), high=total(PAD)
        )

    if not np.array_equal(p[crossed == 0], q[crossed == 0]):
        raise ValueError("changed uncrossed control")
    return dict(
        n=len(p),
        plus=k,
        uncrossed=int(sum(crossed == 0)),
        nominal=counts(p, k),
        fixed=counts(q, k),
        log_over_fixed=compare(q),
        log_over_phase_class=compare(broad),
    )


def analyze(key):
    if key == KEYS[0]:
        info, tape, hands, _ = run.receive(key, 0, run.HERE / "phase")
        source = run.HERE / "phase.json"
        reference = json.loads(source.read_bytes())["cases"][key]
    else:
        info, tape, hands = window.read()
        source = run.HERE / "confirm.json"
        reference = json.loads(source.read_bytes())["history"]
    info, tape = window.through(info, tape, 22)
    witness = first_corner(reader.layout(info), tape)
    values, table, mask = forecast(info, tape, False)
    independent, second, other = forecast(info, tape, True)
    np.testing.assert_array_equal(mask, other)
    A, B = values.transpose(2, 0, 1)
    tests = [abs(A.imag), abs(A - B**3)]
    error = float(np.max(abs(table - second)))
    structural = float(np.max(abs(independent - values)))
    if max(error, structural) > PAD:
        raise ValueError("independent replay mismatch")
    if (
        not witness["minimum"]
        < witness["denominator"] * A[0, 0].imag
        < witness["maximum"]
    ):
        raise ArithmeticError("different first opening")
    result = {}
    for name, d in zip(("projective", "common"), tests, strict=True):
        result[name] = dict(
            above=int(np.sum(d > PAD)), minimum=float(d.min()), maximum=float(d.max())
        )
    # Only now match the delivered outcomes to the independent forecasts.
    answers = hands[:22]
    np.testing.assert_array_equal(mask, answers != 0)
    p = np.zeros(mask.shape)
    p[mask] = table[:, 0]
    for r in reference["releases"]:
        idx = (r["t"] - 1, r["j"])
        if abs(p[idx] - r["p"]) > PAD or answers[idx] != r["sign"]:
            raise ValueError("release mismatch")
    return dict(
        active=reference["active"],
        source=run.booking.digest(source),
        first=witness,
        loops=A.size,
        structural=result,
        character_error=structural,
        forecast_error=error,
        releases=len(reference["releases"]),
        detector=scores(table, answers[mask]),
    )


def report():
    return dict(
        plan=run.booking.digest(HERE / "PLAN.md"),
        padding=PAD,
        reference=log(400),
        cases={key: analyze(key) for key in KEYS},
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
