"""Occupation, travel and calibrated work on the unchanged transverse chart."""

import numpy as np
import sympy as sp
from scipy.special import roots_hermitenorm

from ... import cell, delivery
from ...research.free_records.box import cli
from ...source import check_chart
from ..joint_field.vacuum import CHI, G, J, modes
from .aperture import panels
from .isolate_port import reference
from .meter import longitudinal
from .patch import PATCH
from .reach import matrices


def inputs():
    c, d, k, _ = matrices()
    _, axes, _, _, _, _, lift, rotation, base = modes()
    q = longitudinal(c, d, k) * sp.Matrix([int(t) for t in base])
    assert (k * q).is_zero_matrix
    assert d * q == d * sp.Matrix(list(map(int, base)))
    assert all(-1 < q[i] < 0 for i in axes[:2])
    return c, axes[:2], k, q, lift, rotation.conj()


def original(k, a, r, offset, var):
    x, b = roots_hermitenorm(48)
    w = np.hypot(G, (x * np.sqrt(var) + float(offset) + 1.5) / 36)
    p = (G * np.sin(w) / w) ** 2
    mean = (G / w) ** 2 * (1 - np.sin(2 * w) / (2 * w)) / 2
    # A is the first contact. Put b0 = e_A. The later electric difference
    # at r equals -3 [(2I-K)K b0]_r times the first mean exposure.
    response = -J * (2 * k[r, a] - k.row(r).dot(k[:, a]))
    assert response == -sp.Rational(2, 45)
    duration = float(np.average(mean, weights=b))
    return dict(
        incident=str(offset),
        variance=float(var),
        probability=float(np.average(p, weights=b)),
        duration=duration,
        full_pulse=str(response),
        second=float(response) * duration,
    )


def gate(x, v):
    # One occupied centre with zero quanta, or one quantum at either tip.
    # x is 0 for the A arm and 1 for B. v is the *outgoing* normalized packet.
    n = len(v)
    h = np.zeros(2 * n + 1, complex)
    h[1 + x * n : 1 + (x + 1) * n] = v
    u = np.eye(len(h), dtype=complex)
    u[0, 0] = np.cos(G)
    u[1:, 0] = -1j * np.sin(G) * h[1:]
    u[0, 1:] = -1j * np.sin(G) * h[1:].conj()
    u += (np.cos(G) - 1) * np.outer(h, h.conj())
    return u


def walk(z, vectors, order):
    h = np.zeros(1 + 2 * len(z), complex)
    h[0] = 1
    phase = np.r_[1, z, z]
    for i in order:
        h = gate(i, vectors[i]) @ (phase * h)
        yield h[0], h[1:].reshape(2, -1)


def visit(centre, tips, z, lift, r):
    total = np.sum(abs(tips) ** 2, axis=0)
    population = np.sum(abs(tips) ** 2, axis=1)
    counts = float(total.sum())
    assert abs(abs(centre) ** 2 + counts - 1) < 2e-13
    return dict(
        centre=float(abs(centre) ** 2),
        arrival=population.tolist(),
        quanta=counts,
        price=float((-z.imag) @ total),
        angle=float((-np.angle(z)) @ total),
        second_moment_excess=float(2 * np.sum(abs(tips @ lift[r]) ** 2)),
    )


def port(accepted):
    # After unresolved arrival all labels have the same normalized field vector.
    _, ref = reference()
    static = CHI * np.sum(ref**2, axis=1)
    amplitude = np.sqrt(accepted) * np.exp(-4j * static)
    corrected = amplitude * np.exp(4j * static)
    charts, trials = delivery.operator_state_tables()
    blades = np.array([np.array(b, complex) for _, b in cell.probe_blades()])
    raw = trials @ np.array(charts)[:, None]
    turns = (raw, np.array(charts).conj().transpose(0, 2, 1)[:, None] @ raw)

    def table(v, panel):
        return np.stack([delivery.detect(m[panel], v, blades) for m in turns], axis=-1)

    test = table(corrected, slice(None))
    copied = sum(table(v, delivery.CHART) for v in np.diag(corrected))
    error = float(abs(test - accepted * delivery.parent()).max())
    assert error < 5e-12
    return dict(
        no_arrival=1 - accepted,
        chart=delivery.CHART,
        maximum_error=error,
        entries=test.size,
        coherent=delivery.strengths(test[delivery.CHART]),
        copied=delivery.strengths(copied),
        booked_table=delivery.TABLE_HASH,
    )


def read(mounted=False):
    info = check_chart(mounted)
    c, axes, k, q, lift, z = inputs()
    a, b = axes
    r = c.index[6, 20]
    far = c.index[5, 21]
    one, two = panels(c, np.array(k, float))
    assert one[r] and not two[r] and two[far]
    calibration = original(k, a, r, q[a], lift[a] @ lift[a])
    f = np.array(k[:, axes], float)
    spread = []
    for v in np.linalg.lstsq(lift, f, rcond=None)[0].T:
        spread.append(v / np.linalg.norm(v))
    profiles = {}
    for name, x in (("A", 0), ("B", 1)):
        v = spread[x]
        electric = lift @ v
        after = lift @ (v * z)
        assert abs(electric[one]).max() < 1e-12
        rows = [visit(u, t, z, lift, r) for u, t in walk(z, spread, [x, x])]
        gain = float((-z.imag) @ (v**2))
        deficit = rows[1]["price"] - gain * rows[1]["quanta"]
        assert abs(deficit) > 1e-4
        profiles[name] = dict(
            link=list(PATCH[x]),
            gap=gain,
            harmonic=float(-np.angle(z) @ (v**2)),
            repeated=rows,
            second_residual=deficit,
            amplitude_6_20=[float(after[r].real), float(after[r].imag)],
            amplitude_5_21=[float(after[far].real), float(after[far].imag)],
            coast_excess_6_20=float(abs(after[r]) ** 2),
            coast_excess_5_21=float(abs(after[far]) ** 2),
        )
    alternating = [visit(u, t, z, lift, r) for u, t in walk(z, spread, [0, 1, 0, 1])]
    accepted = alternating[-1]["arrival"][0]
    return dict(
        manifest=info["manifest_sha256"],
        archive=info["archive_sha256"],
        sharp=calibration,
        packets=profiles,
        alternating=alternating,
        delivery=port(accepted),
    )


if __name__ == "__main__":
    cli(read, __file__)
