"""First charge transfer and remote signed response for a single joint contact."""

from fractions import Fraction
import json
from math import pi, sqrt
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm_frechet
from scipy.special import roots_hermitenorm

from ....reciprocal_seam.electric import repair_terms, swap_term
from ....reciprocal_seam.openwave.row_29.forced_step import forced_step as source
from ...source import check_chart
from ...research.free_records.box import cli

CHI = 1 / 108
G = pi / 4
J = swap_term(5, 4).flux
LINK = (10, 11)
HOME = (0, 3)
COLOURS = (36, 39, 74)
ARMS = {"sharp": (1, 0), "strict": (1, -1), "plus": (1, 1), "other": (0, 1)}


def bank(chart):
    old = json.loads(
        Path(__file__)
        .parents[2]
        .joinpath("research", "observer_clock", "action.json")
        .read_bytes()
    )
    assert list(chart.seams) == list(map(tuple, old["oriented_seams"]))
    y = np.zeros((len(chart.seams), len(old["train"])))
    for j, column in enumerate(old["response_columns"]):
        for i, value in column:
            y[i, j] = float(Fraction(value))
    return y @ np.linalg.solve(y[old["train"]], y.T)


def gaussian(k):
    lam, frame = np.linalg.eigh(k)
    assert np.sum(lam > 1e-10) == 26 and lam.min() > -1e-12 and lam.max() < 4
    values = np.where(lam > 1e-10, lam, 0)
    return (frame * np.sqrt(values / (1 - values / 4))) @ frame.T / (4 * CHI)


def prepare(chart):
    # Book only the preparation. Paths specify the electric mean at zero drive.
    graph = nx.Graph(chart.seams)
    graph.remove_edge(*LINK)
    paths = [nx.shortest_path(graph, i, LINK[0]) for i in COLOURS]
    mean = np.zeros(len(chart.seams), int)
    for path in paths:
        for i, j in zip(path, path[1:]):
            mean[chart.index[tuple(sorted((i, j)))]] += int(i < j) - int(i > j)
    assert {i: q for i, q in chart.divergence(mean.tolist()).items() if q} == {
        10: -3,
        36: 1,
        39: 1,
        74: 1,
    }
    s = chart.index[LINK]
    assert mean[s] == 0 and not chart.bridge(s)
    face = min(t for t, _ in chart.sides[s])
    drive = np.array(chart.circuit({face: chart.curl[face][s]}), int)
    assert drive[s] == 1 and not any(chart.divergence(drive.tolist()).values())
    return paths, mean, face, drive


def analytical(x, arm):
    d = CHI * J * (x + J / 2)
    w = np.hypot(G, d)
    scale = {"sharp": G**2, "other": -(G**2), "strict": G * d, "plus": -G * d}[arm]
    change = scale * (np.sin(w) / w) ** 2
    mean = scale * (1 - np.sinc(2 * w / pi)) / (2 * w**2)
    return np.stack((change, mean), axis=-1)


def direct(x, arm):
    # Duhamel derivative reads the entire integrated electric force from
    # the complex propagator. No sampled substeps and no transfer formula.
    v = np.array(ARMS[arm], float)
    v /= np.linalg.norm(v)
    q = np.array([x, x + J])
    h = CHI * np.diag(q * q) + G * np.array([[1, -1], [-1, 1]])
    u, du = expm_frechet(-1j * h, -2j * CHI * np.diag(q))
    z = u @ v
    mean = (1j * np.vdot(z, du @ v)) / (2 * CHI)
    assert abs(mean.imag) < 1e-12
    return [abs(z[1]) ** 2 - v[1] ** 2, (mean.real - x) / J - v[1] ** 2]


def compare(mu, variance, arm):
    z, a = roots_hermitenorm(48)
    estimate = a @ analytical(mu + sqrt(variance) * z, arm) / sqrt(2 * pi)
    z, b = roots_hermitenorm(28)
    independent = (
        b @ np.array([direct(x, arm) for x in mu + sqrt(variance) * z]) / sqrt(2 * pi)
    )
    np.testing.assert_allclose(estimate, independent, rtol=0, atol=3e-14)
    return estimate


def read(mounted=False):
    record = check_chart(mounted)
    chart = source.sphere_chart(
        f"level1-seed{source.SEED}", "registered", *source.archive(1)
    )
    s, t = chart.index[LINK], chart.index[HOME]
    k = bank(chart)
    cov = gaussian(k)
    # Check the measured response against an independent impulse, and
    # the vacuum against the momentum-sheared normal modes of the chart.
    impulse = [Fraction(int(j == s)) for j in range(len(chart.seams))]
    out, _ = source.advance(
        source.face_step(chart), impulse, [Fraction(0)] * chart.faces
    )
    gain = -out[t]
    assert gain and abs(float(gain) - k[t, s]) < 1e-13
    b = np.zeros((len(chart.seams), chart.faces))
    for i, col in enumerate(chart.curl):
        for j, sign in col.items():
            b[j, i] = sign / sqrt(chart.areas[i])
    eigen, vec = np.linalg.eigh(b.T @ b)
    nu = np.sqrt(eigen[1:] * (1 - eigen[1:] / 36))
    u = b @ vec[:, 1:]
    np.testing.assert_allclose(cov, 9 * (u / nu) @ u.T, rtol=0, atol=1e-12)
    assert abs(cov[chart.index[0, 16], chart.index[0, 16]]) < 1e-12
    paths, base, face, drive = prepare(chart)
    assert J == 3
    cols = repair_terms(6, 0)
    for collar in {t.collar for t in cols}:
        pair = [v for v in cols if v.collar == collar]
        assert {(v.left, v.right, v.flux) for v in pair} == {(5, 4, 0), (4, 5, 3)}
        assert sum(v.amplitude for v in pair) == 0
    rows = []
    for mu in (-1, 0, 1):
        mean = base + mu * drive
        free = (mean - k @ mean)[t]
        readings = {}
        for arm in ARMS:
            end, avg = compare(mu, cov[s, s], arm)
            initial = dict(sharp=0, other=1, strict=0.5, plus=0.5)[arm]
            reference = free - float(gain) * J * initial
            # Match the full field step to the same initial charge probabilities.
            check = source.advance(
                source.face_step(chart),
                [
                    Fraction(int(v)) + int(i == s) * J * Fraction(initial)
                    for i, v in enumerate(mean)
                ],
                [Fraction(0)] * chart.faces,
            )[0]
            assert abs(float(check[t]) - reference) < 1e-13
            delta = -float(gain) * J * avg
            readings[arm] = dict(
                lower_at_11=float(initial + end),
                average_change=float(avg),
                parked_home=float(reference),
                centre_only_home=float(free),
                change_from_centre_only=float(reference + delta - free),
                home=float(reference + delta),
                signed_change=float(delta),
                matched_final_kick=float(-float(gain) * J * end),
                exchange_then_field=float(-float(gain) * J * (0.5 - initial)),
                stopped_v4_then_field=float(-float(gain) * J * analytical(mu, arm)[0]),
                field_then_exchange=0.0,
            )
        for key in ("lower_at_11", "signed_change"):
            assert (
                abs(
                    readings["strict"][key]
                    + readings["plus"][key]
                    - readings["sharp"][key]
                    - readings["other"][key]
                )
                < 1e-13
            )
        rows.append(dict(mean=mu, readings=readings))
    return dict(
        level1=record,
        link=list(LINK),
        receiver=list(HOME),
        paths=paths,
        drive_face=int(face),
        gain=str(gain),
        variance=float(cov[s, s]),
        price=CHI,
        exchange=G,
        increment=J,
        records=rows,
    )


if __name__ == "__main__":
    cli(read, __file__)
