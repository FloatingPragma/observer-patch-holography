"""First-sweep prices, second-sweep interference and blind field controls."""

from itertools import combinations
import json
from math import hypot, pi, sin

import networkx as nx
import numpy as np
import pytest
from scipy.linalg import expm

from ...dynamics import Sector
from . import member_correlation as members

G = pi / 4
EYE = np.eye(3)
SLOTS = (1, 4, 5)


def guide(f, vacancy=None):
    # CBACDB in canonical catalogue order. Keep the exterior fixed. The strict
    # write has reversed orientation at 01 and 35. Quiet 02 and 45 start alike.
    word = [5, 4, 5, 5, 4, 4]
    if vacancy is not None:
        word[vacancy] = 0
    s = Sector(
        [(0, 1), (3, 5), (0, 2), (4, 5), (2, 4)],
        dict(enumerate(word)),
        [-f - 3, -f - 3, f, f, f],
    )
    assert s.layers == ((0, 1), (2, 3), (4,))
    return s


def columns(s):
    # Keep a coherent launch across the three one-vacancy placements, in this
    # order regardless of how Sector enumerates the reachable words.
    labels = (5, 4, 5, 5, 4, 4)
    rows = [
        s.words.index(tuple(0 if j == k else w for j, w in enumerate(labels)))
        for k in SLOTS
    ]
    return np.eye(len(s.words))[:, rows]


def price(s, v):
    # Evaluate every active exchange before its visit. Retain full electric
    # evolution, subtracting its diagonal only in the observed price.
    k = np.zeros((v.shape[1], v.shape[1]), dtype=complex)
    for active in s.layers:
        h = s._generator(active)
        k += v.conj().T @ (h - np.diag(s.electric)) @ v
        v = expm(-1j * h) @ v
    return k


def transfer(e, d):
    h = hypot(G, ((e + d) ** 2 - e**2) / 216)
    return (G * sin(h) / h) ** 2


@pytest.mark.parametrize("f", [0, -1])
def test_imaginary_price(f):
    s = guide(f, 1)
    intact = guide(f)
    assert s.exterior == intact.exterior
    k = price(s, columns(s)) - price(intact, intact.launch()[:, None]).item() * EYE

    # The neutral contacts are 45 on a 35 stay (probability a), then 24 if
    # 01 and 02 transfer (t), and either 35 stays or 35 transfers but 45 stays
    # given L at 5 (probability b). A neutral 45 turn transforms the subsequent
    # odd vector i-j on pulling it back by T†, T=(1-i)I/2+(1+i)S45/2.
    a = 1 - transfer(-f - 3, 3)
    b = 1 - transfer(f, -3)
    t = (1 - a) * (1 - b)
    i, j, q = EYE
    z = i - (1 + 1j) * j / 2 - (1 - 1j) * q / 2
    expected = G * (
        a * np.outer(j - q, j - q)
        + t * (a * np.outer(z, z.conj()) + (1 - a) * b * np.outer(i - j, i - j))
    )
    np.testing.assert_allclose(k, expected, atol=1e-13, rtol=0)
    np.testing.assert_allclose(k @ np.ones(3), 0, atol=1e-13, rtol=0)
    # Each cyclic imaginary entry is positive. The +i launch has the lower
    # reading. Both probes agree on the real part inferred from sharp labels.
    legs = k[[0, 1, 2], [1, 2, 0]].imag
    np.testing.assert_allclose(legs, G * t * a / 2, atol=1e-13, rtol=0)
    plus, minus = (i + 1j * j) / np.sqrt(2), (i - 1j * j) / np.sqrt(2)
    signed = np.vdot(minus, k @ minus) - np.vdot(plus, k @ plus)
    assert abs(signed - G * t * a) < 1e-13 and signed.real > 0.097
    if f == 0:
        assert abs(k[0, 1].imag / G - 0.06246224) < 1e-8


@pytest.mark.parametrize("f", [0, -1])
def test_unread_lower_word_at_sweep_boundary(f):
    s = guide(f, 1)
    codes = (np.array(s.words) == 5) @ (1 << np.arange(6))
    masks = np.unique(codes)[:, None] == codes
    assert masks.shape == (20, 60)
    gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
    v = gates[2] @ gates[1] @ gates[0] @ columns(s)
    # Retain one pointer per complete L word, with no measurement of U vs V
    # and no feedback. Each conditional input has a sharp L layout. Reapply
    # the fresh-edge argument, so all 20 terminal effects must be scalar at
    # every stop of sweep two. The unmarked control retains interference.
    copied = v[None, :, :] * masks[:, :, None]
    for gate in gates:
        copied = gate @ copied
        v = gate @ v
        effects = np.einsum("rsi,os,rsj->oij", copied.conj(), masks, copied)
        np.testing.assert_allclose(effects.sum(axis=0), EYE, atol=2e-13, rtol=0)
        np.testing.assert_allclose(
            effects, effects[:, 0, 0, None, None] * EYE, atol=2e-13, rtol=0
        )
        free = np.einsum("si,os,sj->oij", v.conj(), masks, v)
        assert np.linalg.norm(free - free[:, 0, 0, None, None] * EYE) > 0.01


WORDS = list(combinations(range(6), 3))


def sample(group, f):
    x = next(
        x
        for x in json.loads(members.OUT.read_bytes())["inputs"]["examples"]
        if x["group"] == group
    )
    intact = members.guide(x, f)
    slots = np.flatnonzero(np.array(intact.initial) == 4)
    launches = [
        tuple(0 if j == k else w for j, w in enumerate(intact.initial)) for k in slots
    ]
    s = Sector(intact.edges, dict(enumerate(launches[0])), intact.fluxes[0])
    v = np.eye(len(s.words))[:, [s.words.index(w) for w in launches]]
    k = price(s, v) - price(intact, intact.launch()[:, None]).item() * EYE
    gates = [expm(-1j * s._generator(layer)) for layer in s.layers]
    for gate in gates:
        v = gate @ v
    lower = np.array(s.words) == 5

    # On any such tree the first unlike edge sees the initial sharp L
    # positions. Earlier turns on equal-charge labels can rotate neutral
    # amplitudes but leave the L test untouched. The field oriented from L
    # to neutral is f or -f-3. Both give the same transfer probability.
    # No other contact changes the L tally on this side of the edge, so
    # terminal first-sweep counts on a *separate* copy recover that event.
    initial = np.array(s.initial) == 5
    j = next(
        j
        for layer in s.layers
        for j in layer
        if initial[s.edges[j][0]] != initial[s.edges[j][1]]
    )
    a, b = s.edges[j]
    e = s.fluxes[0][j] * (1 if initial[a] else -1)
    assert e in (f, -f - 3)
    graph = nx.Graph(s.edges)
    graph.remove_edge(a, b)
    bank = sorted(nx.node_connected_component(graph, a))
    changed = v[lower[:, bank].sum(axis=1) != initial[bank].sum()]
    np.testing.assert_allclose(
        changed.conj().T @ changed, transfer(f, 3) * EYE, atol=2e-13, rtol=0
    )
    # The later copies undergo no intermediate observation.
    masks = np.all(lower[:, WORDS], axis=2)
    effects = []
    for gate in gates:
        v = gate @ v
        effects.append(np.einsum("ia,ij,ib->jab", v.conj(), masks, v))
    return k, np.array(effects)


def word_234(f):
    # DADDAA. At the second strict layer the lower counts on 01,24,35
    # must be 0,2,1, so the preceding 02 must transfer from 0, and 45
    # must keep its charges. The first strict layer therefore transfers
    # 01, keeps 24, and allows either history on 35. Both 35 histories
    # induce the same neutral operation. Keep the intervening phases.
    h = np.diag([f**2, (f + 3) ** 2]) / 108 + G * np.array([[1, -1], [-1, 1]])
    c = expm(-1j * h)[1, 1]
    p = transfer(f, 3)
    return (
        p**3
        * (1 - p) ** 2
        * abs(np.exp(-2j * f**2 / 108) + c * np.exp(-1j * (f + 3) ** 2 / 108)) ** 2
    )


@pytest.mark.parametrize(
    "group,word,threshold",
    [
        (4078072624, (0, 2, 4), 0.041),
        (4078970365, (0, 1, 4), 0.077),
        (4077605815, (2, 3, 4), 0.07414),
    ],
)
def test_one_terminal_word_selects_field(group, word, threshold):
    assert transfer(-1, 3) - transfer(0, 3) > 0.00026
    for f in (0, -1):
        _, responses = sample(group, f)
        effect = responses[-1, WORDS.index(word)]
        sign = 1 if (f == -1) != (group == 4078970365) else -1
        assert min(np.linalg.eigvalsh(sign * (effect - threshold * EYE))) > 0.002
        if group == 4077605815:
            np.testing.assert_allclose(effect, word_234(f) * EYE, atol=1e-13, rtol=0)


def test_common_linear_weights_unstable():
    # Subtract even the exactly matched intact baseline at each field. Four
    # coordinates suffice per field. Each coordinate is bounded by the
    # operator norm. Include every word at BOTH stops of the second sweep.
    def coordinates(m):
        return np.array([m[..., j, j].real for j in range(3)] + [m[..., 0, 1].imag])

    rows, targets = [], []
    for f in (0, -1):
        k, effects = sample(4077605815, f)
        e = effects.reshape(-1, 3, 3)
        baseline = e.sum(axis=(1, 2)).real / 3
        rows.append(coordinates(e - baseline[:, None, None] * EYE))
        targets.append(coordinates(k))
    a, b = np.vstack(rows), np.concatenate(targets)
    y = np.array(
        [
            -0.22757742,
            0.19922017,
            -0.22469690,
            -0.54388811,
            0.28710433,
            -0.20237630,
            0.19397923,
            0.63340656,
        ]
    )
    # A full row rank permits an exact common solution. However, for every
    # coefficient vector w with worst operator residual R, |yb| is at most
    # ||y||_1 R + ||yA||_inf ||w||_1. Even the best w fails the requested
    # R + 1e-5 ||w||_1 certificate. This does not exclude nonlinear tests.
    assert min(np.linalg.svd(a[:, -20:], compute_uv=False)) > 5e-7
    assert abs(y @ b) > 0.04427 and np.sum(abs(y)) < 2.513
    assert np.max(abs(y @ a)) < 3.15e-7
    assert 0.04427 / 2.513 > 0.0176
