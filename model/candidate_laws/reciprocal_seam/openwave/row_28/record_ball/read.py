"""Observable colour signs on the two-cut Level 202 guide."""

import argparse
from math import acosh, cos, sin, pi, sqrt
import json
from pathlib import Path
import networkx as nx
import numpy as np
from scipy.linalg import expm
from ....electric import CHARGE_THIRDS, swap_term
from ..light_area.collective import pilot

HERE = Path(__file__).resolve().parent
IDENTITY = np.eye(2, dtype=complex)
X, Y, Z = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])
PAULI = (X, Y, Z)
D, H, VISITS = 1 / 4, 1 / 16, 32


def path(root):
    src, _, _, _, _, _, g, _, _ = pilot.geometry(root)
    a = pilot.HOME
    b = min(g[a])
    k, j = [min(set(g[i]) - {v}) for i, v in ((a, b), (b, a))]
    sites = [k, a, b, j]
    ds = nx.multi_source_dijkstra_path_length(g, sites)
    reserve = sorted(set(g) - set(sites), key=lambda i: (ds[i], i))[:4]
    labels = dict(zip(sites + reserve, [1, 1, 2, 1, 1, 1, 5, 5], strict=True))
    tree = nx.bfs_tree(g.subgraph(labels), a, sort_neighbors=sorted).to_undirected()
    assert all(tree.has_edge(i, other) for i, other in zip(sites, sites[1:]))
    flux = pilot.act.gate.fields(tree, labels)
    assert len(flux) == 7
    for i, v in labels.items():
        assert (
            sum((int(x == i) - int(y == i)) * f for (x, y), f in flux.items())
            == CHARGE_THIRDS[v]
        )
    for value in set(flux.values()):
        assert np.array_equal(swap(value), swap())
    return dict(
        release=src["release"],
        manifests=src["manifests_sha256"],
        ports=src["ports_sha256"],
        sites=sites,
        reserve=reserve,
        fields=[[x, y, int(f)] for (x, y), f in flux.items()],
    )


def swap(z=0):
    s = np.zeros((4, 4))
    for left in [1, 2]:
        for r in [1, 2]:
            b = swap_term(left, r, z)
            assert b.flux == z
            s[2 * (b.left - 1) + b.right - 1, 2 * (left - 1) + r - 1] = b.amplitude
    return s


def exchange(h):
    return expm(-0.5j * (h % (2 * pi)) * (np.eye(4) - swap()))


def opening(s):
    return exchange(s)[:, 1].reshape(2, 2)


def signs(rho):
    reports = np.array(
        [
            [np.trace((IDENTITY + b * axis) @ rho).real / 2 for b in (1, -1)]
            for axis in PAULI
        ]
    )
    assert reports.min() > -1e-11 and np.allclose(
        reports.sum(axis=1), 1, atol=1e-11, rtol=0
    )
    return reports[:, 0] - reports[:, 1]


def marginal(g):
    return g @ g.conj().T


def hand(pair, d, h, n, erase=False):
    u = exchange(d)
    if erase:
        pair = np.diag(pair.diagonal())
    input_a = np.trace((u @ pair @ u.conj().T).reshape(2, 2, 2, 2), axis1=1, axis2=3)
    probe = np.ones((2, 2)) / 2
    v = exchange(h)
    for i in range(n):
        probe = np.trace(
            (v @ np.kron(probe, input_a) @ v.conj().T).reshape(2, 2, 2, 2),
            axis1=1,
            axis2=3,
        )
        if not i:
            first = signs(probe)
    return first, signs(probe)


def twin(g, erase=False, n=VISITS, d=D, h=H):
    w = g.reshape(4)
    pair = np.outer(w, w.conj())
    left, right = [hand(pair, t, h, n, erase) for t in (-d, d)]

    def phase(a):
        x, y, _ = a
        return np.angle(x - 1j * y)

    return (right[0][1] - left[0][1], phase(left[1]) - phase(right[1]), left, right)


def calibrated(g, ref):
    # Local unitary frames on copies using complete pair tomography.
    # No s, distance or predicted clock rate is passed to the hand.
    terms = [IDENTITY, X, Y, Z]
    sigma = np.outer(g.flatten(), g.flatten().conj())
    density = np.zeros((4, 4), complex)
    for u in terms:
        for v in terms:
            obs = np.kron(u, v)
            density += np.trace(sigma @ obs).real * obs / 4
    values, axes = np.linalg.eigh(density)
    assert abs(values[-1] - 1) < 1e-10
    recovered = axes[:, -1].reshape(2, 2)
    left, _, right = np.linalg.svd(recovered)
    aligned = left.conj().T @ recovered @ right.conj().T @ np.array([[0, 1], [1j, 0]])
    return twin(aligned, n=1)[0] / ref


def analyser(h, angle=pi / 2):
    basis = np.array(
        [[cos(angle / 2), sin(angle / 2)], [sin(angle / 2), -cos(angle / 2)]]
    )
    u = exchange(h).reshape(2, 2, 2, 2)
    return [np.einsum("j,ijk->ik", v, u[:, :, :, 0]) for v in basis]


def frame(g, ops, axis):
    # g = sqrt(rho) V. Rotate the effect to the chosen axis in this frame.
    left, _, right = np.linalg.svd(g)
    effect = ops[0].conj().T @ ops[0]
    _, source = np.linalg.eigh(effect.T)
    _, target = np.linalg.eigh(axis)
    return (left @ right).conj().T @ target @ source.conj().T


def branch(g, ops, axis):
    turned = g @ frame(g, ops, axis)
    out = []
    for k in ops:
        state = turned @ k.T
        prob = float(np.vdot(state, state).real)
        out.append((prob, state / sqrt(prob)))
    assert abs(sum(p for p, _ in out) - 1) < 1e-12
    return out


def optical(x, y):
    c = (1 - x @ y) / sqrt((1 - x @ x) * (1 - y @ y))
    return acosh(max(1, c))


def rounded(x):
    return round(float(x), 10) + 0.0


def vector(x):
    return list(map(rounded, x))


def calibration(ref):
    rows = []
    for a in [0, pi / 6, pi / 4, pi / 3, pi / 2]:
        g = opening(a)
        rho = marginal(g)
        x = signs(rho)
        s, phase, lhs, rhs = twin(g)
        zero = twin(g, True)[0]
        odd = np.trace(np.kron(rho, rho) @ (np.eye(4) - swap()) / 2).real
        # Independent static phase hand starting at X, with no sample contacts.
        isolated = expm(-0.5j * VISITS * H * Z) @ np.ones(2) / sqrt(2)
        plain = signs(np.outer(isolated, isolated.conj()))
        # Instantaneous probabilities from differentiating the native generator.
        dg = (-0.5j * (np.eye(4) - swap()) @ g.flatten()).reshape(2, 2)
        dr = 2 * np.trace(Z @ dg @ g.conj().T).real
        angular = []
        for axis, read in [(Y, X), (X, Y)]:
            diff = -0.5j * (axis @ rho - rho @ axis)
            angular.append(np.trace(read @ diff).real ** 2)
        assert abs(s / ref - 2 * sqrt(max(0.0, odd))) < 1e-10 and abs(zero) < 1e-12
        rows.append(
            dict(
                angle=rounded(a),
                means=vector(x),
                radial_info=rounded(dr**2 / (1 - x[2] ** 2)) if a else None,
                angular_info=vector(angular),
                hand_XYZ=[[vector(v) for v in seen] for seen in (lhs, rhs)],
                mark_ratio=rounded(s / ref),
                phase=rounded(phase),
                dephased=rounded(zero),
                odd_probability=rounded(odd),
                isolated=vector(plain),
            )
        )
    return rows


def tree(h, axes, ref):
    start = opening(pi / 2)
    ops = analyser(h)
    layer = [("", start, 1.0)]
    step = None
    errors = []
    reverse = []
    nodes = []
    for index, axis in enumerate(axes):
        new = []
        for word, g, weight in layer:
            before = signs(marginal(g))
            branches = branch(g, ops, axis)
            mean = np.zeros(3)
            for j, (p, b) in enumerate(branches):
                tag = word + "+-"[j]
                x = signs(marginal(b))
                mean += p * x
                step_here = optical(before, x)
                if step is None:
                    step = step_here
                rate = calibrated(b, ref)
                # All words predicted from the first measured step and their own hand.
                expected = (0.5 / np.cosh(step)) ** len(tag) / rate
                errors.extend([abs(expected - weight * p), abs(step_here - step)])
                if index == 0:
                    back = branch(b, ops, axis)
                    rev = back[1 - j][0]
                    assert np.linalg.norm(signs(marginal(back[1 - j][1]))) < 1e-11
                    assert abs(sqrt(rev / p) - rate) < 1e-11
                    reverse.append(rounded(rev))
                new.append((tag, b, weight * p))
                nodes.append(
                    dict(
                        word=tag,
                        probability=rounded(weight * p),
                        means=vector(x),
                        hand=rounded(rate),
                        distance=rounded(optical(np.zeros(3), x)),
                    )
                )
            errors.append(np.linalg.norm(before - mean))
        assert abs(sum(v for _, _, v in new) - 1) < 1e-12
        layer = new
    assert max(errors) < 1e-10
    return dict(step=rounded(step), reverse=reverse, records=nodes)


def record(root=None):
    src = path(root)
    ref = twin(opening(pi / 2), n=1)[0]
    data = calibration(ref)
    series = []
    for h in (pi / 3, pi / 5):
        unbalanced = branch(opening(pi / 2), analyser(h, 0), Z)
        readings = []
        for p, g in unbalanced:
            v = signs(marginal(g))
            readings.append(dict(p=rounded(p), radius=rounded(np.linalg.norm(v))))
        series.append(
            dict(
                angle=rounded(h),
                straight=tree(h, [Z] * 4, ref),
                turn=tree(h, [Z, X, Y, Z], ref),
                input_basis=readings,
            )
        )
    return dict(
        **src,
        extra=D,
        hand_angle=H,
        visits=VISITS,
        reference=rounded(ref),
        settings=data,
        families=series,
        check_tolerance=1e-10,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--mounted", type=Path)
    print(json.dumps(record(parser.parse_args().mounted), indent=2))
