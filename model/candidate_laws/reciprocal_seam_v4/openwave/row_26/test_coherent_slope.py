"""Separate the resolved score entropy from the coherent regional entropy."""

from flint import arb, ctx
import numpy as np
from . import one_visit, survey_kernel as s


def test_interval_slope():
    with ctx.workprec(160):
        beta = s.calibration()[2]
        p = s.reference()[1]
        assert p[2] - p[0] > arb(".13665")
        k = arb(3).sqrt() / 2
        w = (-beta * 3 / 2).exp()
        z = 10 + 16 * w * (beta * k).cosh() + w * w
        low, high = 8 * w * (k * beta).exp() / z, 8 * w * (-k * beta).exp() / z
        d = k * (high - low)
        e = [x - sum(p) / 3 for x in p]
        r = (sum(x * x for x in e) / 96 + d * d / 192).sqrt()
        u = (low + high) / 16
        assert u - r > arb(".000825")
        factor = (r / u).atanh() / r
        mid = -(u * u - r * r).log() / 2
        slope = (mid - z.log()) / 6 - factor * (e[2] / 24 + d / 48)
        assert arb(".525597") < slope < arb(".525599")
        assert arb(".604416") < beta / 2 < arb(".604417")
        assert beta / 2 - slope > arb(".07881")
        # Range of four bin weights and L1 gain on three pair odds.
        assert 0 < mid - z.log() + factor * d * k / 12
        assert mid - z.log() - factor * d * k / 12 < arb("4.11")
        assert 3 * beta < arb("3.63") and factor * sum(map(abs, e)) / 6 < arb("2.77")


def pair(i, j):
    eye = np.eye(27)
    swap = eye.reshape(3, 3, 3, 27).swapaxes(i, j).reshape(27, 27)
    odd = (eye - swap) / 2
    match = np.zeros_like(odd, dtype=complex)
    for frame in one_visit.bases():
        for v in frame.T:
            ray = np.outer(v, v.conj())
            a, b, c = [ray if k in (i, j) else np.eye(3) for k in range(3)]
            match += np.kron(a, np.kron(b, c)) / 4
    np.testing.assert_allclose(eye - 2 * match, odd, atol=2e-14, rtol=0)
    return odd


def test_detector_and_modular_readings():
    m = s.m
    odds = np.stack([pair(0, 1), pair(1, 2), pair(0, 2)])
    contrasts = list(m.delta())
    for t, cut, region, sites in [(1, "A", 0, [1, 2, 3]), (2, "B", 1, [4, 3, 2])]:
        rho = m.e.triples(s.full_reference(cut))[region]
        change = m.local(contrasts[t], sites)
        u = m.e.labels(cut)
        frames = np.split(u, [10, 18, 26], axis=1)
        bands = np.stack([w @ w.conj().T for w in frames])
        ps, pl, ph, pa = bands
        pm = pl + ph
        k = np.sqrt(3) / 2
        d = k * (ph - pl)
        # The two pair measurements see an operator with no diagonal band.
        detector = odds[2] - odds[0]
        np.testing.assert_allclose(
            detector, pl @ detector @ ph + ph @ detector @ pl, rtol=0, atol=2e-14
        )
        narrow = sum(p @ rho @ p for p in bands)
        assert abs(np.trace(detector @ narrow)) < 1e-13
        assert abs(np.trace(detector @ rho) - 0.13665478) < 1e-7
        p = np.einsum("ijk,kj->i", odds, rho).real
        e = p - p.mean()
        labels = np.einsum("ijk,kj->i", bands, rho).real
        sym, low, high, alt = labels
        mean = (low + high) / 16
        dev = k * (high - low)
        r = np.sqrt((e @ e) / 96 + dev**2 / 192)
        off = np.einsum("k,kij->ij", e, odds) / 6 + dev * d / 12
        np.testing.assert_allclose(off @ off, r * r * pm, atol=1e-14, rtol=0)
        np.testing.assert_allclose(
            sym * ps / 10 + mean * pm + alt * pa + off, rho, rtol=0, atol=1e-14
        )
        surprisal = (
            -np.log(sym / 10) * ps
            - np.log(alt) * pa
            - 0.5 * np.log(mean**2 - r**2) * pm
            - np.arctanh(r / mean) / r * off
        )
        diagonal = (
            u @ np.diag(-np.log((u.conj().T @ rho @ u).diagonal().real)) @ u.conj().T
        )
        np.testing.assert_allclose(
            np.einsum("ijk,kj->i", odds, change), [0, 0, 1 / 4], atol=1e-14, rtol=0
        )
        np.testing.assert_allclose(
            np.einsum("ijk,kj->i", [ps, pm, pa, d], change),
            [-1 / 6, 1 / 6, 0, 1 / 4],
            atol=1e-14,
            rtol=0,
        )
        responses = []
        for reference, h, target in [
            (rho, surprisal, 0.525597911943),
            (narrow, diagonal, 0.604416622489),
        ]:
            values, w = np.linalg.eigh(reference)
            np.testing.assert_allclose(
                h, -(w * np.log(values)) @ w.conj().T, atol=5e-13, rtol=0
            )
            assert abs(np.trace(h @ change) - target) < 1e-11

            # Independent small departures in both signs on this stop.
            def entropy(r):
                v = np.linalg.eigvalsh(r)
                return -v @ np.log(v)

            step = 1 / 300000
            actual = change if reference is rho else sum(p @ change @ p for p in bands)
            slope = (
                entropy(reference + step * actual) - entropy(reference - step * actual)
            ) / (2 * step)
            assert abs(slope - target) < 2e-7
            # Supplied weak binary effect at strength 1/4.
            eye = np.eye(27)
            plus = eye / 2 + (h - 4 * eye) / 32
            assert np.min(np.linalg.eigvalsh(plus)) > 3 / 8
            assert np.max(np.linalg.eigvalsh(plus)) < 5 / 8
            responses.append(np.trace(plus @ change).real)
        assert responses[1] - responses[0] > 0.00246
