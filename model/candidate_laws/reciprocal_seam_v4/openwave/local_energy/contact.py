"""Finite paths of a pulsed charge comparison with no occupation truncation."""

from math import pi, sqrt

import numpy as np

from ...source import check_chart
from ...research.free_records.box import cli
from ..joint_field.vacuum import H, G, CHI, J, modes, bank

NAMES = ("at_10", "at_11", "strict", "even", "plus_i", "minus_i")


def prepare():
    return np.array(
        [[1, 0, 1, 1, 1, 1], [0, 1, -1, 1, 1j, -1j], [0, 0, 0, 0, 0, 0]], complex
    ) / np.sqrt([1, 1, 2, 2, 2, 2])


def rotation(tip, angle=G):
    flip = np.eye(3)
    flip[[0, tip]] = flip[[tip, 0]]
    return np.exp(-1j * angle) * (np.cos(angle) * np.eye(3) + 1j * np.sin(angle) * flip)


def coefficients():
    c, sites, w, a, k, v, lift, rot, e = modes()
    axes = (w / np.sqrt(a) @ v) / np.sqrt(k)
    scale = np.diag(axes.T @ lift)
    assert np.min(scale) > 0
    increments = np.zeros((3, len(e)))
    increments[1, sites[0]] = increments[2, sites[1]] = J

    def electric(y):
        # Add y to the electric mean with zero change of face flux.
        return ((y @ axes) / (2 * scale)) * (1 - 0.5j * k * H**2 / rot.imag)

    full = e + increments
    dc = CHI * (np.sum(full**2, axis=1) - np.sum((full @ axes) ** 2, axis=1))
    np.testing.assert_allclose(
        dc + (abs(electric(full)) ** 2) @ rot.imag,
        CHI * (full**2).sum(axis=1),
        atol=1e-13,
        rtol=0,
    )
    return rot, dc, electric(e), electric(increments), CHI * (e @ e)


def path(rule, tip):
    # First matrix, exposure, second matrix. Splits can have two exposures.
    r = rotation(tip)
    if rule == "echo":
        return [(0, r), (1, r.conj().T)]
    if rule == "held":
        return [(1, np.eye(3))]
    return [(rule, r), (1 - rule, np.eye(3))]


def move(t, records, seq):
    for duration, matrix in seq:
        updated = {}
        for (i, history), v in records.items():
            h = list(history)
            if i:
                h[2 * t + i - 1] += duration
            for j, z in enumerate(matrix[:, i]):
                if abs(z) < 1e-14:
                    continue
                key = (j, tuple(h))
                updated[key] = updated.get(key, 0) + z * v
        records = updated
    return records


def run(rule, order):
    f, mu = bank(len(order))
    rot, dc, start, offset, baseline = coefficients()
    records = {
        (i, (0.0,) * (2 * len(order))): v for i, v in enumerate(prepare()) if v.any()
    }
    reports = []
    for t, tip in enumerate(order):
        records = move(t, records, path(rule, tip))
        records = {key: v for key, v in records.items() if max(abs(v)) > 1e-14}
        history = list(dict.fromkeys(h for _, h in records))
        index = {h: i for i, h in enumerate(history)}
        v = np.zeros((len(history), 3, len(NAMES)), complex)
        for (i, h), amp in records.items():
            v[index[h], i] = amp
        x = np.array(history)
        drives = f[:-1, :2].reshape(-1, len(rot))
        impulses = -1j * 2 * J * CHI * x[:, :, None] * drives
        phase = np.sum(
            ((impulses.cumsum(axis=1) - impulses).conj() * impulses).imag, axis=(1, 2)
        )
        phase -= x @ (CHI * (J**2 + 2 * J * mu[:-1, :2].ravel()))
        v *= np.exp(1j * phase)[:, None, None]
        d = impulses.sum(axis=1)
        gram = d.conj() @ d.T
        diag = np.diag(gram).real
        overlap = np.exp(gram - (diag[:, None] + diag[None, :]) / 2)
        home = d @ f[t + 1, 2].conj()
        remote = (home.conj()[:, None] + home[None, :]) * overlap
        # All terminal histories at one address are coherent displacements
        # of the same c5 vacuum. Evaluate the normal-ordered free quadratic.
        coherent = (start + d) * rot.conj() ** (t + 1)
        energy = []
        for j in range(3):
            a = coherent + offset[j]
            energy.append(overlap * ((a.conj() * rot.imag) @ a.T + dc[j] - baseline))

        def expect(amp, kernel):
            z = (amp.conj() * (kernel @ amp)).sum(axis=0)
            assert np.max(abs(z.imag)) < 2e-12
            return z.real

        def field_price(r):
            w = np.einsum("ij,hjc->hic", r, v)
            return sum(expect(w[:, j], energy[j]) for j in range(3))

        p = np.array([expect(v[:, j], overlap) for j in range(3)])
        np.testing.assert_allclose(p.sum(axis=0), 1, atol=2e-13, rtol=0)
        odd = expect((v[:, 0] - v[:, tip]) / sqrt(2), overlap)
        response = sum(expect(v[:, j], remote) for j in range(3))
        prices = np.array(
            [field_price(r) for r in (np.eye(3), rotation(1), rotation(2))]
        )
        reports.append(
            dict(
                count=t + 1,
                locations=p.T.tolist(),
                odd=odd.tolist(),
                home=response.tolist(),
                field=prices[0].tolist(),
                joint=(prices[0] + 2 * G * odd).tolist(),
                dressed_A=prices[1].tolist(),
                dressed_B=prices[2].tolist(),
            )
        )
    return reports


def read(mounted=False):
    c = check_chart(mounted)
    assert abs(G - pi / 4) < 1e-15
    before = prepare()
    initial = CHI * J**2 * abs(before[1]) ** 2 + G * abs(before[0] - before[1]) ** 2
    pulses = []
    for p in (0, 0.25, 0.5, 0.75, 1):
        obs = run(p, [1])[0]
        delta = np.array(obs["joint"]) - initial
        pulses.append(
            dict(
                fraction=p,
                readings=obs,
                residual=delta.tolist(),
                mixed=float(delta[:2].mean()),
            )
        )
    echo = run("echo", [1] * 4)
    control = run("held", [1] * 4)
    energy = CHI * J**2 * abs((rotation(1) @ before)[1]) ** 2
    for q, h in zip(echo, control, strict=True):
        np.testing.assert_allclose(q["dressed_A"], energy, atol=1e-12, rtol=0)
        np.testing.assert_allclose(
            q["home"], h["home"][1] * energy / (CHI * J**2), atol=1e-12, rtol=0
        )
    alt = run("echo", [1, 2, 1, 2])
    start = energy
    residuals = []
    for j, item in enumerate(alt):
        key = ("dressed_A", "dressed_B")[j % 2]
        np.testing.assert_allclose(item[key], start, atol=1e-12, rtol=0)
        start = np.array(item[("dressed_B", "dressed_A")[j % 2]])
        if j < 3:
            residuals.append((start - item[key]).tolist())
    return dict(
        manifest=c["manifest_sha256"],
        names=list(NAMES),
        unit=CHI,
        initial=initial.tolist(),
        pulses=pulses,
        echo=echo,
        initial_echo=energy.tolist(),
        held=control,
        alternating=alt,
        changes_at_switch=residuals,
    )


if __name__ == "__main__":
    cli(read, __file__)
