"""Reconstruct a field price and its causal response from returned-charge fringes."""

from hashlib import sha256
from itertools import product
from pathlib import Path
import subprocess
import sys

import numpy as np

from ....reciprocal_seam.electric import swap_term
from ...research.free_records.box import cli
from ...source import check_chart
from ..joint_field.vacuum import CHI, H, J, KAPPA, LINKS

LDC = Path(__file__).resolve().parents[6] / "large-defect-collider/science/sphere_light"
STOPS = 5


def collider(include_third=False):
    # Use the Collider's own field reader. Keep its orientation until readout.
    sys.path.insert(0, str(LDC))
    try:
        import chart
        import light
    finally:
        sys.path.pop(0)
    for mod in [chart, light]:
        assert Path(mod.__file__).resolve().parent == LDC.resolve()
    data = chart.load_wiring(
        subprocess.check_output(["node", str(LDC / "export_wiring.mjs"), "1"])
    )
    c = chart.build(data)
    assert int(c.seed) == 2026120113 and (c.S, c.F) == (105, 27)
    step = light.Stepper(c)
    assert step.h == H
    edges = list(zip(map(int, c.seam_a), map(int, c.seam_b), strict=True))

    def unit(a, b):
        x = np.zeros(c.S)
        if (a, b) in edges:
            x[edges.index((a, b))] = 1
        else:
            x[edges.index((b, a))] = -1
        return x

    rows = np.array([unit(*edge) for edge in LINKS])
    mean = -3 * unit(10, 36) - unit(36, 39) - unit(36, 74)
    if include_third:
        return step, rows, mean, unit(10, 36)
    return step, rows, mean


def signal(step, rows, word, initial=None):
    """+3 on the visited link at the start, -3 at the end of each interval."""
    e = np.zeros(len(rows[0])) if initial is None else initial.copy()
    b = np.zeros(len(step.area))
    records = [rows @ e]
    for ch in word:
        if ch != ".":
            assert ch in "AB"
            i = "AB".index(ch)
            label = [4, 0][i]
            forward = swap_term(5, label)
            back = swap_term(forward.left, forward.right, forward.flux)
            assert (forward.flux, back.left, back.right, back.flux) == (J, 5, label, 0)
            e += J * rows[i]
        step.step(e, b)
        if ch != ".":
            e -= J * rows[i]
        records.append(rows @ e)
    return e, b, np.array(records)


def price(step, e, b):
    return float(CHI * (e @ e + b @ (step.area * b) - H * e @ (step.C @ b)))


def amplitudes(step, displacements):
    """Coherent amplitudes in the canonical shear of each noncentral mode."""
    root = np.sqrt(step.area)
    u, s, vh = np.linalg.svd(step.C.toarray() / root, full_matrices=False)
    active = s > 1e-9
    assert sum(active) == 26 and max(s) * H < 2
    f = s[active]
    e, b = map(np.array, zip(*displacements, strict=True))
    x = e @ u[:, active]
    z = (b * root) @ vh[active].T
    np.testing.assert_allclose(x @ u[:, active].T, e, atol=1e-12, rtol=0)
    np.testing.assert_allclose(z @ vh[active], b * root, atol=1e-12, rtol=0)
    d = H * f
    xi = x * np.sqrt(1 - d * d / 4)
    return (xi + 1j * (z - d * x / 2)) / np.sqrt(2 * KAPPA * f * np.sqrt(1 - d * d / 4))


def banks(overlap):
    return [float((1 + v) * 0.5) for v in (overlap.real, overlap.imag)]


def fringe(bank):
    return (2 * bank[0] - 1) + 1j * (2 * bank[1] - 1)


def overlaps(a, b, phase=0.0):
    return np.exp(
        (1j * phase) + np.vdot(a, b) - (np.vdot(a, a).real + np.vdot(b, b).real) / 2
    )


def decode(blank, ab):
    """Only two plus probabilities per comparison. No wiring or rate required."""
    single = np.array([fringe(p) for p in blank])
    diag = -2 * np.log(abs(single))
    assert min(diag) > 0 and max(diag) < np.pi
    m = np.diag(diag).astype(complex)
    for i, j, bank in ab:
        assert i < j
        m[i, j] = np.log(fringe(bank) / (single[i].conjugate() * single[j]))
        m[j, i] = m[i, j].conjugate()
    assert len(ab) == len(single) * (len(single) - 1) // 2
    return m


def mask(word):
    return np.array([[int(x == a) for a in "AB"] for x in word], float).ravel()


def prediction(g, word, chi):
    v = mask(word)
    after = mask("." + word[:-1])
    assert word[-1] == "."
    p = float(v @ g.imag @ after)
    # Use translated legs to read the two free-field changes. The returned
    # charge is at 10 when a terminal electric reading is taken.
    response = [np.zeros(2)]
    for i in range(1, len(word)):
        response.append(-v[: 2 * i] @ g.imag[: 2 * i, 2 * i : 2 * i + 2] / (chi * J))
    return p, np.array(response)


def read(mounted=False):
    meta = check_chart(mounted)
    step, rows, mean = collider()
    words = ["." * i + x + "." * (STOPS - i - 1) for i in range(STOPS) for x in "AB"]
    signals = [signal(step, rows, w) for w in words]
    amp = amplitudes(step, [a[:2] for a in signals])
    _, _, m = signal(step, rows, "." * STOPS, mean)
    # The unreferenced scalar is permitted to differ on every arm.
    ph = -CHI * (J**2 + 2 * J * m[:-1, :2].ravel())
    blank = [banks(overlaps(0 * z, z, p)) for z, p in zip(amp, ph, strict=True)]
    ab = [
        [i, j, banks(overlaps(amp[i], amp[j], ph[j] - ph[i]))]
        for i in range(len(words))
        for j in range(i + 1, len(words))
    ]
    g = decode(blank, ab)
    np.testing.assert_allclose(g, amp.conj() @ amp.T, atol=2e-14, rtol=0)
    # Final instant before a common fifth waiting step. Compare to the evolving idle arm.
    e0, b0, _ = signal(step, rows, "." * STOPS, mean)
    ref = signal(step, rows, "...A.", mean)[2]
    delta = float(ref[4, 0] - m[4, 0])
    chi = float(g[6, 8].imag / (-J * delta))
    assert abs(chi - CHI) < 1e-13
    results = {}
    for letters in product(".AB", repeat=STOPS - 1):
        w = "".join(letters) + "."
        e, b, y = signal(step, rows, w)
        p, yp = prediction(g, w, chi)
        direct = price(step, e, b)
        np.testing.assert_allclose(yp, y[:-1, :2], atol=2e-12, rtol=0)
        assert abs(p - direct) < 2e-13
        # A zero initial magnetic mean gives y(-1)=y(0). Keep the
        # interference term with the moving reference in the total work.
        prev = np.vstack([m[0, :2], m[: STOPS - 2, :2]])
        cross = chi * J * mask(w[:-1]) @ (prev - m[1:STOPS, :2]).ravel()
        a, b, raw = signal(step, rows, w, mean)
        total = price(step, a, b) - price(step, e0, b0)
        np.testing.assert_allclose(raw - m, y, atol=1e-12, rtol=0)
        assert abs(total - p - cross) < 2e-13
        results[w] = dict(
            total=total,
            background_cross=float(cross),
            work=direct,
            phase=p,
            terminal=y[-2].tolist(),
        )
    control = "AB.A."
    # Full three-arm control. All arms have the same final matter readings.
    a, b = amplitudes(
        step, [signal(step, rows, w)[:2] for w in [control, "." + control[:-1]]]
    )
    triangle = [
        banks(overlaps(0 * a, a, 0.41)),
        banks(overlaps(0 * b, b, -0.37)),
        banks(overlaps(a, b, -0.78)),
    ]
    value = fringe(triangle[2]) / (
        fringe(triangle[0]).conjugate() * fringe(triangle[1])
    )
    assert abs(np.angle(value) - results[control]["work"]) < 2e-13
    return dict(
        setup=meta,
        collider={
            name: sha256((LDC / name).read_bytes()).hexdigest()
            for name in ("chart.py", "light.py", "export_wiring.mjs")
        },
        sites=list(map(list, LINKS)),
        unit="chi times free field quadratic",
        words=words,
        baseline=m.tolist(),
        calibration=dict(instant=4, active=float(ref[4, 0]), delta=delta, chi=chi),
        blank=blank,
        pairs=ab,
        control=control,
        triangle=triangle,
        checks=results,
    )


if __name__ == "__main__":
    cli(read, __file__)
