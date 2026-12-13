"""Can electric records certify the input of the recovered field action?"""

from math import floor, pi, sin
import numpy as np

from ...research.free_records.box import cli
from ...source import check_chart
from ..joint_field.vacuum import modes, H, CHI, J


def occupations(second, cosine, scale):
    """Three electric mean squares about the target, divided by c5 variances."""
    a, b, c = np.array(second) / scale
    return (a + (2 - 4 * cosine**2) * b + c) / (8 * (1 - cosine**2)) - 0.5


def record(angles, strength, n, anomalous, counts):
    """Full set of local electric second moments on separate preparations.
    strength is the 105 x 26 table of real per-mode vacuum field coefficients.
    """
    result = []
    for t in counts:
        f = strength * np.exp(1j * t * angles)
        normal = f.conj() @ n @ f.T
        pair = f @ anomalous @ f.T
        result.append(strength @ strength.T + 2 * (normal + pair).real)
    return np.array(result)


def erase_sum(angles, length=26):
    """Positive filter for all pairs of positive frequencies, then a flat average."""
    kernel = np.ones(1)
    for i, x in enumerate(angles):
        for y in angles[i:]:
            a = x + y
            assert 0 < a < pi
            m = floor(pi / a)
            factor = np.zeros(m + 2)
            factor[[0, m, m + 1]] = [sin(a), -sin((m + 1) * a), sin(m * a)]
            assert min(factor) >= 0
            kernel = np.convolve(kernel, factor / sum(factor))
    return np.convolve(kernel, np.ones(length) / length)


def single(angles, coefficients, length):
    weights = erase_sum(angles, length)
    f = coefficients * np.exp(1j * np.outer(np.arange(len(weights)), angles))
    n = f.conj().T @ (weights[:, None] * f)
    pair = f.T @ (weights[:, None] * f)
    assert abs(pair).max() < 1e-12
    return dict(
        last=len(weights) - 1,
        pair_residual=float(abs(pair).max()),
        lowest=float(np.linalg.eigvalsh(n)[0]),
    )


def read(mounted=False):
    info = check_chart(mounted)
    _, s, _, _, lam, _, v, r, _ = modes()
    theta = np.angle(r)
    assert min(np.diff(theta)) > 0 and max(theta) < pi / 2
    cosine = 1 - H**2 * lam / 2
    scale = (v * v).sum(axis=0)
    basis = v / np.sqrt(scale)
    np.testing.assert_allclose(
        scale, H**2 * lam / (4 * CHI * np.sin(theta)), atol=1e-12, rtol=0
    )
    weights = np.stack([np.ones(26), 2 - 4 * cosine**2, np.ones(26)]) / (
        8 * (1 - cosine**2)
    )

    def trial(n, pair):
        shots = record(theta, v, n, pair, range(3))
        diag = np.diagonal(basis.T @ shots @ basis, axis1=1, axis2=2)
        recovered = occupations(diag, cosine, scale)
        np.testing.assert_allclose(recovered, n.diagonal().real, atol=1e-12, rtol=0)
        return dict(
            first_mode=(diag[:, 0] / scale[0]).tolist(),
            excess=float(sum(recovered)),
            link_a=shots[:, s[0], s[0]].tolist(),
        )

    z = np.zeros((26, 26))
    blank = trial(z, z)
    # Reversed quadrature correlation. A pure one-mode squeezed input.
    c = cosine[0]
    copies = c * c / (1 - c * c)
    n = z.copy()
    n[0, 0] = copies
    pair = z.astype(complex)
    pair[0, 0] = -copies + 1j * c / np.sqrt(1 - c * c)
    assert abs(abs(pair[0, 0]) ** 2 - copies * (1 + copies)) < 1e-12
    fake = trial(n, pair)
    np.testing.assert_allclose(
        fake["first_mode"], [1, 1, 1 + 8 * c * c], atol=1e-12, rtol=0
    )
    a = v[s[0]] ** 2
    weak = int(np.argmin(a))
    n = z.copy()
    n[weak, weak] = 1
    hidden = trial(n, z)
    # A Fock input changes fringe contrast at equal retarded response.
    strong = int(np.argmax(a))
    d = (2 * CHI * J) ** 2 * a[strong]
    vis = np.exp(-sum(a) * (2 * CHI * J) ** 2 / 2)
    return dict(
        manifest=info["manifest_sha256"],
        minimum=blank,
        imitation=fake,
        one_hidden=hidden,
        weak_line=weak + 1,
        weak_difference=float(2 * a[weak]),
        normalized_error_gain=float(abs(weights).sum()),
        absolute_error_gain=float((abs(weights) / scale).sum()),
        port_b=single(theta, v[s[1]], 1024),
        control=dict(
            line=strong + 1,
            coherent=float(vis),
            number_one=float(vis * (1 - d)),
            zero_two_mixture=float(vis * (1 - d + d * d / 4)),
        ),
    )


if __name__ == "__main__":
    cli(read, __file__)
