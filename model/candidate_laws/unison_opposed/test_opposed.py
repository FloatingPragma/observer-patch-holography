"""Independent finite calculations, settled replays and claims the meters must reject."""

import numpy as np
import pytest
from ..unison import observer, versions
from ..unison_loom.circuit_work.release import compare
from . import law, wave, mixed, contact, clocks


def release(name, panel, arm, level=1, seed=63192):
    args = (name, level, seed, arm)
    first = law.trial(*args, panel=panel)
    second = law.trial(*args, panel=panel, reverse=True)
    compare(first, second, hands=True)
    a = observer.delivered(*first, who=0, corner_bundle=True)
    b = observer.delivered(*second, who=20 * 4**level - 1, corner_bundle=True)
    assert a[-1]["active_sha256"] == b[-1]["active_sha256"]
    return a[:2]


def test_empty_short_and_two_roots():
    for panel, arm in [("pulse", "linked"), ("area", "single")]:
        _, t = release("spindle", panel, arm, 0, 61191)
        assert not len(t["lab"])
    a, t = release("spindle", "live", "linked", 0, 60191)
    x, _ = wave.read(a, t, "spindle", "linked")
    assert x["star_frames"] == 2 and not x["complete"] and "squared" not in x
    assert x["star"][0][0] > 0
    roots = wave.regions(1, 0, -0.25, 1.0e-5, [(-1, 1)])
    assert len(roots) == 2 and roots[0][1] < 0 < roots[1][0]


@pytest.mark.parametrize("name", ["spindle", "loom"])
def test_signed_normalization_and_clock_probes(name):
    for arm in ("linked", "mute", "free"):
        info, t = release(name, "pulse", arm)
        x, _ = wave.read(info, t, name, arm, mono=True)
        assert x["complete"] and x["held"] > 0 and x["seen"] > 0
        assert x["unit_rejected"] > 0 if name == "spindle" else x["unit_rejected"] == 0
        assert x["zero"] == x["frames"] if name == "spindle" else x["zero"] == 0
        if arm == "free":
            angle = versions.THETA if name == "spindle" else 0
            assert x["rest"][0] <= angle <= x["rest"][1]
            assert x["worst"] < 1 and x["chirality"] > 0
            assert (
                x["changed_rate"] > 0 if name == "spindle" else x["changed_rate"] == 0
            )
            assert x["frozen"] == 0
        elif arm == "linked":
            assert x["frozen"] > 0
            bad = t["lab"].copy()
            bad[-1, 0, -25] += 100000
            with pytest.raises(ArithmeticError, match="reported power"):
                wave.read(info, dict(t, lab=bad), name, arm, mono=True)


def test_same_spectral_decisions_under_changes_of_frame(monkeypatch):
    info, t = release("spindle", "pulse", "free")
    _, _, _, dist, _, _, _, modes = wave.order(
        info, t["lab"], law.width("pulse", "free")
    )
    launch = np.eye(len(dist))[0]
    baseline = clocks.split(modes, dist, launch, versions.THETA)
    original = np.linalg.eigh

    def rotate(matrix):
        v, B = original(matrix)
        rng = np.random.default_rng(746)
        for g in np.split(np.arange(len(v)), np.flatnonzero(np.diff(v) > 1.0e-9) + 1):
            q, _ = np.linalg.qr(rng.normal(size=(len(g), len(g))))
            B[:, g] = B[:, g] @ q
        return v, B

    monkeypatch.setattr(np.linalg, "eigh", rotate)
    other = clocks.split(modes, dist, launch, versions.THETA)
    for k in ("resolved_clock", "changed_rate", "wrong_units", "chirality"):
        assert baseline[k] == other[k]


def test_live_noncommuting_transfers_without_port_assumptions():
    rng = np.random.default_rng(864)
    h = 11

    def draw():
        return np.linalg.qr(rng.normal(size=(h, h)) + 1j * rng.normal(size=(h, h)))[0]

    A, B = draw(), draw()
    assert np.linalg.norm(A @ B - B @ A) > 1
    psi = rng.normal(size=2 * h) + 1j * rng.normal(size=2 * h)
    x, y = np.split(psi, 2)
    for theta in (0.0, 0.17, versions.THETA, 1.23):
        n, b = np.cos(theta), np.sin(theta)

        def step(u):
            mix = -1j * b * np.eye(h)
            return np.block([[n * u, mix], [mix, n * u.T.conj()]])

        prev, nxt = step(B).conj().T @ psi, step(A) @ psi
        d = 0.5j * (nxt - prev)
        p = 0.5j * (A - B.T.conj())
        spatial = np.r_[p @ x, -p.conj().T @ y]
        assert np.allclose(d, n * spatial + b * np.r_[y, x], rtol=0, atol=1.0e-12)
        assert (
            abs(
                np.linalg.norm(d) ** 2
                - b * b * np.linalg.norm(psi) ** 2
                - n * n * np.linalg.norm(spatial) ** 2
            )
            < 1.0e-11
        )
        if b:
            assert np.linalg.norm(d[:h] - b * y - n * p @ x) < 1.0e-12
            assert (
                abs(
                    np.linalg.norm(d[:h]) ** 2
                    - b * b * np.linalg.norm(y) ** 2
                    - n * n * np.linalg.norm(p @ x) ** 2
                )
                > 1.0e-5
            )


@pytest.mark.parametrize("name", ["spindle", "loom"])
def test_two_meters_and_mixed_reading(name):
    info, t = release(name, "ordinary", "opening")
    _, ordinary = contact.witness(info, t, name, "opening")
    info, t = release(name, "paired", "opening")
    first, _ = contact.analyze(info, t, name, "opening", ordinary)
    assert first["joint"]["mixed"] > 0
    info, t = release(name, "area", "opening")
    result, _ = mixed.read(info, t, name, "opening")
    joint = result["joint"]
    assert joint["fail"] > 0 and joint["different"] > 0
    assert joint["seams"] == first["joint"]["seams"]
    if name == "spindle":
        assert joint["separated"] > 0
        assert joint["same"] + joint["opposite"] + joint["tie"] == joint["seams"]
    else:
        assert "same" not in joint
    bad = t["lab"].copy()
    bad[-1, 0, -15] += 500000
    with pytest.raises(ArithmeticError, match="shared determinant"):
        mixed.read(info, dict(t, lab=bad), name, "opening")
    bad = t["lab"].copy()
    bad[-1, 0, -28] = bad[-2, 0, -28]
    with pytest.raises(ArithmeticError, match="stamp"):
        mixed.read(info, dict(t, lab=bad), name, "opening")


def test_tied_fringe_inputs_and_one_comparison():
    # Keep one entrance fixed. Swap the other from the maximizing
    # rightward to the maximizing leftward current. Both fringes agree.
    theta = versions.THETA
    c, s = np.cos(theta / 2), np.sin(theta / 2)
    n, b = np.cos(theta), np.sin(theta)
    u = np.array([[[c, c], [c, 1j * s]]])
    v = np.array([[[1j * s, 1j * s], [1j * s, c]]])
    x, y = n * u - 1j * b * v, n * v - 1j * b * u
    A, B = x * v.conj(), y * u.conj()
    for detector in (A, B):
        assert np.allclose(detector[:, 0], detector[:, 1])
    cut = abs(np.linalg.det(np.stack([u, v], axis=2)))
    out, hold = mixed.score(A, B, cut, n, b)
    N = abs(u) ** 2 + abs(v) ** 2
    J = abs(x) ** 2 - abs(v) ** 2
    assert np.allclose(J.sum(2), [[2 * n, 0]])
    report = mixed.check(out, hold, N, J)
    assert report["same"] == report["opposite"] == report["fail"] == 1
    assert report["separated"] == 2
    with pytest.raises(ArithmeticError):
        mixed.check(*mixed.score(A, B, cut[:, ::-1], n, b), N, J)


def test_no_relative_sign_from_one_silent_direction():
    zeros = np.zeros((1, 1, 2))
    report, hidden = mixed.score(zeros, zeros, np.zeros((1, 1)), np.sqrt(0.75), 0.5)
    assert report["tie"] == 1 and report["resolved"] == 0
    assert mixed.check(report, hidden, zeros, zeros)["separated"] == 0
    with pytest.raises(ArithmeticError, match="negative power"):
        contact.powers(zeros - 1, zeros, zeros, zeros)


def test_powers_without_clocks_and_the_limit_on_hop_times():
    # A one-sided release fixes the mixing even with no phase data.
    # Other wave pairs may have any relative phase.
    rng = np.random.default_rng(855)

    def signal():
        return rng.normal(size=500) + 1j * rng.normal(size=500)

    u, v = signal(), signal()
    u[0], v[0] = 1, 0
    phase = np.exp(1j * rng.uniform(-np.pi, np.pi, len(u)))
    for theta in (0.1, 0.47, 0.86, 1.3):
        n, b = np.cos(theta), np.sin(theta)
        x, y = n * phase * u - 1j * b * v, n * phase.conj() * v - 1j * b * u
        powers = [np.round(abs(a) ** 2, 6) for a in (u, v, x, y)]
        (lo, hi), speed = contact.powers(*powers)
        assert lo <= theta <= hi and hi - lo < 0.002 and speed <= n
        total = abs(u) ** 2 + abs(v) ** 2
        shifted = abs(abs(x) ** 2 - abs(v) ** 2)
        assert np.all(np.sqrt(total**2 - shifted**2) > total - shifted)


def test_echo_labels_and_local_display_units():
    info, t = release("spindle", "area", "single")
    base, _ = mixed.read(info, t, "spindle", "single")
    lab = t["lab"][::-1].copy()
    h = np.arange(lab.shape[1])
    for a in [lab[:, :, : 4 + len(h)], lab[:, :, -28:-27]]:
        a[:] = np.where(a > 0, (2 + h % 3)[:, None] * a + h[:, None], 0)
    other, _ = mixed.read(info, dict(t, lab=lab), "spindle", "single")
    assert base == other
    lab[:, 0, 4] = lab[:, 0, 4].max()
    with pytest.raises(ArithmeticError, match="duplicate echo"):
        mixed.read(info, dict(t, lab=lab), "spindle", "single")
