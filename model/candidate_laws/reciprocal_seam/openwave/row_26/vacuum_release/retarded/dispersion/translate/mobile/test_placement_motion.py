"""Independent full-contact checks, using no projection of the release generator."""

from itertools import pairwise
import json
import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.translate.mobile import (
    motion as m,
    radiation as a,
    joint as j,
)


def matrix(seq, rng):
    # A generic real Fourier value for every parked electric translation.
    # Every landing in the first column expansion contributes to H X H.
    words = [m.INVENTORY]
    edges = []
    steps = [0] * 16
    for i in seq:
        for count in range(2):
            steps[i] += 1
            words.append(m.make(steps))
            edges.append(2 * i + count)

    def key(z):
        return tuple(sorted(z.items()))

    landing = {key(z): i for i, z in enumerate(words)}
    amplitudes = []
    variables = {}
    for col, w in enumerate(words):
        touched = {tuple(sorted((u, v))) for u in w for v in m.paths.k.neighbours(u)}
        for u, v in sorted(touched):
            left, right = w.get(u, 4), w.get(v, 4)
            if left == right:
                continue
            got = m.paths.swap_term(left, right)
            after = w.copy()
            after[u], after[v] = got.left, got.right
            end = key({p: t for p, t in after.items() if t != 4})
            row = landing.setdefault(end, len(landing))
            z = variables.setdefault((u, v), rng.normal())
            amplitudes.extend(
                [(col, col, 0.5), (row, col, -0.5 * np.exp(1j * z * got.flux))]
            )
    h = np.zeros((len(landing), 33), complex)
    for row, col, value in amplitudes:
        h[row, col] += value
    x = np.array([sum(m.paths.k.axial(u) for u, t in end) / 16 for end in landing])
    return h, x, edges


def test_exact_all_contact_acceleration():
    rng = np.random.default_rng(20261212)
    for order in [m.TRACKS, m.TRACKS[::-1], *j.CONTROL]:
        seq = [
            i
            for t in order
            for i in reversed(range(16))
            if m.paths.key(m.START[i])[0] == t
        ]
        h, x, ids = matrix(seq, rng)
        assert len(x) > 900
        D, _, _ = m.opening(seq)
        np.testing.assert_allclose(np.diff(x[:33]), 1 / 32)
        v = 1j * h[:33] * (x[None, :33] - x[:33, None])
        # A common shift reduces cancellation in the double commutator.
        h[:33] -= np.eye(33) * 18
        centre = h.conj().T @ h
        accel = 2 * h.conj().T @ (h * x[:, None]) - centre * (
            x[:33, None] + x[None, :33]
        )
        d = np.diag(h[:33]).real
        np.testing.assert_array_equal(np.diff(d), D[ids])
        pred = h[:33] * (x[None, :33] - x[:33, None]) * (d[None, :] - d[:, None])
        np.testing.assert_allclose(accel, pred, rtol=0, atol=5e-13)
        # Relative phases chosen without using the predicted centre reading.
        theta = rng.normal(size=32)
        b = np.diag(h[:33], 1)
        phi = np.r_[0, np.cumsum(theta - np.angle(-2 * b))]
        psi = np.exp(1j * phi) / np.sqrt(33)
        np.testing.assert_allclose(
            psi.conj() @ v @ psi, np.sin(theta).sum() / (32 * 33), atol=1e-14
        )
        np.testing.assert_allclose(
            psi.conj() @ accel @ psi, -D[ids] @ np.cos(theta) / (32 * 33), atol=1e-13
        )


def test_flux_and_recoil():
    g = m.MESH.grid(384)[1]
    f, w = m.calibration(g)
    for seq in [list(reversed(range(16))), list(np.r_[3:7, 0:3, 7:16])]:
        amp = np.ones(33)
        amp[1::2] /= f[seq]
        amp /= np.linalg.norm(amp)
        flow = amp[:-1] * amp[1:] * np.repeat(f[seq], 2) / 32
        np.testing.assert_allclose(flow, w / 32, rtol=1e-14)
        # Boundary probability gain gives the same increment to every stock.
        np.testing.assert_allclose(np.diff(flow), 0, atol=1e-17)
        assert np.max(abs(np.diff(amp[:-1] * amp[1:]))) > 1e-5
    for route in m.ROUTES:
        for p, q in pairwise(route):
            assert q in m.paths.k.neighbours(p)


def test_static_parity_predicts_velocity():
    data = json.loads((m.HERE / "motion.json").read_text())
    saved = json.loads((m.HERE.parent / "static.json").read_text())
    fv = json.loads((m.HERE.parent / "paths.json").read_text())["blank_overlap"]["768"]
    for r, record in data["distances"].items():
        obs = saved["meshes"]["1536"]["readings"][r]["parity"]
        phase = np.arcsin(np.array(obs) / fv) / saved["counts"]
        np.testing.assert_allclose(phase, record["slope"], atol=1e-15)
        for t, row in record["waits"].items():
            error = np.abs(np.array(row["velocity"]) - data["mu"] * int(t) * phase)
            assert np.all(error <= np.array(row["error_bound"]) + 2e-18 * int(t))
            assert np.all(np.array(row["min_member"]) < 0)
            assert np.all(np.array(row["max_member"]) > 0)
            assert row["velocity"][2] < 0 < row["velocity"][3]


def test_bare_and_loop_match_same_field():
    z = a.disk(9)
    lap = 6 * z - sum(np.roll(z, tuple(d), axis=(0, 1)) for d in m.MESH.U)
    sites = a.incidence() + [0, 36]
    t = 135
    chi = a.stream(z, t, sites)
    # Spatial second difference recovers the magnetic profile.
    recovered = 6 * chi - sum(a.stream(z, t, sites + d) for d in m.MESH.U)
    np.testing.assert_allclose(recovered, a.history(-a.H * lap, t, sites), atol=3e-14)
    np.testing.assert_allclose(chi[:20], 0, atol=1e-15)
    # Five ordinary swaps along the return route give one complete loop relative
    # to the one-edge move. Check the actual words and all six oriented currents.
    for route in m.ROUTES:
        for u, v in pairwise(route):
            for i, z0 in enumerate(m.MESH.V):
                origin = np.subtract(u, z0)
                if np.any(origin % 3):
                    continue
                for sign in (1, -1):
                    ring = [
                        tuple(origin + m.MESH.V[(i - sign * t) % 6]) for t in range(6)
                    ]
                    if ring[-1] != v:
                        continue
                    for tag in (1, 5):
                        stock = [tag, 3, 4, 5, 2, 4]
                        flow = np.zeros(5)
                        for k in (0, 1, 2, 3, 4, 3, 2, 1, 0):
                            out = m.paths.swap_term(stock[k], stock[k + 1], flow[k])
                            stock[k], stock[k + 1], flow[k] = (
                                out.left,
                                out.right,
                                out.flux,
                            )
                        assert stock == [4, 3, 4, 5, 2, tag]
                        assert np.all(flow == -m.paths.CHARGE_THIRDS[tag])


def test_light_and_material_contrasts():
    joint = json.loads((m.HERE / "joint.json").read_text())
    rec = joint["calibration"]
    x = rec["first_fraction"]
    np.testing.assert_allclose(
        np.dot([x, 1 - x], rec["work_control"]), rec["work"], atol=1e-14
    )
    assert rec["moments"][0] < 0 < rec["moments"][1]
    assert rec["outward_orders"] == 9
    optical = json.loads((j.light.HERE / "readings.json").read_text())
    for trial, experiment in zip(joint["trials"], optical["trials"], strict=True):
        assert trial["energy"] == experiment["work"]
        reading = experiment["windows"][1]
        assert reading["width"] == 96
        np.testing.assert_allclose(trial["near_delay"], reading["delay"][0])
        np.testing.assert_allclose(trial["tilt"], reading["theta"])
        assert trial["tilt"] < 0 < trial["near_delay"]
        for x, y in trial["centre"]:
            assert x < 0 < y
        assert trial["near_age_range"][0] < 0 < trial["near_age_range"][1]
    for row in joint["comparison"]:
        assert 2.7 < row["minimum_to_tilt"] < 2.9
        assert 0.95 < row["loop_ratio"] < 1.02
    for trial in json.loads((m.HERE / "radiation.json").read_text())["trials"]:
        assert trial["signs"] == [120, 0]
        assert trial["largest_gradient_error"] < 0.014
        assert trial["unpaired_range"][0] < 0 < trial["unpaired_range"][1]


def test_single_hop_green_prices():
    from itertools import product

    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.dispersion.translate import (
        static as s,
    )
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve

    # Pinned inverse of the honeycomb graph Laplacian, no scalar kernel.
    n = 24

    def ident(z):
        return ((z[0] // 3 % n) * n + z[1] // 3 % n) * 2 + z[0] % 3 - 1

    edges = []
    for i, col, r in product(range(n), range(n), (1, 2)):
        z = (3 * i + r, 3 * col + r)
        edges.append((ident(z), ident(z), 3))
        edges.extend((ident(z), ident(w), -1) for w in m.paths.k.neighbours(z))
    i, j, v = zip(*edges, strict=True)
    lap = coo_matrix((v, (i, j)), shape=(2 * n * n,) * 2).tocsc()
    assert (lap - lap.T).nnz == 0
    charge = np.zeros((2 * n * n, 4))
    for z, w in zip(s.drive.POINTS, s.sources().T, strict=True):
        charge[ident(z)] = w
    phi = np.vstack([np.zeros(4), spsolve(lap[1:, 1:], charge[1:])])
    np.testing.assert_allclose(lap @ phi, charge, atol=1e-13)
    E, _ = m.MESH.grid(n)

    for r in (7, 8):
        parts = []
        for route, q in zip(m.ROUTES, m.CHARGE, strict=True):
            pts = np.array(route) + 3 * r * m.MESH.U[1]
            parts.append(-q * np.diff(phi[[ident(z) for z in pts]], axis=0).T / 54)
        np.testing.assert_allclose(m.fields(E, r), np.hstack(parts), rtol=0, atol=3e-15)


def test_held_sign_and_relative_error():
    rec = json.loads((m.HERE / "held.json").read_text())
    assert rec["width"] == 12 and rec["radius"] == 112 and rec["ages"] == 449
    assert rec["tilt"] < 0 < rec["delay"]
    assert rec["observed"][0] < 0 < rec["observed"][1]
    np.testing.assert_allclose(
        np.array(rec["gain"]) * rec["tilt"], rec["predicted"], rtol=1e-12, atol=0
    )
    np.testing.assert_allclose(rec["observed"], rec["predicted"], rtol=0.10, atol=0)
    assert rec["outward_orders"] == 9
