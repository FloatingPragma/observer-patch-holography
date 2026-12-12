"""Recover signed interaction kernels using only terminal comparisons."""

from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).parent
T = 32
HOMES = [1, 10, 25]
PAULI = np.array([np.eye(2), np.diag([1, -1]), [[0, 1], [1, 0]], [[0, -1j], [1j, 0]]])
WEIGHTS = np.array(
    [
        [1, 1, 0, 0, 0, 0, 0, 0],
        [1, -1, 0, 0, 0, 0, 0, 0],
        [0, 0, 1, -1, -1, 0, 0, 0],
        [0, 0, 0, 0, 0, -1, 1, 1],
    ]
)
H = np.array([[(-1) ** ((r & t).bit_count()) for t in range(T)] for r in range(T)])
assert np.array_equal(H.T @ H, T * np.eye(T))


def signs(v):
    # Signed coincidences for location/quarter, real/real and quarter/location.
    # Offsets in the packed 2+3+3 by 2+3+3 terminal comparison.
    z = np.array([1, -1])
    x = np.array([1, -1, -1])
    y = -x
    return [
        int(a @ np.array(v[k : k + len(a) * len(b)]).reshape(len(a), len(b)) @ b)
        for a, b, k in ((z, y, 10), (x, x, 22), (y, z, 40))
    ]


def integer_witness(v):
    u, w, z = signs(v)
    return 10**12 + u - w + z


def unpack(v):
    a = np.array(v) / 1e12
    assert a.shape == (64,) and min(a) >= 0
    probs = np.zeros((8, 8))
    start = 0
    for i, j in ((0, 2), (2, 5), (5, 8)):
        for k, end in ((0, 2), (2, 5), (5, 8)):
            n = (j - i) * (end - k)
            p = a[start : start + n].reshape(j - i, end - k)
            assert abs(p.sum() - 1) < 6e-12
            probs[i:j, k:end] = p
            start += n
    for t in (probs, probs.T):
        for p in (t[:, 2:5], t[:, 5:]):
            assert np.max(abs(p[:, 1] - p[:, 2])) < 2e-12
            assert np.max(abs(p.sum(axis=1) - t[:, :2].sum(axis=1))) < 4e-12
    obs = WEIGHTS @ probs @ WEIGHTS.T
    rho = (
        sum(
            obs[i, j] * np.kron(x, y)
            for i, x in enumerate(PAULI)
            for j, y in enumerate(PAULI)
        )
        / 4
    )
    assert min(np.linalg.eigvalsh(rho)) > -1e-9
    vector = np.array([-1, 1j, -1j, 1]) / 2
    pt = rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    assert abs(np.vdot(vector, pt @ vector) - integer_witness(v) / 4e12) < 1e-11
    return rho


def observe(v, tape):
    rho = unpack(v)
    marked = unpack(tape)
    assert np.max(abs(marked - rho * np.kron(np.eye(2), np.ones((2, 2))))) < 1e-10

    def ppt(m):
        return float(
            min(
                np.linalg.eigvalsh(
                    m.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
                )
            )
        )

    assert ppt(marked) > -1e-9
    z = np.array([[rho[1, 0], rho[3, 2]], [rho[2, 0], rho[3, 1]]]) * 4
    assert np.max(abs(abs(z[:, 0]) - abs(z[:, 1]))) < 1e-9
    visibility = float(np.min(abs(z)))
    assert visibility > 0.001
    return -np.angle(z[:, 1] / z[:, 0]), visibility, ppt(rho), ppt(marked)


def invert(phases):
    ha, hb = phases.T @ H / T
    forward = -(ha + np.r_[ha[1:], 0])[::-1]
    reverse = hb + np.r_[0, hb[:-1]]
    return np.array([forward, reverse])


def verify_inverse():
    # Direct integer matrices with one column per unit delay.
    alt = (-1) ** np.arange(T)
    mat = np.stack(
        [
            np.array(
                [[(alt[k:] @ x[: T - k]), (x[k:] @ alt[: T - k])] for k in range(T)]
            )
            for x in H
        ]
    )
    inverse = np.zeros((2, T, T), dtype=int)
    for r in range(T):
        p = T * (np.arange(T) == r).astype(int)
        col = invert(np.stack([p, p], axis=1))
        assert np.issubdtype(col.dtype, np.floating)
        assert np.array_equal(col, col.astype(int))
        inverse[:, :, r] = col.astype(int)
    for j in range(2):
        assert np.array_equal(inverse[j] @ mat[:, :, j], T * np.eye(T, dtype=int))


def cross(g, x, y):
    return np.array([y @ np.convolve(x, g[0])[:T], x @ np.convolve(y, g[1])[:T]])


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def score(d, cal):
    assert (
        d["manifest"]
        == cal["manifest_sha256"]
        == "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
    )
    assert d["pairs"] == cal["pairs"] == [[1, 3], [10, 11], [25, 66]]
    assert d["T"] == T and d["unit"] == cal["unit"] == 10**12
    assert d["design"] == digest(HERE / "DESIGN.md")
    verify_inverse()
    by = {}
    witness = {}
    for i, j, n, v, m in d["rows"]:
        assert (i, j, n) not in by
        by[i, j, n] = observe(v, m)
        if (i, j, n) == (0, 1, 1):
            witness = dict(
                coherent=signs(v),
                tape=signs(m),
                value=integer_witness(v),
                control=integer_witness(m),
            )
    assert len(by) == 108
    kernels = []
    held = []
    for i, j in combinations(range(3), 2):
        phases = np.array([by[i, j, n][0] for n in range(T)])
        g = invert(phases)
        kernels.append(g)
        for c in (1, 2, 4, 8):
            measured, vis, pt, tape = by[i, j, -c]
            x = (-1) ** (np.arange(T) * (2 * c) // T)
            y = (-1) ** (((np.arange(T) - T // (4 * c)) % T) * (2 * c) // T)
            predicted = cross(g, x, y)
            held.append(
                [
                    HOMES[i],
                    HOMES[j],
                    c,
                    *measured,
                    pt,
                    vis,
                    max(abs(measured - predicted)),
                ]
            )
    source = HERE.parent / "pair_response/readings.json"
    assert (
        digest(source)
        == "2c92ad405dd496d43e79952b96cafcccc10df4eb57bfe1bb778a7b38dbc75ac4"
    )
    prior = json.loads(source.read_text())
    assert prior["manifest_sha256"] == d["manifest"]
    theta = np.arctan2(
        *(2 * np.array(prior["first_tick_isolated"][0])[::-1] / prior["divisions"] - 1)
    )
    E = np.array(cal["impulses"][:T]) / cal["unit"]
    step = np.diff(E, axis=0, prepend=0) * (2 * theta / 3)
    optical = np.array(
        [[step[:, j, i], step[:, i, j]] for i, j in combinations(range(3), 2)]
    )
    kernels = np.array(kernels)
    error = np.max(abs(kernels - optical))
    lagged = np.zeros_like(optical)
    lagged[:, :, 1:] = optical[:, :, :-1]
    pt = min(by, key=lambda k: by[k][2])
    bound = np.max(abs(optical) @ np.arange(T, 0, -1))
    assert bound < np.pi and max(abs(v[0]).max() for v in by.values()) < np.pi - 1e-5
    assert error < 1e-8 and max(v[-1] for v in held) < 1e-6
    return dict(
        branch_bound=bound,
        witness=witness,
        lag_error=error,
        held_error=max(v[-1] for v in held),
        shift_error=np.max(abs(kernels - lagged)),
        gain_error=np.max(abs(kernels - 1.05 * optical)),
        visibility=min(v[1] for v in by.values()),
        max_phase=max(max(abs(v[0])) for v in by.values()),
        pt_min=by[pt][2],
        pt_index=list(pt),
        pt_negative=sum(v[2] < -1e-6 for v in by.values()),
        marked_pt_min=min(v[3] for v in by.values()),
        held=held,
        kernels=kernels.tolist(),
    )


def contact(data, reference):
    assert data["manifest"] == reference["manifest"]
    assert data["plan"] == digest(HERE / "CONTROL.md")
    seen = {}
    for i, j, k, f, m in data["rows"]:
        assert (i, j, k) not in seen
        arms = []
        for counts in (f, m):
            v = np.array(counts) / 10**12
            assert v.shape == (4, 6) and min(v.flatten()) >= 0
            z = np.stack(
                (v[:2].reshape(2, 2, 3), v[2:].reshape(2, 3, 2).transpose(0, 2, 1))
            )
            assert np.max(abs(z.sum(axis=-1) - 0.5)) < 2e-12
            assert np.max(abs(z[:, :, :, 1] - z[:, :, :, 2])) < 2e-12
            c = 4 * z[:, :, :, 0] - 1
            h = c[:, 0, :] - 1j * c[:, 1, :]
            assert np.min(abs(h)) > 0.001
            arms.append(
                (-np.angle(h[:, 1] / h[:, 0]), max(abs(abs(h[:, 0]) - abs(h[:, 1]))))
            )
        seen[i, j, k] = arms
    assert len(seen) == 108
    base = {(i, j, k): observe(v, m)[0] for i, j, k, v, m in reference["rows"]}
    out = []
    for q in (0, 1):
        errs = []
        for i, j in combinations(range(3), 2):
            g = invert(np.array([seen[i, j, n][q][0] for n in range(T)]))
            for c in (1, 2, 4, 8):
                x = (-1) ** (np.arange(T) * (2 * c) // T)
                y = np.roll(x, T // (4 * c))
                errs.append(max(abs(seen[i, j, -c][q][0] - cross(g, x, y))))
        out.append(
            dict(
                max_held=max(errs),
                max_modulus_difference=max(a[q][1] for a in seen.values()),
                max_phase_change=max(
                    max(abs(a[q][0] - base[k])) for k, a in seen.items()
                ),
            )
        )
    assert out[0]["max_held"] > 1e-6 and out[1]["max_phase_change"] < 1e-8
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")

    def clean(t):
        if isinstance(t, dict):
            return {k: clean(v) for k, v in t.items()}
        if isinstance(t, list):
            return [clean(v) for v in t]
        if isinstance(t, (float, np.floating)):
            return round(float(t), 13)
        return t

    records = HERE / "records.json"
    calibration = HERE.parent / "released_kernel/records.json"
    assert (
        digest(calibration)
        == "87f4ae29ad67798d9cbb63aefc171aeeafb5f4d36eb7ce6b191d5202126e5019"
    )
    out = score(json.loads(records.read_bytes()), json.loads(calibration.read_bytes()))
    out["records_sha256"] = digest(records)
    extra = HERE / "contact.json"
    out["contact_sha256"] = digest(extra)
    out["echo_and_pre_marked_echo"] = contact(
        json.loads(extra.read_bytes()), json.loads(records.read_bytes())
    )
    print(json.dumps(clean(out), indent=2))
